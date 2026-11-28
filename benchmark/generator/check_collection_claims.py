#!/usr/bin/env python3
import argparse
import bisect
import subprocess
import sys
from collections import Counter, defaultdict


PASS, FAIL, INCONCLUSIVE = 0, 1, 2


def worse(a, b):
    return max(a, b, key=(PASS, INCONCLUSIVE, FAIL).index)
NAME = {PASS: "PASS", FAIL: "FAIL", INCONCLUSIVE: "INCONCLUSIVE"}


def load(path):
    rows = []
    with open(path) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        idx = {n: i for i, n in enumerate(hdr)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < len(hdr):
                continue
            rows.append(f)
    return rows, idx


def by_class(rows, idx, cls):
    return [f for f in rows if f[idx["class"]] == cls]


def spans(coords):
    out = []
    for part in coords.split(","):
        part = part.strip()
        if part:
            a, b = part.split("-")
            out.append((int(a), int(b)))
    return out


def degraded_3p_depth(rows, idx, args):
    a = by_class(rows, idx, "decoy_degraded_3p")
    b = by_class(rows, idx, "decoy_degraded")
    if not a or not b:
        return INCONCLUSIVE, ["one or both classes absent (decoy_degraded_3p=%d, decoy_degraded=%d)"
                              % (len(a), len(b))]
    ta = Counter(f[idx["target_cov"]] for f in a)
    tb = Counter(f[idx["target_cov"]] for f in b)
    shared = set(ta) & set(tb)
    n = len(a) + len(b)
    n_shared = sum(ta[t] for t in shared) + sum(tb[t] for t in shared)
    frac = n_shared / n
    out = ["decoy_degraded_3p tiers : %s" % sorted(ta, key=float),
           "decoy_degraded    tiers : %s" % sorted(tb, key=float),
           "shared tiers            : %s" % (sorted(shared, key=float) or "NONE"),
           "rows at a shared tier   : %d / %d  (%.4f)" % (n_shared, n, frac)]
    if not shared:
        lo = max(float(t) for t in tb)
        hi = min(float(t) for t in ta)
        out.append("")
        out.append("separation is TOTAL: every decoy_degraded row is <= %g and every"
                   % lo)
        out.append("decoy_degraded_3p row is >= %g, so the threshold `target_cov > %g`"
                   % (hi, lo))
        out.append("is a perfect class discriminator that reads no read shape at all.")
    if frac < args.min_cov_overlap:
        return FAIL, out
    return PASS, out


def contig_spread(rows, idx, args):
    seen = defaultdict(Counter)
    for f in rows:
        seen[f[idx["class"]]][f[idx["chr"]]] += 1
    out, bad, hot = [], [], []
    for cls in sorted(seen):
        c = seen[cls]
        n = sum(c.values())
        if n < args.min_rows:
            continue
        top, topn = c.most_common(1)[0]
        frac = topn / n
        flag = ""
        if cls not in ("decoy_random", "decoy_species"):
            if len(c) == 1:
                bad.append(cls)
                flag = "   <-- "
            elif frac > args.max_contig_frac:
                hot.append("%s (%s %.4f)" % (cls, top, frac))
                flag = "   <-- "
        out.append("  %-24s %3d rows on %2d contig(s), top %-6s %3d (%.4f)%s"
                   % (cls, n, len(c), top, topn, frac, flag))
    if bad:
        out.append("")
        out.append("single-contig fixture: %s" % ", ".join(bad))
        out.append("The class count reads complete while one contig supplies every")
        out.append("row, so the class measures that contig, not its construction.")
    if hot:
        out.append("")
        out.append("one contig dominates: %s" % ", ".join(hot))
        out.append("Degeneracy is the limit case, not the defect. A class drawn 34/40")
        out.append("from chr1 is a chromosome-1 fixture on any reading that matters,")
        out.append("and a single-contig test cannot see it. The bound is the same")
        out.append("as the one the source-transcript check applies: past it, the class")
        out.append("measures that contig, not its builder.")
    if bad or hot:
        return FAIL, out
    return PASS, out


def scattered_non_adjacent(rows, idx, args):
    tg = [f for f in rows if f[idx["scenario"]] == "scattered_retention"]
    if not tg:
        return INCONCLUSIVE, ["no scattered_retention rows"]
    ok = bad = 0
    for f in tg:
        parts = [int(x) for x in f[idx["retained_introns"]].split(",") if x]
        if len(parts) == 2 and parts[1] - parts[0] >= 2:
            ok += 1
        else:
            bad += 1
    out = ["j >= i+2 : %d / %d" % (ok, ok + bad)]
    return (PASS if bad == 0 else FAIL), out


def premrna_unspliced(rows, idx, args):
    tg = by_class(rows, idx, "premrna")
    if not tg:
        return INCONCLUSIVE, ["no premrna rows"]
    multi = [f for f in tg if len(spans(f[idx["coords"]])) != 1]
    sp = []
    for f in tg:
        s = spans(f[idx["coords"]])
        sp.append(max(b for _, b in s) - min(a for a, _ in s) + 1)
    sp.sort()
    out = ["rows                 : %d" % len(tg),
           "non-single-exon rows : %d" % len(multi),
           "span min/med/max     : %d / %d / %d" % (sp[0], sp[len(sp) // 2], sp[-1])]
    if multi:
        return FAIL, out + ["a pre-mRNA with a spliced junction is not unspliced."]
    if sp[-1] > args.premrna_max_span:
        return FAIL, out + ["span exceeds --premrna-max-span %d: guard did not bind."
                            % args.premrna_max_span]
    return PASS, out


def trans_bidirectional(rows, idx, args):
    out, worst = [], PASS
    for cls in ("fusion_trans", "decoy_chimera_trans"):
        tg = by_class(rows, idx, cls)
        if not tg:
            out.append("  %-20s absent" % cls)
            worst = worse(worst, INCONCLUSIVE)
            continue
        pairs = {(f[idx["chr"]], f[idx["mate_chr"]]) for f in tg}
        same = [p for p in pairs if p[0] == p[1]]
        both = sum(1 for (x, y) in pairs if (y, x) in pairs)
        donors = len({f[idx["chr"]] for f in tg})
        accs = len({f[idx["mate_chr"]] for f in tg})
        out.append("  %-20s %3d rows, %3d ordered pairs, %2d reciprocal, "
                   "%2d donor / %2d acceptor contigs"
                   % (cls, len(tg), len(pairs), both, donors, accs))
        if same:
            out.append("    SAME-CONTIG pairs present: %s" % same[:4])
            worst = worse(worst, FAIL)
        if donors < 2 or accs < 2:
            out.append("    one-sided: the class exercises a single direction.")
            worst = worse(worst, FAIL)
        if both == 0:
            out.append("    NO reciprocal pair: for every (X,Y) emitted, (Y,X) is")
            out.append("    absent, so a directional lever sees one orientation only.")
            out.append("    This is precisely what the round-robin claims to prevent.")
            worst = worse(worst, FAIL)
    return worst, out


def source_transcript_reuse(rows, idx, args):
    worst, out = PASS, []
    seen = False
    for cls in sorted({f[idx["class"]] for f in rows}):
        tg = by_class(rows, idx, cls)
        if len(tg) < args.min_rows:
            continue
        srcs = Counter()
        for f in tg:
            tid = f[idx["transcript_id"]]
            body = tid.split("|", 1)[1] if "|" in tid else tid
            for part in body.split("__"):
                part = part.split("|")[0]
                if part:
                    srcs[part] += 1
        if not srcs:
            continue
        seen = True
        top, n = srcs.most_common(1)[0]
        frac = n / float(len(tg))
        flag = "   <-- " if frac > args.max_source_frac else ""
        out.append("  %-22s %3d rows, %3d distinct source tx, top %s %3d (%.4f)%s"
                   % (cls, len(tg), len(srcs), top, n, frac, flag))
        if frac > args.max_source_frac:
            worst = worse(worst, FAIL)
    if not seen:
        return INCONCLUSIVE, ["no class has >= %d rows" % args.min_rows]
    if worst == FAIL:
        out.append("")
        out.append("one source transcript supplies more than %.0f%% of a class: the"
                   % (100 * args.max_source_frac))
        out.append("class measures that transcript, not the construction it names.")
    return worst, out


def tid_is_a_key(rows, idx, args):
    c = Counter(f[idx["transcript_id"]] for f in rows)
    dup = [t for t, n in c.items() if n > 1]
    out = ["rows %d, distinct transcript_id %d" % (len(rows), len(c))]
    if dup:
        return FAIL, out + ["duplicates: %s" % dup[:5]]
    return PASS, out


STRAND_EXEMPT = {
    "decoy_random":
        "no base gene, so there is no opposite strand to emit",
    "decoy_species":
        "no base gene, so there is no opposite strand to emit",
    "fusion_trans":
        "fusion_trans is built on '+' deliberately: its one-base micro-homology "
        "slide equalities are strand-dependent, and generalising them means reading "
        "the reverse complement on '-' halves",
    "decoy_chimera_trans":
        "decoy_chimera_trans is built on '+' for the same reason as fusion_trans",
    "decoy_chimera":
        "a library-prep chimera is synthesised on '+' regardless of donor strand, "
        "which is what the artefact being modelled does",
}


def strand_degeneracy(rows, idx, args):
    worst, out, seen = PASS, [], False
    for cls in sorted({f[idx["class"]] for f in rows}):
        tg = by_class(rows, idx, cls)
        if cls in STRAND_EXEMPT:
            out.append("  %-22s %3d rows, EXEMPT: %s"
                       % (cls, len(tg), STRAND_EXEMPT[cls]))
            continue
        if len(tg) < args.min_rows:
            continue
        seen = True
        c = Counter(f[idx["strand"]] for f in tg)
        flag = "   <-- " if len(c) < 2 else ""
        out.append("  %-22s %3d rows, strand %s%s" % (cls, len(tg), dict(c), flag))
        if len(c) < 2:
            worst = worse(worst, FAIL)
    if not seen:
        return INCONCLUSIVE, ["no non-exempt class has >= %d rows" % args.min_rows]
    if worst == FAIL:
        out.append("")
        out.append("a class on one strand is not a strand test: whatever the detector")
        out.append("does with the other orientation, this collection never asks.")
    return worst, out


VARIANT_CLASSES = ("fus_canonical", "fus_ee", "fus_ne", "fus_ins", "fus_unpartnered",
                   "tsv_del", "tsv_ins", "tsv_itd", "tsv_ptd", "tsv_inv",
                   "nsv_ee", "nsv_ne", "nsv_ri", "nsv_te", "nsv_us")
VARIANT_INDEL, VARIANT_BLOCK = (7, 49), (30, 199)
DECOY_INDEL, DECOY_WOBBLE = (3, 6), (1, 2)
EXON_EDGE_PAD = 10


def parse_variant(s):
    out = {}
    for part in (s or "").split(";"):
        if "=" in part:
            k, v = part.split("=", 1)
            out[k] = v
    return out


def _parse_iv(s):
    s = s.split("(")[0]
    c, r = s.rsplit(":", 1)
    lo, hi = r.split("-", 1)
    return c, int(lo), int(hi)


def _parse_bp(s):
    out = []
    for side in s.split("->"):
        side = side.split("(")[0]
        c, p = side.rsplit(":", 1)
        out.append((c, int(p)))
    return out


def _tx3(ex, strand):
    return ex[1] if strand == "+" else ex[0]


def _tx5(ex, strand):
    return ex[0] if strand == "+" else ex[1]


def _variant_rows(rows, idx):
    if "variant" not in idx:
        return []
    out = []
    for f in rows:
        v = parse_variant(f[idx["variant"]])
        if v and v.get("type") != "WT":
            out.append((f, v))
    return out


def _in_range(val, lo, hi):
    try:
        x = int(val)
    except (TypeError, ValueError):
        return False
    return lo <= x <= hi


def _exon_containing(coords, lo, hi):
    for s, e in coords:
        if s <= lo and hi <= e:
            return (s, e)
    return None


def variant_ranges(rows, idx, args):
    vr = _variant_rows(rows, idx)
    if not vr:
        return INCONCLUSIVE, ["no rows carry a variant record"]
    bad, by_cls, sizes = [], Counter(), defaultdict(list)
    fx = args.mintie_fusion_exons
    for f, v in vr:
        cls, vt, tid = f[idx["class"]], v.get("type", ""), f[idx["transcript_id"]]
        by_cls[cls] += 1
        coords = spans(f[idx["coords"]])
        decoy = cls.startswith("decoy_")

        def fail(msg):
            bad.append("%s (%s): %s" % (tid, cls, msg))
        if vt in ("DEL", "INS", "ITD"):
            lo, hi = DECOY_INDEL if decoy else VARIANT_INDEL
            sizes[cls].append(int(v.get("size", -1)))
            if not _in_range(v.get("size"), lo, hi):
                fail("size %s not in %d..%d" % (v.get("size"), lo, hi))
            if vt == "DEL":
                c, dlo, dhi = _parse_iv(v["del"])
                if dhi - dlo + 1 != int(v["size"]):
                    fail("del interval length != size")
                left = [x for x in coords if x[1] == dlo - 1]
                right = [x for x in coords if x[0] == dhi + 1]
                if not left or not right:
                    fail("deleted interval is not a gap of the chain")
                elif (left[0][1] - left[0][0] + 1) < EXON_EDGE_PAD or \
                     (right[0][1] - right[0][0] + 1) < EXON_EDGE_PAD:
                    fail("deletion within %d bp of an exon boundary" % EXON_EDGE_PAD)
            elif vt == "INS":
                (c, a), (c2, b) = _parse_bp(v["bp"])
                ex = _exon_containing(coords, a, b)
                if ex is None or b != a + 1:
                    fail("insertion point is not two adjacent bases of one exon")
                elif a - ex[0] + 1 < EXON_EDGE_PAD or ex[1] - b + 1 < EXON_EDGE_PAD:
                    fail("insertion within %d bp of an exon boundary" % EXON_EDGE_PAD)
                if len(v.get("seq", "")) != int(v["size"]):
                    fail("inserted sequence length != size")
            else:
                c, dlo, dhi = _parse_iv(v["dup"])
                ex = _exon_containing(coords, dlo, dhi)
                if dhi - dlo + 1 != int(v["size"]):
                    fail("dup interval length != size")
                if ex is None:
                    fail("duplicated segment is not inside one exon")
                elif dlo - ex[0] < EXON_EDGE_PAD or ex[1] - dhi < EXON_EDGE_PAD:
                    fail("ITD within %d bp of an exon boundary" % EXON_EDGE_PAD)
        elif vt in ("PTD", "INV"):
            k = int(v.get("n_exons", -1))
            sizes[cls].append(k)
            if not 1 <= k <= args.mintie_max_exons:
                fail("block of %d exons not in 1..%d" % (k, args.mintie_max_exons))
            i, j = [int(x) for x in v["exons"].split("-")]
            if j - i + 1 != k or j >= len(coords) or i < 1:
                fail("exons=%s inconsistent with n_exons=%d / chain of %d (last exon "
                     "excluded)" % (v["exons"], k, len(coords)))
        elif vt in ("EE", "FUS_EE"):
            lo, hi = DECOY_WOBBLE if decoy else VARIANT_BLOCK
            sizes[cls].append(int(v.get("size", -1)))
            c, a, b = _parse_iv(v["ext"])
            if not _in_range(v.get("size"), lo, hi) or b - a + 1 != int(v["size"]):
                fail("extension %s not in %d..%d" % (v.get("size"), lo, hi))
        elif vt in ("NE", "FUS_NE"):
            sizes[cls].append(int(v.get("size", -1)))
            c, a, b = _parse_iv(v["ne"])
            if not _in_range(v.get("size"), *VARIANT_BLOCK) or b - a + 1 != int(v["size"]):
                fail("novel exon size %s not in 30..199" % v.get("size"))
            if not _in_range(v.get("gap"), *VARIANT_BLOCK):
                fail("novel exon gap %s not in 30..199" % v.get("gap"))
            if v.get("flanks") != "AG|GT":
                fail("flanks recorded as %r, not AG|GT" % v.get("flanks"))
        elif vt == "RI":
            sizes[cls].append(int(v.get("size", -1)))
            c, a, b = _parse_iv(v["intron"])
            if not _in_range(v.get("size"), 1, args.mintie_ri_max_intron) or \
               b - a + 1 != int(v["size"]):
                fail("retained intron %s not in 1..%d" % (v.get("size"),
                                                          args.mintie_ri_max_intron))
        elif vt == "NEJ":
            lo, hi = DECOY_WOBBLE if decoy else VARIANT_BLOCK
            t1, t2 = v["size"].split("|")
            sizes[cls].extend([int(t1), int(t2)])
            if not (_in_range(t1, lo, hi) and _in_range(t2, lo, hi)):
                fail("truncations %s not both in %d..%d" % (v["size"], lo, hi))
            c, ivs = v["trunc"].split(":", 1)
            lens = [int(b) - int(a) + 1 for a, b in (x.split("-") for x in ivs.split("|"))]
            if lens != [int(t1), int(t2)]:
                fail("trunc intervals %s do not match sizes %s" % (ivs, v["size"]))
        elif vt == "US":
            sizes[cls].append(int(v.get("n_skipped", -1)))
            if not _in_range(v.get("n_skipped"), 1, 10 ** 6):
                fail("n_skipped %s < 1" % v.get("n_skipped"))
        elif vt in ("FUS", "FUS_INS", "FUS_UNP"):
            want5 = fx
            if int(v.get("exons5", -1)) != want5:
                fail("exons5=%s, expected %d" % (v.get("exons5"), want5))
            want3 = 1 if vt == "FUS_UNP" else fx
            if int(v.get("exons3", -1)) != want3:
                fail("exons3=%s, expected %d" % (v.get("exons3"), want3))
            if vt == "FUS_INS":
                sizes[cls].append(int(v.get("size", -1)))
                if not _in_range(v.get("size"), *VARIANT_INDEL) or \
                   len(v.get("seq", "")) != int(v["size"]):
                    fail("insert %s not in 7..49 or seq length differs" % v.get("size"))
            if vt == "FUS_UNP":
                sizes[cls].append(int(v.get("size", -1)))
                c, a, b = _parse_iv(v["block"])
                if not _in_range(v.get("size"), *VARIANT_BLOCK) or b - a + 1 != int(v["size"]):
                    fail("block %s not in 30..199" % v.get("size"))
        else:
            fail("unknown variant type %r" % vt)
        if vt in ("FUS_EE", "FUS_NE"):
            want5 = fx + (1 if vt == "FUS_NE" else 0)
            if int(v.get("exons5", -1)) != want5 or int(v.get("exons3", -1)) != fx:
                fail("exons5/exons3 = %s/%s, expected %d/%d"
                     % (v.get("exons5"), v.get("exons3"), want5, fx))
    out = ["variant rows : %d in %d classes" % (len(vr), len(by_cls))]
    for cls in sorted(by_cls):
        s = sizes.get(cls)
        rng_s = "sizes %d..%d" % (min(s), max(s)) if s else "no size axis"
        out.append("  %-18s %4d rows   %s" % (cls, by_cls[cls], rng_s))
    if bad:
        out.append("")
        out.append("%d violation(s), first 12:" % len(bad))
        out.extend("  " + b for b in bad[:12])
        return FAIL, out
    return PASS, out


def variant_matches_coords(rows, idx, args):
    vr = _variant_rows(rows, idx)
    if not vr:
        return INCONCLUSIVE, ["no rows carry a variant record"]
    bad = []
    for f, v in vr:
        cls, vt, tid = f[idx["class"]], v.get("type", ""), f[idx["transcript_id"]]
        coords, strand = spans(f[idx["coords"]]), f[idx["strand"]]
        length = int(f[idx["length"]])
        sum_c = sum(e - s + 1 for s, e in coords)
        juncs = [(a[1], b[0]) for a, b in zip(coords, coords[1:])]

        def fail(msg):
            bad.append("%s (%s): %s" % (tid, cls, msg))

        def has_junction(d, a):
            lo, hi = min(d, a), max(d, a)
            return (lo, hi) in juncs
        if vt == "DEL":
            c, dlo, dhi = _parse_iv(v["del"])
            if not has_junction(dlo - 1, dhi + 1):
                fail("del gap is not a chain junction")
            if length != sum_c:
                fail("length %d != chain %d" % (length, sum_c))
        elif vt in ("INS", "ITD", "PTD"):
            if length != sum_c + int(v["size"]):
                fail("length %d != chain %d + size %s" % (length, sum_c, v["size"]))
            if vt == "PTD":
                c, a, b = _parse_iv(v["dup"])
                if not any(s == a for s, _ in coords) or not any(e == b for _, e in coords):
                    fail("dup block does not start and end on chain exons")
        elif vt == "INV":
            if length != sum_c:
                fail("length %d != chain %d" % (length, sum_c))
        elif vt == "EE":
            c, a, b = _parse_iv(v["ext"])
            ex = _exon_containing(coords, a, b)
            if ex is None or _tx3(ex, strand) != _tx3((a, b), strand):
                fail("extension is not the transcript-3' end of a chain exon")
            (c1, d), (c2, acc) = _parse_bp(v["bp"])
            if ex is not None and (d != _tx3(ex, strand) or not has_junction(d, acc)):
                fail("bp is not the junction after the extended exon")
            if length != sum_c:
                fail("length %d != chain %d" % (length, sum_c))
        elif vt == "NE":
            c, a, b = _parse_iv(v["ne"])
            if (a, b) not in coords:
                fail("novel exon is not a chain exon")
            (c1, d1), (c2, a1) = _parse_bp(v["bp"])
            (c3, d2), (c4, a2) = _parse_bp(v["bp2"])
            if a1 != _tx5((a, b), strand) or d2 != _tx3((a, b), strand) or \
               not has_junction(d1, a1) or not has_junction(d2, a2):
                fail("bp / bp2 are not the two junctions of the novel exon")
            if length != sum_c:
                fail("length %d != chain %d" % (length, sum_c))
        elif vt == "RI":
            c, a, b = _parse_iv(v["intron"])
            ex = _exon_containing(coords, a, b)
            if ex is None or ex[0] >= a or ex[1] <= b:
                fail("retained intron is not strictly inside one chain exon")
            if length != sum_c:
                fail("length %d != chain %d" % (length, sum_c))
        elif vt in ("NEJ", "US"):
            (c1, d), (c2, a) = _parse_bp(v["bp"])
            if not has_junction(d, a):
                fail("bp is not a chain junction")
            if vt == "NEJ":
                lo, hi = min(d, a), max(d, a)
                c, ivs = v["trunc"].split(":", 1)
                cuts = [tuple(int(x) for x in p.split("-")) for p in ivs.split("|")]
                inside = all(lo < s and e < hi for s, e in cuts)
                touch = {x[0] for x in cuts} == {lo + 1} | {x[0] for x in cuts} and \
                    any(s == lo + 1 for s, _ in cuts) and any(e == hi - 1 for _, e in cuts)
                if not (inside and touch):
                    fail("trunc intervals do not fill the gap from both sides")
            else:
                c, slo, shi = _parse_iv(v["skip"])
                if any(s <= shi and e >= slo for s, e in coords):
                    fail("skipped interval is covered by a chain exon")
            if length != sum_c:
                fail("length %d != chain %d" % (length, sum_c))
        elif vt.startswith("FUS"):
            mate = spans(f[idx["mate_coords"]])
            mstrand = f[idx["mate_strand"]]
            (c1, d), (c2, a) = _parse_bp(v["bp"])
            donor_last = max(coords) if strand == "+" else min(coords)
            acc_first = min(mate) if mstrand == "+" else max(mate)
            if not mate or c1 != f[idx["chr"]] or c2 != f[idx["mate_chr"]]:
                fail("bp contigs differ from chr / mate_chr")
            elif d != _tx3(donor_last, strand) or a != _tx5(acc_first, mstrand):
                fail("bp is not donor tx-3' end -> mate tx-5' start")
            extra = int(v["size"]) if vt == "FUS_INS" else 0
            sum_m = sum(e - s + 1 for s, e in mate)
            if length != sum_c + sum_m + extra:
                fail("length %d != donor %d + mate %d + insert %d"
                     % (length, sum_c, sum_m, extra))
            if vt == "FUS_UNP":
                c, a2, b2 = _parse_iv(v["block"])
                if mate != [(a2, b2)]:
                    fail("mate chain is not the block")
            if vt == "FUS_EE":
                c, a2, b2 = _parse_iv(v["ext"])
                ex = _exon_containing(coords, a2, b2)
                if ex is None or ex != donor_last or _tx3(ex, strand) != _tx3((a2, b2), strand):
                    fail("extension is not the donor's last exon's transcript-3' end")
            if vt == "FUS_NE":
                c, a2, b2 = _parse_iv(v["ne"])
                if (a2, b2) != donor_last:
                    fail("novel exon is not the donor chain's last exon")
    out = ["variant rows re-derived from coords : %d" % len(vr)]
    if bad:
        out.append("%d inconsistency(ies), first 12:" % len(bad))
        out.extend("  " + b for b in bad[:12])
        return FAIL, out
    return PASS, out


def gene_exclusivity(rows, idx, args):
    vr = _variant_rows(rows, idx)
    if not vr or "gene" not in idx:
        return INCONCLUSIVE, ["no variant rows or no gene column"]
    claimed_by = defaultdict(list)
    for f, v in vr:
        for key in ("gene", "gene2"):
            if v.get(key):
                claimed_by[v[key]].append(f[idx["transcript_id"]])
    dup = {g: t for g, t in claimed_by.items() if len(t) > 1}
    elsewhere = defaultdict(list)
    for f in rows:
        if parse_variant(f[idx["variant"]]):
            continue
        for col in ("gene", "mate_gene"):
            g = f[idx[col]]
            if g and g in claimed_by:
                elsewhere[g].append(f[idx["transcript_id"]])
    bad_wt = []
    vgenes = {f[idx["transcript_id"]]: {v.get("gene", ""), v.get("gene2", "")}
              for f, v in vr}
    for f in rows:
        v = parse_variant(f[idx["variant"]])
        if v.get("type") == "WT":
            of = v.get("of", "")
            if of not in vgenes or v.get("gene", "") not in vgenes[of]:
                bad_wt.append(f[idx["transcript_id"]])
    out = ["genes named by variant rows : %d" % len(claimed_by),
           "genes owned by > 1 variant  : %d" % len(dup),
           "genes shared with other rows: %d" % len(elsewhere),
           "twins on another gene       : %d" % len(bad_wt)]
    if dup or elsewhere or bad_wt:
        for g, t in list(dup.items())[:5]:
            out.append("  %s <- %s" % (g, ", ".join(t)))
        for g, t in list(elsewhere.items())[:5]:
            out.append("  %s also used by non-variant row %s" % (g, ", ".join(t)))
        out.extend("  twin %s" % t for t in bad_wt[:5])
        return FAIL, out
    return PASS, out


def minus_strand_classes(rows, idx, args):
    present = [c for c in VARIANT_CLASSES if by_class(rows, idx, c)]
    if not present:
        return INCONCLUSIVE, ["no variant class present"]
    out, minus_classes = [], 0
    for cls in present:
        c = Counter(f[idx["strand"]] for f in by_class(rows, idx, cls))
        if c.get("-", 0) > 0:
            minus_classes += 1
        out.append("  %-18s %s" % (cls, dict(c)))
    out.append("classes with a '-' row : %d of %d present" % (minus_classes, len(present)))
    if minus_classes < min(2, len(present)):
        return FAIL, out + ["fewer than two of the variant classes are planted on the minus strand"]
    return PASS, out


def wt_twins(rows, idx, args):
    vr = _variant_rows(rows, idx)
    if not vr:
        return INCONCLUSIVE, ["no variant rows"]
    wt = {}
    for f in rows:
        v = parse_variant(f[idx["variant"]])
        if v.get("type") == "WT":
            wt.setdefault(v.get("tx", ""), []).append((f, v))
    if not wt:
        return INCONCLUSIVE, ["no wt_allele rows: wild-type twins were not built; "
                              "the collection is NOT heterozygous"]
    missing, extra, same_cov, n_pairs = [], [], 0, 0
    tids = {f[idx["transcript_id"]]: f for f, _ in vr}
    for f, v in vr:
        for key in ("tx", "tx2"):
            tx = v.get(key, "")
            if not tx:
                continue
            n_pairs += 1
            twins = wt.get(tx, [])
            if len(twins) != 1:
                missing.append("%s: %d twin(s) for %s" % (f[idx["transcript_id"]], len(twins), tx))
                continue
            wf, wv = twins[0]
            if wv.get("of") != f[idx["transcript_id"]]:
                extra.append("%s: twin %s says of=%s" % (f[idx["transcript_id"]],
                                                         wf[idx["transcript_id"]], wv.get("of")))
            if wf[idx["target_cov"]] == f[idx["target_cov"]] and \
               wf[idx["integrity"]] == f[idx["integrity"]]:
                same_cov += 1
    orphans = [wf[idx["transcript_id"]] for lst in wt.values() for wf, wv in lst
               if wv.get("of") not in tids]
    out = ["variant base transcripts : %d" % n_pairs,
           "wt_allele rows           : %d" % sum(len(l) for l in wt.values()),
           "twins at the variant's own cov + integrity : %d / %d" % (same_cov, n_pairs),
           "twins whose `of` is no variant row         : %d" % len(orphans)]
    if missing or extra or orphans:
        out.extend("  " + m for m in (missing + extra)[:8])
        out.extend("  orphan %s" % t for t in orphans[:4])
        return FAIL, out
    return PASS, out


def _faidx_batch(genome, regions, chunk=400):
    out = {}
    for k in range(0, len(regions), chunk):
        batch = regions[k:k + chunk]
        proc = subprocess.run(["samtools", "faidx", genome] + batch,
                              capture_output=True, text=True)
        if proc.returncode != 0:
            sys.stderr.write(proc.stderr[:2000])
            raise SystemExit("samtools faidx failed")
        name, buf = None, []
        for line in proc.stdout.splitlines():
            if line.startswith(">"):
                if name is not None:
                    out[name] = "".join(buf).upper()
                name, buf = line[1:].strip(), []
            else:
                buf.append(line.strip())
        if name is not None:
            out[name] = "".join(buf).upper()
    return out


_COMP = str.maketrans("ACGTN", "TGCAN")


def _rc(s):
    return s.translate(_COMP)[::-1]


def novel_exon_flanks(rows, idx, args):
    vr = [(f, v) for f, v in _variant_rows(rows, idx) if v.get("type") in ("NE", "FUS_NE")]
    if not vr:
        return INCONCLUSIVE, ["no novel-exon rows (nsv_ne / fus_ne)"]
    if not args.genome:
        return INCONCLUSIVE, ["%d novel-exon rows, but no --genome: flanks not read"
                              % len(vr)]
    regions, want = [], []
    for f, v in vr:
        chrom, strand = f[idx["chr"]], f[idx["strand"]]
        c, a, b = _parse_iv(v["ne"])
        acc = "%s:%d-%d" % (chrom, a - 2, a - 1) if strand == "+" else "%s:%d-%d" % (chrom, b + 1, b + 2)
        don = "%s:%d-%d" % (chrom, b + 1, b + 2) if strand == "+" else "%s:%d-%d" % (chrom, a - 2, a - 1)
        regions += [acc, don]
        want.append((f[idx["transcript_id"]], strand, acc, don, True))
        coords = spans(f[idx["coords"]])
        for x, y in zip(coords, coords[1:]):
            if x == (a, b) or y == (a, b):
                continue
            if strand == "+":
                dr, ar = "%s:%d-%d" % (chrom, x[1] + 1, x[1] + 2), "%s:%d-%d" % (chrom, y[0] - 2, y[0] - 1)
            else:
                dr, ar = "%s:%d-%d" % (chrom, y[0] - 2, y[0] - 1), "%s:%d-%d" % (chrom, x[1] + 1, x[1] + 2)
            regions += [ar, dr]
            want.append((f[idx["transcript_id"]], strand, ar, dr, False))
    seq = _faidx_batch(args.genome, sorted(set(regions)))
    n_novel = n_novel_ok = n_ctrl = n_ctrl_ok = 0
    bad = []
    for tid, strand, acc, don, novel in want:
        a, d = seq.get(acc, ""), seq.get(don, "")
        if strand == "-":
            a, d = _rc(a), _rc(d)
        ok = (a == "AG" and d == "GT")
        if novel:
            n_novel += 1
            n_novel_ok += ok
            if not ok:
                bad.append("%s %s|%s" % (tid, a, d))
        else:
            n_ctrl += 1
            n_ctrl_ok += ok
    ctrl = n_ctrl_ok / n_ctrl if n_ctrl else 0.0
    out = ["novel exons AG|GT       : %d / %d" % (n_novel_ok, n_novel),
           "control native junctions: %d / %d  (%.4f, floor %.2f)"
           % (n_ctrl_ok, n_ctrl, ctrl, args.min_control)]
    if n_ctrl and ctrl < args.min_control:
        return INCONCLUSIVE, out + ["control below floor: the ruler, not the class"]
    if bad:
        return FAIL, out + ["non-canonical flanks: " + ", ".join(bad[:8])]
    return PASS, out


def _load_gtf(path, chroms):
    import re
    tx_ex, tx_meta, tx_gene, genes = defaultdict(list), {}, {}, {}
    rx_t = re.compile(r'transcript_id[ =]"?([^";]+)')
    rx_g = re.compile(r'gene_id[ =]"?([^";]+)')
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[0] not in chroms:
                continue
            if f[2] == "exon":
                m = rx_t.search(f[8])
                if not m:
                    continue
                tid = m.group(1)
                tx_ex[tid].append((int(f[3]), int(f[4])))
                tx_meta[tid] = (f[0], f[6])
                g = rx_g.search(f[8])
                if g:
                    tx_gene[tid] = g.group(1)
            elif f[2] == "gene":
                g = rx_g.search(f[8])
                if g:
                    genes[g.group(1)] = (f[0], int(f[3]), int(f[4]))
    chains = {t: sorted(ex) for t, ex in tx_ex.items()}
    by_chrom = defaultdict(list)
    juncs, bounds = set(), set()
    for t, ex in chains.items():
        c = tx_meta[t][0]
        by_chrom[c].extend(ex)
        for s, e in ex:
            bounds.add((c, s))
            bounds.add((c, e))
        for a, b in zip(ex, ex[1:]):
            juncs.add((c, a[1], b[0]))
    merged = {}
    for c, lst in by_chrom.items():
        m = []
        for s, e in sorted(lst):
            if m and s <= m[-1][1] + 1:
                if e > m[-1][1]:
                    m[-1] = (m[-1][0], e)
            else:
                m.append((s, e))
        merged[c] = m
    gl = defaultdict(list)
    for gid, (c, lo, hi) in genes.items():
        gl[c].append((lo, hi, gid))
    overlapping = set()
    for c, lst in gl.items():
        lst.sort()
        cur_hi, cur_g = -1, None
        for lo, hi, gid in lst:
            if lo <= cur_hi:
                overlapping.add(gid)
                overlapping.add(cur_g)
            if hi > cur_hi:
                cur_hi, cur_g = hi, gid
    return dict(chains=chains, meta=tx_meta, tx_gene=tx_gene, genes=genes,
                merged=merged, juncs=juncs, bounds=bounds, overlapping=overlapping)


def _exon_free(merged, chrom, lo, hi):
    m = merged.get(chrom, [])
    i = bisect.bisect_right(m, (hi, float("inf"))) - 1
    return not (i >= 0 and m[i][1] >= lo)


def annotation_claims(rows, idx, args):
    vr = _variant_rows(rows, idx)
    if not vr:
        return INCONCLUSIVE, ["no variant rows"]
    if not args.gtf:
        return INCONCLUSIVE, ["%d variant rows, but no --gtf: annotation claims not tested"
                              % len(vr)]
    chroms = {f[idx["chr"]] for f, _ in vr} | {f[idx["mate_chr"]] for f, _ in vr if f[idx["mate_chr"]]}
    A = _load_gtf(args.gtf, chroms)
    fx = args.mintie_fusion_exons
    bad = []
    n_checked = Counter()
    for f, v in vr:
        cls, vt, tid = f[idx["class"]], v.get("type", ""), f[idx["transcript_id"]]
        chrom, strand = f[idx["chr"]], f[idx["strand"]]
        coords = spans(f[idx["coords"]])

        def fail(msg):
            bad.append("%s (%s): %s" % (tid, cls, msg))

        def txorder(ex, st):
            return ex[::-1] if st == "-" else ex
        tx = v.get("tx", "")
        base = A["chains"].get(tx)
        if base is None:
            fail("base transcript %s not in the GTF" % tx)
            continue
        if len(base) < args.mintie_min_exons:
            fail("base transcript has %d exons < %d" % (len(base), args.mintie_min_exons))
        for key in ("gene", "gene2"):
            g = v.get(key, "")
            if g and g in A["overlapping"]:
                fail("gene %s overlaps another gene" % g)
            if g and key == "gene" and A["tx_gene"].get(tx) != g:
                fail("gene %s is not %s's gene (%s)" % (g, tx, A["tx_gene"].get(tx)))
        n_checked[vt] += 1
        if vt == "US":
            (c1, d), (c2, a) = _parse_bp(v["bp"])
            if (chrom, min(d, a), max(d, a)) in A["juncs"]:
                fail("junction %d-%d is annotated" % (min(d, a), max(d, a)))
        elif vt in ("NE", "FUS_NE"):
            c, a, b = _parse_iv(v["ne"])
            if not _exon_free(A["merged"], chrom, a, b):
                fail("novel exon overlaps an annotated exon")
            if (chrom, a) in A["bounds"] or (chrom, b) in A["bounds"]:
                fail("a novel exon end is an annotated boundary")
        elif vt in ("EE", "FUS_EE"):
            c, a, b = _parse_iv(v["ext"])
            if not _exon_free(A["merged"], chrom, a, b):
                fail("extension overlaps an annotated exon")
            if (chrom, _tx3((a, b), strand)) in A["bounds"]:
                fail("the new donor site is an annotated boundary")
        elif vt == "RI":
            c, a, b = _parse_iv(v["intron"])
            if not _exon_free(A["merged"], chrom, a, b):
                fail("retained intron holds an annotated exon")
        elif vt == "NEJ":
            (c1, d), (c2, a) = _parse_bp(v["bp"])
            if (chrom, d) in A["bounds"] or (chrom, a) in A["bounds"]:
                fail("a new site is an annotated boundary")
        elif vt in ("INS", "ITD", "PTD", "INV"):
            if coords != base:
                fail("chain is not the base transcript's chain")
        elif vt == "DEL":
            c, dlo, dhi = _parse_iv(v["del"])
            put_back = [(s, e) for s, e in coords if e != dlo - 1 and s != dhi + 1]
            left = [x for x in coords if x[1] == dlo - 1]
            right = [x for x in coords if x[0] == dhi + 1]
            if left and right:
                put_back.append((left[0][0], right[0][1]))
            if sorted(put_back) != base:
                fail("chain with the deletion put back is not the base chain")
        if vt.startswith("FUS"):
            donor_want = list(txorder(base, strand)[:fx])
            if vt == "FUS_EE":
                c, a, b = _parse_iv(v["ext"])
                last = donor_want[-1]
                donor_want[-1] = (last[0], b) if strand == "+" else (a, last[1])
            if vt == "FUS_NE":
                c, a, b = _parse_iv(v["ne"])
                donor_want.append((a, b))
            if coords != sorted(donor_want):
                fail("donor chain is not the first %d exons of %s (+ feature)" % (fx, tx))
            mate = spans(f[idx["mate_coords"]])
            if vt == "FUS_UNP":
                c, a, b = _parse_iv(v["block"])
                mc = f[idx["mate_chr"]]
                gl = [(lo, hi) for lo, hi in ((g[1], g[2]) for g in A["genes"].values() if g[0] == mc)]
                if any(lo <= b and hi >= a for lo, hi in gl):
                    fail("unpartnered block overlaps a gene")
            else:
                tx2 = v.get("tx2", "")
                b2 = A["chains"].get(tx2)
                ms = f[idx["mate_strand"]]
                if b2 is None:
                    fail("partner transcript %s not in the GTF" % tx2)
                elif mate != sorted(txorder(b2, ms)[-fx:]):
                    fail("mate chain is not the last %d exons of %s" % (fx, tx2))
    out = ["annotation : %s (%d transcripts, %d genes on %d contig(s))"
           % (args.gtf, len(A["chains"]), len(A["genes"]), len(chroms)),
           "rows tested: %d  " % len(vr) + ", ".join("%s %d" % kv for kv in sorted(n_checked.items()))]
    if bad:
        out.append("%d claim(s) false, first 12:" % len(bad))
        out.extend("  " + b for b in bad[:12])
        return FAIL, out
    return PASS, out


CHECKS = [
    ("degraded-3p-depth",
     "depth does not confound the decoy_degraded_3p / decoy_degraded contrast",
     degraded_3p_depth),
    ("contig-spread",
     "no class is drawn from a single contig or dominated by one",
     contig_spread),
    ("scattered-retention",
     "scattered retained introns are non-adjacent (j >= i+2)",
     scattered_non_adjacent),
    ("premrna-unspliced",
     "pre-mRNA rows are a single unspliced span and the span cap binds",
     premrna_unspliced),
    ("trans-bidirectional",
     "trans-spliced fusion and chimera classes are built in both directions",
     trans_bidirectional),
    ("transcript-id-key", "transcript_id is a key", tid_is_a_key),
    ("strand-degeneracy",
     "classes that sit on one strand only",
     strand_degeneracy),
    ("source-transcript-reuse",
     "one source transcript does not supply a class",
     source_transcript_reuse),
    ("variant-ranges",
     "variant sizes, placements and exon counts lie in their ranges",
     variant_ranges),
    ("variant-vs-coords",
     "variant record re-derived from the exon chain",
     variant_matches_coords),
    ("gene-exclusivity",
     "one variant per gene, no gene shared with a non-variant class, twins on their gene",
     gene_exclusivity),
    ("minus-strand",
     "at least two of the variant classes on the minus strand",
     minus_strand_classes),
    ("wild-type-twins",
     "every base transcript has exactly one wild-type twin",
     wt_twins),
    ("novel-exon-flanks",
     "novel exons carry AG|GT flanks on the genome (--genome, with control)",
     novel_exon_flanks),
    ("annotation-claims",
     "unannotated junctions, exon-free windows, base chains (--gtf)",
     annotation_claims),
]


def main():
    ap = argparse.ArgumentParser(
        description="Standing checks on the labels table of a synthetic collection.")
    ap.add_argument("--labels", required=True)
    ap.add_argument("--min-cov-overlap", type=float, default=0.10,
                    help="share of decoy_degraded and decoy_degraded_3p rows that must "
                         "sit at a coverage tier both classes can reach (default 0.10)")
    ap.add_argument("--max-contig-frac", type=float, default=0.35,
                    help="largest share of a class one contig may supply "
                         "(default 0.35)")
    ap.add_argument("--min-rows", type=int, default=20,
                    help="a class with fewer rows than this is not judged on "
                         "contig spread (default 20)")
    ap.add_argument("--premrna-max-span", type=int, default=12000,
                    help="must match the value the collection was built with")
    ap.add_argument("--max-source-frac", type=float, default=0.35,
                    help="largest share of a class one source transcript may "
                         "supply (default 0.35)")
    ap.add_argument("--only", default="",
                    help="run only the check with this name (exact match)")
    ap.add_argument("--genome", default="",
                    help="novel-exon-flanks: the genome FASTA the collection was "
                         "built on (samtools faidx'd); without it that check is "
                         "INCONCLUSIVE")
    ap.add_argument("--gtf", default="",
                    help="annotation-claims: the annotation the collection was built "
                         "on; without it that check is INCONCLUSIVE")
    ap.add_argument("--min-control", type=float, default=0.90,
                    help="novel-exon-flanks: least canonical fraction of the "
                         "native-junction control before the ruler is distrusted "
                         "(default 0.90)")
    ap.add_argument("--mintie-fusion-exons", type=int, default=2,
                    help="must match the value the collection was built with (2)")
    ap.add_argument("--mintie-max-exons", type=int, default=3,
                    help="must match the value the collection was built with (3)")
    ap.add_argument("--mintie-min-exons", type=int, default=3,
                    help="must match the value the collection was built with (3)")
    ap.add_argument("--mintie-ri-max-intron", type=int, default=5000,
                    help="must match the value the collection was built with (5000)")
    args = ap.parse_args()

    rows, idx = load(args.labels)
    print("labels : %s" % args.labels)
    print("rows   : %d\n" % len(rows))

    worst, verdicts = PASS, []
    for name, desc, fn in CHECKS:
        if args.only and name != args.only:
            continue
        verdict, lines = fn(rows, idx, args)
        print("=" * 74)
        print("%s: %s" % (name, desc))
        print("=" * 74)
        for ln in lines:
            print(ln)
        print("-> %s\n" % NAME[verdict])
        verdicts.append((name, verdict))
        worst = worse(worst, verdict)

    print("=" * 74)
    print("SUMMARY")
    for cid, v in verdicts:
        print("  %-24s %s" % (cid, NAME[v]))
    print("overall: %s" % NAME[worst])
    return worst


if __name__ == "__main__":
    sys.exit(main())
