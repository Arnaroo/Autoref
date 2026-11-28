#!/usr/bin/env python3
import argparse, os, sys
from collections import defaultdict, Counter


POSITIVE = {"novel_isoform", "pos", "fusion", "antisense", "circular",
            "circular_wrap", "fusion_trans"}
MINTIE_POSITIVE = {"fus_canonical", "fus_ee", "fus_ne", "fus_ins", "fus_unpartnered",
                   "tsv_del", "tsv_ins", "tsv_itd", "tsv_ptd", "tsv_inv",
                   "nsv_ee", "nsv_ne", "nsv_ri", "nsv_te", "nsv_us"}
MINTIE_NEGATIVE = {"decoy_tsv_del", "decoy_tsv_ins", "decoy_tsv_itd",
                   "decoy_nsv_ee", "decoy_nsv_te"}
POSITIVE |= MINTIE_POSITIVE
NEGATIVE = {"decoy_species", "decoy_random", "decoy_degraded", "decoy_degraded_3p",
            "decoy_nearmiss", "decoy_partial_ortholog", "decoy_chimera",
            "decoy_chimera_trans"} | MINTIE_NEGATIVE


VARIANT_TOL = 10
VARIANT_NA = {"INS", "ITD", "PTD", "INV", "FUS_INS", "WT"}
WOBBLE_DECOYS = {"decoy_nsv_ee", "decoy_nsv_te"}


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


def _ov(a_lo, a_hi, b_lo, b_hi):
    return max(0, min(a_hi, b_hi) - max(a_lo, b_lo) + 1)


def _wobble_junctions(v):
    (_, d), (_, a) = _parse_bp(v["bp"])
    planted = (min(d, a), max(d, a))
    if v.get("type") == "NEJ":
        ivs = []
        for part in v["trunc"].split(":", 1)[1].split("|"):
            lo, hi = part.split("(")[0].split("-")
            ivs.append((int(lo), int(hi)))
        ivs.sort()
        native = (ivs[0][1], ivs[1][0])
    else:
        _, lo, hi = _parse_iv(v["ext"])
        native = (lo - 1, a) if d < a else (a, hi + 1)
    return planted, native


def variant_strict_hit(v, chrom, cex, tol, wobble=False):
    vt = v.get("type", "")
    if vt in VARIANT_NA:
        return None
    juncs = [(a[1], b[0]) for a, b in zip(cex, cex[1:])]
    if wobble and vt in ("EE", "NEJ"):
        planted, native = _wobble_junctions(v)
        if _parse_bp(v["bp"])[0][0] != chrom:
            return False
        return any(abs(e - planted[0]) <= tol and abs(s - planted[1]) <= tol
                   and abs(e - planted[0]) + abs(s - planted[1]) < abs(e - native[0]) + abs(s - native[1])
                   for e, s in juncs)

    def junction_near(d, a):
        lo, hi = min(d, a), max(d, a)
        return any(abs(e - lo) <= tol and abs(s - hi) <= tol for e, s in juncs)

    if vt == "DEL":
        c, lo, hi = _parse_iv(v["del"])
        return c == chrom and junction_near(lo - 1, hi + 1)
    if vt in ("EE", "NE", "FUS_EE", "FUS_NE"):
        c, lo, hi = _parse_iv(v["ext"] if "ext" in v else v["ne"])
        if c != chrom:
            return False
        need = (hi - lo + 1) / 2.0
        feat = any(_ov(s, e, lo, hi) >= need for s, e in cex)
        if vt in ("EE", "NE"):
            return feat
        bps = _parse_bp(v["bp"])
        if bps[0][0] != bps[1][0]:
            return None
        return feat and junction_near(bps[0][1], bps[1][1])
    if vt == "RI":
        c, lo, hi = _parse_iv(v["intron"])
        return c == chrom and any(s <= lo + tol and e >= hi - tol for s, e in cex)
    if vt in ("NEJ", "US"):
        bps = _parse_bp(v["bp"])
        return bps[0][0] == chrom and junction_near(bps[0][1], bps[1][1])
    if vt in ("FUS", "FUS_UNP"):
        bps = _parse_bp(v["bp"])
        if bps[0][0] != bps[1][0]:
            return None
        return bps[0][0] == chrom and junction_near(bps[0][1], bps[1][1])
    return None


def strict_applicable(v):
    vt = v.get("type", "")
    if vt in VARIANT_NA:
        return False
    if vt.startswith("FUS") and "bp" in v:
        bps = _parse_bp(v["bp"])
        return bps[0][0] == bps[1][0]
    return True


def _gene_loci(v):
    out = []
    for key in ("locus", "locus2", "block"):
        if v.get(key):
            out.append(_parse_iv(v[key]))
    return out


def score_variants(accepted, meta, out_dir, tol=VARIANT_TOL):
    by_chrom = defaultdict(list)
    for c in accepted:
        ex = parse_exons(c.get("exons", ""))
        if ex:
            by_chrom[c["chrom"]].append((min(s for s, _ in ex), max(e for _, e in ex),
                                         ex, c))
    per_class = defaultdict(lambda: [0, 0, 0, 0])
    calls = []
    for tid in sorted(meta):
        r = meta[tid]
        v = parse_variant(r.get("variant", ""))
        if not v:
            continue
        cls = r["class"]
        gene_hit, strict = 0, (0 if strict_applicable(v) else None)
        for c, lo, hi in _gene_loci(v):
            for clo, chi, cex, cand in by_chrom.get(c, ()):
                if chi < lo or clo > hi:
                    continue
                gene_hit = 1
                if strict == 0 and variant_strict_hit(v, c, cex, tol, wobble=cls in WOBBLE_DECOYS):
                    strict = 1
        calls.append((tid, cls, v.get("type", ""), gene_hit,
                      "na" if strict is None else strict))
        if v.get("type") == "WT":
            continue
        pc = per_class[cls]
        pc[0] += 1
        pc[1] += gene_hit
        if strict is None:
            pc[3] += 1
        else:
            pc[2] += strict
    with open(os.path.join(out_dir, "variant_calls.tsv"), "w") as f:
        f.write("# Variant-level calls. gene_hit = the gene-level rule (an accepted novel\n")
        f.write("# candidate overlaps the planted gene's span, either partner); strict_hit =\n")
        f.write("# the chain carries the planted feature within --variant-tol; na = the type\n")
        f.write("# cannot be expressed by an exon chain (INS, ITD, PTD, INV, fus_ins, WT).\n")
        f.write("transcript_id\tclass\tvariant_type\tgene_hit\tstrict_hit\n")
        for row in calls:
            f.write("\t".join(str(x) for x in row) + "\n")
    with open(os.path.join(out_dir, "variant_recall.tsv"), "w") as f:
        f.write("# Per-class variant recall; a decoy_* row's gene_hit is a FALSE\n")
        f.write("# POSITIVE under the gene-level rule. recall_strict is over n - strict_na.\n")
        f.write("class\tn\tgene_hit\tstrict_hit\tstrict_na\trecall_gene\trecall_strict\n")
        for cls in sorted(per_class):
            n, g, s, na = per_class[cls]
            rs = (s / (n - na)) if (n - na) else float("nan")
            f.write(f"{cls}\t{n}\t{g}\t{s}\t{na}\t{(g / n if n else 0):.4f}\t{rs:.4f}\n")
    pos = {c: v for c, v in per_class.items() if c in POSITIVE}
    neg = {c: v for c, v in per_class.items() if c in NEGATIVE}
    sys.stderr.write("[sweep:variant] gene-level recall  "
                     + "  ".join(f"{c}={v[1]}/{v[0]}" for c, v in sorted(pos.items())) + "\n")
    sys.stderr.write("[sweep:variant] gene-level decoy FP "
                     + "  ".join(f"{c}={v[1]}/{v[0]}" for c, v in sorted(neg.items())) + "\n")


def load_pred_gtf(path):
    import re
    rx_gtf = re.compile(r'transcript_id "([^"]+)"')
    rx_gff = re.compile(r'(?:^|;)Parent=([^;]+)')
    tx = {}
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "exon":
                continue
            m = rx_gtf.search(f[8]) or rx_gff.search(f[8])
            if not m:
                continue
            try:
                a, b = int(f[3]), int(f[4])
            except ValueError:
                continue
            rec = tx.setdefault(m.group(1), [f[0], f[6], []])
            rec[2].append((a, b))
    return {t: (c, st, sorted(ex)) for t, (c, st, ex) in tx.items()}


class KnownChains:
    def __init__(self, gtf_path):
        import bisect as _b
        self._bisect = _b
        txs = load_pred_gtf(gtf_path)
        self.junc_index = defaultdict(list)
        self.chains = {}
        exons_by = defaultdict(list)
        introns_by = defaultdict(set)
        for tid, (c, st, ex) in txs.items():
            js = [(a[1], b[0]) for a, b in zip(ex, ex[1:])]
            self.chains[tid] = (c, st, ex, js)
            for k, j in enumerate(js):
                self.junc_index[(c, st, j)].append((tid, k))
            exons_by[(c, st)].extend(ex)
            for a1, b0 in js:
                introns_by[(c, st)].add((a1 + 1, b0 - 1))
        self.introns = {k: sorted(v) for k, v in introns_by.items()}
        self.intron_starts = {k: [a for a, _ in v] for k, v in self.introns.items()}
        self.starts, self.maxend = {}, {}
        for key, lst in exons_by.items():
            lst = sorted(set(lst))
            m, run = [], 0
            for a, b in lst:
                run = max(run, b)
                m.append(run)
            self.starts[key] = [a for a, _ in lst]
            self.maxend[key] = m
        self.n_tx = len(txs)

    def _covers_intron(self, chrom, st, lo, hi):
        if hi < lo:
            return False
        lst = self.introns.get((chrom, st), [])
        i = self._bisect.bisect_left(self.intron_starts.get((chrom, st), []), lo)
        while i < len(lst) and lst[i][0] <= hi:
            if lst[i][1] <= hi:
                return True
            i += 1
        return False

    def _strands(self, st):
        return ("+", "-") if st not in ("+", "-") else (st,)

    def known(self, chrom, strand, exons):
        if len(exons) == 1:
            s, e = exons[0]
            for st in self._strands(strand):
                starts = self.starts.get((chrom, st), [])
                i = self._bisect.bisect_right(starts, s)
                if i > 0 and self.maxend[(chrom, st)][i - 1] >= e:
                    return "single"
            return None
        js = [(a[1], b[0]) for a, b in zip(exons, exons[1:])]
        for st in self._strands(strand):
            for tid, k in self.junc_index.get((chrom, st, js[0]), ()):
                c, ast, aex, ajs = self.chains[tid]
                if ajs[k:k + len(js)] != js:
                    continue
                last = k + len(js)
                if self._covers_intron(c, ast, exons[0][0], aex[k][0] - 1):
                    continue
                if self._covers_intron(c, ast, aex[last][1] + 1, exons[-1][1]):
                    continue
                return "exact" if (k == 0 and len(js) == len(ajs)) else "subchain"
        return None


def run_gtf(args, meta):
    pred = load_pred_gtf(args.pred)
    kc = KnownChains(args.known_gtf) if args.known_gtf else None
    tally = Counter()
    accepted = []
    for tid in sorted(pred):
        c, st, ex = pred[tid]
        tally["predictions"] += 1
        why = kc.known(c, st, ex) if kc else None
        if why:
            tally["known_" + why] += 1
            continue
        tally["kept_as_calls"] += 1
        accepted.append({"chrom": c, "strand": st, "exons": ",".join("%d-%d" % x for x in ex),
                         "candidate_id": tid})
    os.makedirs(args.out_dir, exist_ok=True)
    with open(os.path.join(args.out_dir, "gtf_known_filter.tsv"), "w") as f:
        f.write("# --mode gtf: %s; known-call rule against %s (%s annotated transcripts)\n"
                % (args.pred, args.known_gtf or "none", kc.n_tx if kc else 0))
        f.write("tool\tpredictions\tknown_exact\tknown_subchain\tknown_single\tkept_as_calls\n")
        f.write("%s\t%d\t%d\t%d\t%d\t%d\n" % (args.tool or os.path.basename(args.pred),
                tally["predictions"], tally["known_exact"], tally["known_subchain"],
                tally["known_single"], tally["kept_as_calls"]))
    sys.stderr.write("[sweep:gtf] %s: %d predictions, %d known (exact %d, sub-chain %d, "
                     "single %d), %d kept as calls\n"
                     % (args.tool or args.pred, tally["predictions"],
                        tally["predictions"] - tally["kept_as_calls"], tally["known_exact"],
                        tally["known_subchain"], tally["known_single"], tally["kept_as_calls"]))
    if not any(r.get("variant") for r in meta.values()):
        sys.stderr.write("[sweep:gtf] labels carry no variant column: nothing to score\n")
        return 2
    score_variants(accepted, meta, args.out_dir, args.variant_tol)
    return 0


def read_tsv(path):
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) != len(header):
                continue
            yield dict(zip(header, f))


def parse_exons(s):
    out = []
    for part in s.split(","):
        part = part.strip()
        if not part or "-" not in part:
            continue
        a, b = part.split("-", 1)
        out.append((int(a), int(b)))
    return out


def load_truth(labels_path):
    meta = {}
    for r in read_tsv(labels_path):
        if not parse_exons(r["coords"]):
            continue
        meta[r["transcript_id"]] = r
    return meta


CALL_COLS = ("call_id", "chrom1", "pos1", "strand1", "chrom2", "pos2", "strand2", "vartype", "score")
CALL_IV_KEYS = ("ne", "ext", "intron", "del", "dup", "inv", "block")


def _event_pairs(v):
    out = []
    for k in ("bp", "bp2"):
        if v.get(k):
            a, b = _parse_bp(v[k])
            out.append((a, b))
    for k in CALL_IV_KEYS:
        if v.get(k):
            c, lo, hi = _parse_iv(v[k])
            out.append(((c, lo), (c, hi)))
    return out


def _pair_near(call, pair, tol):
    (c1, p1), (c2, p2) = call
    (e1, q1), (e2, q2) = pair
    same = c1 == e1 and c2 == e2 and abs(p1 - q1) <= tol and abs(p2 - q2) <= tol
    swap = c1 == e2 and c2 == e1 and abs(p1 - q2) <= tol and abs(p2 - q1) <= tol
    return same or swap


def run_calls(args, meta):
    calls = []
    with open(args.pred) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        missing = [c for c in CALL_COLS if c not in hdr]
        if missing:
            sys.exit("FATAL --mode calls: %s lacks column(s) %s" % (args.pred, ", ".join(missing)))
        ix = {c: hdr.index(c) for c in CALL_COLS}
        for n, line in enumerate(fh, 2):
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            try:
                calls.append(((f[ix["chrom1"]], int(f[ix["pos1"]])), (f[ix["chrom2"]], int(f[ix["pos2"]]))))
            except (ValueError, IndexError):
                sys.exit("FATAL --mode calls: %s line %d: chrom1/pos1/chrom2/pos2 unreadable" % (args.pred, n))
    by_chrom = defaultdict(list)
    for k, (a, b) in enumerate(calls):
        by_chrom[a[0]].append((a[1], k))
        by_chrom[b[0]].append((b[1], k))
    tol = args.variant_tol
    per_class = defaultdict(lambda: [0, 0, 0, 0])
    rows = []
    hit_calls = set()
    for tid in sorted(meta):
        r = meta[tid]
        v = parse_variant(r.get("variant", ""))
        if not v or v.get("type") == "WT":
            continue
        cls = r["class"]
        near = set()
        for c, lo, hi in _gene_loci(v):
            for pos, k in by_chrom.get(c, ()):
                if lo <= pos <= hi:
                    near.add(k)
        gene_hit = 1 if near else 0
        strict = 0
        if near:
            pairs = _event_pairs(v)
            wob = cls in WOBBLE_DECOYS and v.get("type") in ("EE", "NEJ")
            if wob:
                planted, native = _wobble_junctions(v)
                pc = _parse_bp(v["bp"])[0][0]
            for k in near:
                a, b = calls[k]
                if wob:
                    if a[0] == pc and b[0] == pc:
                        j = (min(a[1], b[1]), max(a[1], b[1]))
                        if (abs(j[0] - planted[0]) <= tol and abs(j[1] - planted[1]) <= tol
                                and abs(j[0] - planted[0]) + abs(j[1] - planted[1])
                                < abs(j[0] - native[0]) + abs(j[1] - native[1])):
                            strict = 1
                elif any(_pair_near((a, b), pr, tol) for pr in pairs):
                    strict = 1
            hit_calls |= near
        rows.append((tid, cls, v.get("type", ""), gene_hit, strict))
        pc_ = per_class[cls]
        pc_[0] += 1
        pc_[1] += gene_hit
        pc_[2] += strict
    os.makedirs(args.out_dir, exist_ok=True)
    with open(os.path.join(args.out_dir, "variant_calls.tsv"), "w") as f:
        f.write("# --mode calls: gene_hit = the gene-level rule (a call end in the planted gene's span, either\n")
        f.write("# partner, or the unpartnered block); strict_hit = the call's two ends match the event's coordinates\n")
        f.write("# within --variant-tol (a wobble decoy: also nearer the planted junction than the native one).\n")
        f.write("transcript_id\tclass\tvariant_type\tgene_hit\tstrict_hit\n")
        for row in rows:
            f.write("\t".join(str(x) for x in row) + "\n")
    with open(os.path.join(args.out_dir, "variant_recall.tsv"), "w") as f:
        f.write("# --mode calls per-class variant recall; a decoy_* row's gene_hit is a FALSE POSITIVE.\n")
        f.write("class\tn\tgene_hit\tstrict_hit\tstrict_na\trecall_gene\trecall_strict\n")
        for cls in sorted(per_class):
            n, g, st, na = per_class[cls]
            f.write(f"{cls}\t{n}\t{g}\t{st}\t{na}\t{(g / n if n else 0):.4f}\t{(st / n if n else float('nan')):.4f}\n")
    with open(os.path.join(args.out_dir, "calls_summary.tsv"), "w") as f:
        f.write("tool\tcalls\tcalls_in_a_planted_gene\tplanted_rows\n")
        f.write("%s\t%d\t%d\t%d\n" % (args.tool or os.path.basename(args.pred), len(calls), len(hit_calls), len(rows)))
    pos = {c: v for c, v in per_class.items() if c in POSITIVE}
    neg = {c: v for c, v in per_class.items() if c in NEGATIVE}
    sys.stderr.write("[sweep:calls] %s: %d calls, %d in a planted gene\n"
                     % (args.tool or args.pred, len(calls), len(hit_calls)))
    sys.stderr.write("[sweep:calls] gene-level recall  "
                     + "  ".join(f"{c}={v[1]}/{v[0]}" for c, v in sorted(pos.items())) + "\n")
    sys.stderr.write("[sweep:calls] gene-level decoy FP "
                     + "  ".join(f"{c}={v[1]}/{v[0]}" for c, v in sorted(neg.items())) + "\n")
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--labels", required=True, help="per-transcript labels table")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--mode", choices=("gtf", "calls"), required=True,
                    help="gtf = score a tool's transcript models; "
                         "calls = score a variant caller's call table")
    ap.add_argument("--pred", help="--mode gtf: a tool's transcript models (GTF or GFF3); "
                    "--mode calls: a variant caller's call table")
    ap.add_argument("--known-gtf", help="--mode gtf: the annotation; calls that only "
                    "re-state it are dropped before scoring")
    ap.add_argument("--tool", default="", help="a name for the summary row")
    ap.add_argument("--variant-tol", type=int, default=VARIANT_TOL,
                    help="breakpoint tolerance (bp) of the strict variant-level "
                         "hit rule (default 10). Inert on a labels table "
                         "without a `variant` column")
    args = ap.parse_args(argv)

    if not args.pred:
        ap.error("--pred is required for --mode %s" % args.mode)
    meta = load_truth(args.labels)
    if args.mode == "gtf":
        return run_gtf(args, meta)
    return run_calls(args, meta)


if __name__ == "__main__":
    sys.exit(main())
