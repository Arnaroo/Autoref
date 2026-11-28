#!/usr/bin/env python3
import argparse, csv, collections, os, sys


csv.field_size_limit(10**9)


POS = ["fus_canonical", "fus_ee", "fus_ne", "fus_ins", "fus_unpartnered", "tsv_del", "tsv_ins", "tsv_itd", "tsv_ptd",
       "tsv_inv", "nsv_ee", "nsv_ne", "nsv_ri", "nsv_te", "nsv_us"]
NEG = ["decoy_tsv_del", "decoy_tsv_ins", "decoy_tsv_itd", "decoy_nsv_ee", "decoy_nsv_te"]
CONSISTENT = {
    "fus_canonical": {"FUS"}, "fus_ee": {"FUS"}, "fus_ne": {"FUS"}, "fus_ins": {"FUS"},
    "fus_unpartnered": {"FUS", "UN"},
    "tsv_del": {"DEL", "NEJ"}, "tsv_ins": {"INS"}, "tsv_itd": {"INS"},
    "tsv_ptd": {"IGR"}, "tsv_inv": {"IGR", "UN"},
    "nsv_ee": {"EE"}, "nsv_ne": {"NE"}, "nsv_ri": {"RI"}, "nsv_te": {"NEJ", "PNJ"}, "nsv_us": {"AS"},
}
LCLASSES = ["FUS", "IGR", "UN", "INS", "DEL", "EE", "NE", "RI", "AS", "NEJ", "PNJ"]


def parse_variant(s):
    out = {}
    for part in (s or "").split(";"):
        if "=" in part:
            k, v = part.split("=", 1)
            out[k] = v
    return out


def parse_iv(s):
    s = s.split("(")[0]
    c, r = s.rsplit(":", 1)
    lo, hi = r.split("-", 1)
    return c, int(lo), int(hi)


def gene_loci(v):
    return [parse_iv(v[k]) for k in ("locus", "locus2", "block") if v.get(k)]


def footprint(chrom, coords):
    pts = []
    for blk in (coords or "").split(","):
        if "-" in blk:
            a, b = blk.split("-", 1)
            try:
                pts += [int(a), int(b)]
            except ValueError:
                pass
    return (chrom, min(pts), max(pts)) if chrom and pts else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--labels", required=True)
    ap.add_argument("--side", required=True, help="lindtie_to_calls.py's side table")
    ap.add_argument("--span-rule", choices=("nonfus", "all", "none"), default="none")
    ap.add_argument("--scorer-calls", required=True)
    ap.add_argument("--arm", required=True)
    ap.add_argument("--out-dir", required=True)
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)

    calls = list(csv.DictReader(open(a.side, newline=""), delimiter="\t"))
    def norm(ch):
        ch = ch[3:] if ch.startswith("chr") else ch
        return "MT" if ch == "M" else ch
    ends = collections.defaultdict(list)
    spans = collections.defaultdict(list)
    for i, c in enumerate(calls):
        p1, p2 = int(c["pos1_lindtie"]), int(c["pos2_lindtie"])
        c1, c2 = norm(c["chr1_lindtie"]), norm(c["chr2_lindtie"])
        ends[c1].append((p1, i))
        ends[c2].append((p2, i))
        if c1 == c2 and (a.span_rule == "all" or (a.span_rule == "nonfus" and c["vartype"] != "FUS")):
            spans[c1].append((min(p1, p2), max(p1, p2), i))

    def hits_in(iv):
        ch, lo, hi = iv
        h = {i for p, i in ends.get(ch, ()) if lo <= p <= hi}
        h |= {i for s, e, i in spans.get(ch, ()) if s <= hi and e >= lo}
        return h

    labels = list(csv.DictReader(open(a.labels, newline=""), delimiter="\t"))
    planted, footprints = [], []
    for r in labels:
        v = parse_variant(r.get("variant", ""))
        if v:
            if v.get("type") != "WT":
                planted.append((r["transcript_id"], r["class"], v))
        else:
            for ch, co in ((r.get("chr"), r.get("coords")), (r.get("mate_chr"), r.get("mate_coords"))):
                fp = footprint(ch, co)
                if fp:
                    footprints.append((r["transcript_id"], r["class"], fp))

    scorer = {}
    with open(a.scorer_calls) as f:
        for line in f:
            if line.startswith("#") or line.startswith("transcript_id"):
                continue
            t = line.rstrip("\n").split("\t")
            scorer[t[0]] = int(t[3])

    mism, per_row = [], {}
    for tid, cls, v in planted:
        hit = set()
        for iv in gene_loci(v):
            hit |= hits_in(iv)
        per_row[tid] = (cls, hit)
        mine = 1 if hit else 0
        if scorer.get(tid) is None or scorer[tid] != mine:
            mism.append((tid, cls, mine, scorer.get(tid)))
    with open(os.path.join(a.out_dir, "gate_%s.txt" % a.arm), "w") as f:
        f.write("span rule %s; planted rows %d; re-derived gene hits %d; scorer gene hits %d; mismatches %d\n"
                % (a.span_rule, len(planted), sum(1 for c, h in per_row.values() if h),
                   sum(scorer.get(t, 0) for t, _, _ in planted), len(mism)))
        for m in mism[:50]:
            f.write("mismatch\t%s\t%s\tmine=%s\tscorer=%s\n" % m)

    out = []
    for cls in POS + NEG:
        rows = [(t, h) for t, (c, h) in per_row.items() if c == cls]
        n = len(rows)
        hit_rows = [(t, h) for t, h in rows if h]
        dist = collections.Counter(calls[i]["vartype"] for t, h in hit_rows for i in h)
        cons = None
        if cls in CONSISTENT:
            cons = sum(1 for t, h in hit_rows if any(calls[i]["vartype"] in CONSISTENT[cls] for i in h))
        out.append((cls, n, len(hit_rows), cons, dist))
    with open(os.path.join(a.out_dir, "class_report_%s.tsv" % a.arm), "w") as f:
        f.write("class\tn\tgene_hit\tconsistent_hit_rows\t" + "\t".join("calls_" + k for k in LCLASSES) + "\n")
        for cls, n, g, cons, dist in out:
            f.write("%s\t%d\t%d\t%s\t%s\n" % (cls, n, g, "" if cons is None else cons,
                                            "\t".join(str(dist.get(k, 0)) for k in LCLASSES)))

    pos_iv = [iv for t, c, v in planted if c in POS for iv in gene_loci(v)]
    neg_iv = [iv for t, c, v in planted if c in NEG for iv in gene_loci(v)]
    footprint_iv = [fp for t, c, fp in footprints]
    hit_pos = set().union(*[hits_in(iv) for iv in pos_iv]) if pos_iv else set()
    hit_neg = set().union(*[hits_in(iv) for iv in neg_iv]) if neg_iv else set()
    hit_footprint = set().union(*[hits_in(iv) for iv in footprint_iv]) if footprint_iv else set()
    attr = collections.Counter()
    attr_cls = collections.defaultdict(collections.Counter)
    for i, c in enumerate(calls):
        k = ("positive_gene" if i in hit_pos else "decoy_gene" if i in hit_neg else
             "row_footprint" if i in hit_footprint else "nothing_planted")
        attr[k] += 1
        attr_cls[k][c["vartype"]] += 1
    with open(os.path.join(a.out_dir, "attribution_%s.tsv" % a.arm), "w") as f:
        f.write("attribution\trows\t" + "\t".join(LCLASSES) + "\n")
        for k in ("positive_gene", "decoy_gene", "row_footprint", "nothing_planted"):
            f.write("%s\t%d\t%s\n" % (k, attr[k], "\t".join(str(attr_cls[k].get(x, 0)) for x in LCLASSES)))

    print("## %s\n" % a.arm)
    print("gate: %d planted rows, %d mismatches against the scorer\n" % (len(planted), len(mism)))
    print("| class | n | gene hits | consistent class | LINDTIE classes of the hitting calls |")
    print("|---|---|---|---|---|")
    for cls, n, g, cons, dist in out:
        d = ", ".join("%s %d" % (k, v) for k, v in dist.most_common())
        print("| %s | %d | %d | %s | %s |" % (cls, n, g, "" if cons is None else "%d of %d" % (cons, g), d))
    tot = len(calls)
    print("\nattribution of the %d rows: " % tot + "; ".join("%s %d" % (k, attr[k]) for k in
          ("positive_gene", "decoy_gene", "row_footprint", "nothing_planted")))
    return 3 if mism else 0


if __name__ == "__main__":
    sys.exit(main())
