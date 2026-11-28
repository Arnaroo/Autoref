#!/usr/bin/env python3
import argparse, os, re, sys
from collections import defaultdict


NON_TARGET_CLASSES = {"wt_allele"}


GTF_ATTR = re.compile(r'(\w+)\s+"([^"]*)"')
GFF_ATTR = re.compile(r'(\w+)=([^;]*)')


def parse_attrs(field, gff3):
    d = {}
    if gff3:
        for m in GFF_ATTR.finditer(field):
            d[m.group(1)] = m.group(2)
    else:
        for m in GTF_ATTR.finditer(field):
            d[m.group(1)] = m.group(2)
    return d


def load_pred(path):
    gff3 = path.endswith(".gff3") or path.endswith(".gff")
    tx = {}
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            chrom, _, ftype, start, end, _, strand, _, attrs = f[:9]
            if ftype != "exon":
                continue
            a = parse_attrs(attrs, gff3)
            tid = a.get("transcript_id") or a.get("Parent") or a.get("ID")
            if not tid:
                continue
            try:
                s, e = int(start), int(end)
            except ValueError:
                continue
            rec = tx.setdefault(tid, dict(chrom=chrom, strand=strand,
                                          exons=[], attrs=a))
            rec["exons"].append((s, e))
            for k, v in a.items():
                rec["attrs"].setdefault(k, v)
    return tx


def parse_exons(s):
    out = []
    for part in (s or "").split(","):
        part = part.strip()
        if not part or "-" not in part:
            continue
        a, b = part.split("-", 1)
        try:
            out.append((int(a), int(b)))
        except ValueError:
            continue
    return out


def load_gff3_strand(path):
    tid2strand = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "transcript":
                continue
            m = re.search(r"ID=([^;]+)", f[8])
            if m:
                tid2strand[m.group(1)] = f[6]
    return tid2strand


def load_truth(labels_path, truth_gff=None):
    if truth_gff is None:
        sib = os.path.join(os.path.dirname(os.path.abspath(labels_path)),
                           "truth.gff3")
        if os.path.exists(sib):
            truth_gff = sib
    gff_strand = load_gff3_strand(truth_gff) if truth_gff else {}
    n_filled = 0
    by_chrom = defaultdict(list)
    with open(labels_path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        idx = {h: i for i, h in enumerate(header)}
        for line in fh:
            if not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) != len(header):
                continue
            exons = parse_exons(f[idx["coords"]])
            if not exons:
                continue
            tid = f[idx["transcript_id"]]
            strand = f[idx["strand"]] if "strand" in idx else "."
            if strand in (".", "") and tid in gff_strand:
                strand = gff_strand[tid]
                n_filled += 1
            fmode = f[idx["frag_mode"]] if "frag_mode" in idx else ""
            tlen = sum(e - s + 1 for s, e in exons)
            by_chrom[f[idx["chr"]]].append(
                (tid, f[idx["class"]], exons, strand, fmode, tlen))
    if gff_strand:
        sys.stderr.write(f"[overlap_join] truth strand from {truth_gff}: "
                         f"filled {n_filled} truths\n")
    return by_chrom


def overlap_len(a, b):
    tot = 0
    for s1, e1 in a:
        for s2, e2 in b:
            lo, hi = max(s1, s2), min(e1, e2)
            if hi >= lo:
                tot += hi - lo + 1
    return tot


def fnum(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--pred", required=True)
    ap.add_argument("--labels", required=True)
    ap.add_argument("--truth-gff3", default=None,
                    help="GFF3 supplying truth strand when labels.tsv lacks it "
                         "(default: sibling truth.gff3 of --labels if present)")
    ap.add_argument("--tool", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--min-overlap", type=float, default=0.30)
    ap.add_argument("--score-attr", default="")
    ap.add_argument("--score-invert", action="store_true")
    args = ap.parse_args(argv)

    pred = load_pred(args.pred)
    truth = load_truth(args.labels, args.truth_gff3)

    n_match = 0
    with open(args.out, "w") as out:
        out.write("tool\tpred_id\tchrom\tstrand\tn_exons\tpred_len\tscore\t"
                  "best_truth\ttruth_class\ttruth_frag_mode\toverlap_bp\t"
                  "overlap_frac\tmatched\tjaccard\n")
        for tid, rec in sorted(pred.items()):
            ex = sorted(rec["exons"])
            plen = sum(e - s + 1 for s, e in ex)
            if plen == 0:
                continue
            score = ""
            if args.score_attr:
                sv = fnum(rec["attrs"].get(args.score_attr))
                if sv is not None:
                    score = f"{(-sv if args.score_invert else sv):.6g}"
            max_ov = 0
            best = None
            for t_id, cls, tex, tstrand, fmode, tlen in truth.get(rec["chrom"], ()):
                if (rec["strand"] not in (".", "") and tstrand not in (".", "")
                        and rec["strand"] != tstrand):
                    continue
                ov = overlap_len(ex, tex)
                if ov > max_ov:
                    max_ov = ov
                if ov == 0 or ov / plen < args.min_overlap:
                    continue
                union = plen + tlen - ov
                if best is None:
                    best = (ov, union, t_id, cls, fmode)
                    continue
                lhs, rhs = ov * best[1], best[0] * union
                if lhs > rhs or (lhs == rhs and cls in NON_TARGET_CLASSES
                                 and best[3] not in NON_TARGET_CLASSES):
                    best = (ov, union, t_id, cls, fmode)
            if best is not None:
                ov, union, t_id, cls, fmode = best
                frac, jac = ov / plen, ov / union
                matched = 1
                n_match += 1
            else:
                t_id, cls, fmode = "__none__", "__none__", ""
                ov, frac, jac = max_ov, max_ov / plen, 0.0
                matched = 0
            out.write(f"{args.tool}\t{tid}\t{rec['chrom']}\t{rec['strand']}\t"
                      f"{len(ex)}\t{plen}\t{score}\t{t_id}\t{cls}\t{fmode}\t"
                      f"{ov}\t{frac:.4f}\t{matched}\t{jac:.4f}\n")

    sys.stderr.write(f"[overlap_join] tool={args.tool} predictions={len(pred)} "
                     f"matched>={args.min_overlap}:{n_match}\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
