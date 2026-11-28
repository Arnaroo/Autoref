#!/usr/bin/env python3
import argparse, csv, sys


csv.field_size_limit(10**9)
SIDE = ["contig_id", "overlapping_genes", "varsize", "supporting_read_count", "VAF_sum_WT_TPM", "junction_VAF", "TPM",
        "COSMIC_tier", "COSMIC_fusion", "logFC", "FDR"]


def contig(c):
    c = c[3:] if c.startswith("chr") else c
    return "MT" if c == "M" else c


def ipos(x):
    try:
        return int(float(x))
    except (TypeError, ValueError):
        return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", required=True)
    ap.add_argument("--calls", required=True)
    ap.add_argument("--side", required=True)
    a = ap.parse_args()
    with open(a.results, newline="") as f:
        rd = csv.DictReader(f, delimiter="\t")
        cols = rd.fieldnames
        rows = list(rd)
    seen, copies, differing, skipped = {}, {}, 0, 0
    for r in rows:
        vid = r.get("variant_id", "")
        if vid in seen:
            copies[vid] += 1
            if [r.get(c) for c in cols] != [seen[vid].get(c) for c in cols]:
                differing += 1
            continue
        seen[vid] = r
        copies[vid] = 1
    with open(a.calls, "w") as fc, open(a.side, "w") as fs:
        fc.write("call_id\tchrom1\tpos1\tstrand1\tchrom2\tpos2\tstrand2\tvartype\tscore\n")
        fs.write("call_id\tchr1_lindtie\tpos1_lindtie\tchr2_lindtie\tpos2_lindtie\tvartype\tcopies\t" + "\t".join(SIDE) + "\n")
        for vid, r in seen.items():
            p1, p2 = ipos(r.get("pos1")), ipos(r.get("pos2"))
            c1, c2 = r.get("chr1", ""), r.get("chr2", "")
            if p1 is None or not c1 or c1 == "NA":
                skipped += 1
                continue
            if p2 is None or not c2 or c2 == "NA":
                c2, p2 = c1, p1
            s1 = r.get("strand1") if r.get("strand1") in ("+", "-") else "."
            s2 = r.get("strand2") if r.get("strand2") in ("+", "-") else "."
            fc.write("\t".join(str(x) for x in [vid, contig(c1), p1, s1, contig(c2), p2, s2,
                                                r.get("variant_type", ""), r.get("variant_score", "")]) + "\n")
            fs.write("\t".join(str(x) for x in [vid, c1, p1, c2, p2, r.get("variant_type", ""), copies[vid]]
                               + [r.get(k, "") for k in SIDE]) + "\n")
    sys.stderr.write("[lindtie_to_calls] %s: %d rows, %d distinct variant_id, %d exact repeats dropped, "
                     "%d repeats that differ in some column (first kept), %d without a usable breakpoint\n"
                     % (a.results, len(rows), len(seen), len(rows) - len(seen) - differing, differing, skipped))


if __name__ == "__main__":
    main()
