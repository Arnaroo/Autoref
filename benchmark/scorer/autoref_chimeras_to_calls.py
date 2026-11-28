#!/usr/bin/env python3
import argparse
import csv
import sys


NEED = ("chimera_id", "class", "donor_chrom", "donor_strand", "donor_pos", "acceptor_chrom", "acceptor_strand",
        "acceptor_pos", "n_reads")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chimeras", required=True)
    ap.add_argument("--calls", required=True)
    ap.add_argument("--classes", default="")
    a = ap.parse_args()
    keep = set(x for x in a.classes.split(",") if x)
    with open(a.chimeras, newline="") as fh:
        lines = [l for l in fh if not l.startswith("#")]
    rd = csv.DictReader(lines, delimiter="\t")
    missing = [c for c in NEED if c not in (rd.fieldnames or [])]
    if missing:
        sys.exit("FATAL: %s lacks column(s) %s" % (a.chimeras, ", ".join(missing)))
    n = 0
    seen = set()
    with open(a.calls, "w") as out:
        out.write("call_id\tchrom1\tpos1\tstrand1\tchrom2\tpos2\tstrand2\tvartype\tscore\n")
        for r in rd:
            if keep and r["class"] not in keep:
                continue
            if r["chimera_id"] in seen:
                sys.exit("FATAL: %s repeats chimera_id %s" % (a.chimeras, r["chimera_id"]))
            seen.add(r["chimera_id"])
            out.write("\t".join((r["chimera_id"], r["donor_chrom"], str(int(r["donor_pos"])), r["donor_strand"],
                                 r["acceptor_chrom"], str(int(r["acceptor_pos"])), r["acceptor_strand"], r["class"],
                                 r["n_reads"])) + "\n")
            n += 1
    sys.stderr.write("[autoref_chimeras_to_calls] %d calls -> %s\n" % (n, a.calls))


if __name__ == "__main__":
    main()
