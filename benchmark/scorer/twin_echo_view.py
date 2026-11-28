#!/usr/bin/env python3
import argparse
import sys


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--join", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--classes", default="wt_allele")
    a = ap.parse_args()
    non_target = {c for c in a.classes.split(",") if c}
    n = m = 0
    with open(a.join) as fh, open(a.out, "w") as out:
        header = fh.readline()
        out.write(header)
        cols = header.rstrip("\n").split("\t")
        need = ("best_truth", "truth_class", "truth_frag_mode", "matched")
        if any(c not in cols for c in need):
            sys.exit("FATAL twin_echo_view: %s lacks one of %s" % (a.join, need))
        ix = {c: cols.index(c) for c in need}
        for line in fh:
            if not line.strip():
                continue
            n += 1
            f = line.rstrip("\n").split("\t")
            if f[ix["truth_class"]] in non_target:
                m += 1
                f[ix["best_truth"]] = "__none__"
                f[ix["truth_class"]] = "__none__"
                f[ix["truth_frag_mode"]] = ""
                f[ix["matched"]] = "0"
            out.write("\t".join(f) + "\n")
    sys.stderr.write("[twin_echo_view] %s: rows %d, twin-matched %d rewritten\n" % (a.join, n, m))


if __name__ == "__main__":
    main()
