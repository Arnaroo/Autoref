#!/usr/bin/env python3
import argparse
import csv
import os
import sys


ORDER = ["autoref", "autoref_permissive", "autoref_maximal", "autoref_junction", "stringtie2", "flair", "isoquant",
         "bambu", "lindtie_B", "lindtie_S"]


def read_recall(path):
    rows = {}
    with open(path) as fh:
        rd = csv.DictReader((l for l in fh if not l.startswith("#")), delimiter="\t")
        for r in rd:
            rows[r["class"]] = (int(r["n"]), int(r["gene_hit"]), int(r["strict_hit"]), int(r["strict_na"]))
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sweep", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    arms = [d for d in ORDER if os.path.isfile(os.path.join(a.sweep, d, "variant_recall.tsv"))]
    others = sorted(d for d in os.listdir(a.sweep) if d not in ORDER
                    and os.path.isfile(os.path.join(a.sweep, d, "variant_recall.tsv")))
    arms += others
    if not arms:
        sys.exit("FATAL: no <arm>/variant_recall.tsv under %s" % a.sweep)
    data = {arm: read_recall(os.path.join(a.sweep, arm, "variant_recall.tsv")) for arm in arms}
    classes = sorted(set(c for d in data.values() for c in d))
    n_of = {}
    for d in data.values():
        for c, (n, _, _, _) in d.items():
            n_of.setdefault(c, n)
            if n_of[c] != n:
                sys.exit("FATAL: class %s has n=%d in one sweep and %d in another" % (c, n_of[c], n))
    with open(a.out, "w") as f:
        f.write("class\tn\t" + "\t".join("%s_gene_hit\t%s_strict_hit" % (x, x) for x in arms) + "\n")
        for c in classes:
            cells = []
            for arm in arms:
                r = data[arm].get(c)
                if r is None:
                    cells += ["", ""]
                else:
                    n, g, s, na = r
                    cells += [str(g), "na" if na == n else str(s)]
            f.write("%s\t%d\t%s\n" % (c, n_of[c], "\t".join(cells)))
    md = a.out[:-4] + ".md" if a.out.endswith(".tsv") else a.out + ".md"
    with open(md, "w") as f:
        f.write("Per class: gene_hit / strict_hit (gene-level hits / strict hits of n; a decoy class's gene_hit is its false positives; "
                "strict_hit `na` where no exon chain can express the class under --mode gtf)\n\n")
        f.write("| class | n | " + " | ".join(arms) + " |\n|---|---|" + "---|" * len(arms) + "\n")
        for c in classes:
            cells = []
            for arm in arms:
                r = data[arm].get(c)
                if r is None:
                    cells.append("")
                else:
                    n, g, s, na = r
                    cells.append("%d / %s" % (g, "na" if na == n else str(s)))
            f.write("| %s | %d | %s |\n" % (c, n_of[c], " | ".join(cells)))
    sys.stderr.write("[variant_class_table] %d arms x %d classes -> %s\n" % (len(arms), len(classes), a.out))


if __name__ == "__main__":
    main()
