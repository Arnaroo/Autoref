#!/usr/bin/env python3
import argparse
import re
import sys


TID = re.compile(r'transcript_id\s+"([^"]+)"')
GID = re.compile(r'gene_id\s+"([^"]+)"')


def load_counts(path, mode="readlist"):
    counts = {}
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 2:
                continue
            iso = parts[0]
            if mode == "value":
                counts[iso] = parts[1].strip()
            else:
                counts[iso] = len([r for r in parts[1].split(",") if r])
    return counts


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--gtf", required=True)
    ap.add_argument("--readmap", required=True)
    ap.add_argument("--attr", default="reads")
    ap.add_argument("--map-mode", choices=("readlist", "value"),
                    default="readlist",
                    help="readlist: 2nd column is a comma-separated read list, "
                         "count it. value: 2nd column IS the number, use it.")
    ap.add_argument("--out", required=True)
    args = ap.parse_args(argv)

    counts = load_counts(args.readmap, args.map_mode)
    n_tag = 0
    n_line = 0
    with open(args.gtf) as fin, open(args.out, "w") as fout:
        for line in fin:
            if line.startswith("#") or "\t" not in line:
                fout.write(line)
                continue
            m = TID.search(line)
            if not m:
                fout.write(line)
                continue
            tid = m.group(1)
            g = GID.search(line)
            c = counts.get(tid)
            if c is None and g is not None:
                c = counts.get(f"{tid}_{g.group(1)}")
            if c is None:
                fout.write(line)
                continue
            stripped = line.rstrip("\n")
            if not stripped.endswith(";"):
                stripped += ";"
            fout.write(f'{stripped} {args.attr} "{c}";\n')
            n_line += 1
            n_tag += 1

    sys.stderr.write(
        f"[add_readcount_attr] isoforms_in_map={len(counts)} "
        f"gtf_lines_tagged={n_line} attr={args.attr}\n")

    if counts and n_tag == 0:
        sys.stderr.write(
            f"FATAL add_readcount_attr: read {len(counts)} isoforms from "
            f"{args.readmap} and matched NONE of them against transcript_id "
            f"(or transcript_id_gene_id) in {args.gtf}.\n"
            "      The output GTF is a byte-for-byte copy of the input and carries "
            "no confidence attribute.\n"
            "      The map key does not match the GTF's transcript ids; fix the key, do not "
            "let the arm proceed unscored.\n")
        return 5
    return 0


if __name__ == "__main__":
    sys.exit(main())
