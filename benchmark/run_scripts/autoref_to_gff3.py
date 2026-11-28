#!/usr/bin/env python3
import argparse, sys


def read_header_and_rows(path):
    header = None
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if header is None:
                header = f
                continue
            if len(f) != len(header):
                continue
            yield dict(zip(header, f))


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


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--discoveries", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--score-col", default="combined",
                    help="discoveries column lifted as the GFF3 `score` attribute")
    ap.add_argument("--source", default="autoref")
    args = ap.parse_args(argv)

    n_tx = n_exon = n_skipped = 0
    with open(args.out, "w") as out:
        out.write("##gff-version 3\n")
        for row in read_header_and_rows(args.discoveries):
            tid = row.get("transcript_id")
            chrom = row.get("chrom")
            strand = row.get("strand") or "."
            exons = parse_exons(row.get("exons", ""))
            score = row.get(args.score_col, "")
            if not tid or not chrom or not exons:
                n_skipped += 1
                continue
            try:
                col6 = f"{float(score):.6g}"
            except (TypeError, ValueError):
                col6 = "."
            gid = row.get("gene_id") or (tid + ".g")
            cat = row.get("category", "")
            t_start = min(s for s, _ in exons)
            t_end = max(e for _, e in exons)
            out.write("\t".join((chrom, args.source, "transcript", str(t_start),
                                 str(t_end), col6, strand, ".",
                                 f"ID={tid};gene_id={gid};category={cat};"
                                 f"score={col6}")) + "\n")
            for s, e in exons:
                out.write("\t".join((chrom, args.source, "exon", str(s), str(e),
                                     col6, strand, ".",
                                     f"ID={tid};Parent={tid};transcript_id={tid};"
                                     f"score={col6}")) + "\n")
                n_exon += 1
            n_tx += 1
    sys.stderr.write(f"[autoref_to_gff3] {n_tx} transcripts / {n_exon} exons "
                     f"written to {args.out} ({n_skipped} rows skipped)\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
