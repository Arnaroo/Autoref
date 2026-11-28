#!/usr/bin/env python3
import argparse, os, sys


def split_view(path, out_path, pattern="ENST", col="pred_id"):
    n_in = n_echo = 0
    with open(path) as fh, open(out_path, "w") as out:
        header = fh.readline()
        if not header:
            raise SystemExit(f"FATAL novel_view: empty file (no header): {path}")
        out.write(header)
        names = header.rstrip("\n").split("\t")
        if col not in names:
            raise SystemExit(
                f"FATAL novel_view: no '{col}' column in {path}\n"
                f"       columns: {names}\n"
                f"       (overlap_join.py writes pred_id second; if that changed, "
                f"this file must change with it rather than guess)")
        idx = names.index(col)
        for line in fh:
            if not line.strip():
                continue
            n_in += 1
            f = line.rstrip("\n").split("\t")
            if idx < len(f) and pattern in f[idx]:
                n_echo += 1
                continue
            out.write(line)
    return n_in, n_echo, n_in - n_echo


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--join", required=True, help="an overlap_join.py output TSV")
    ap.add_argument("--out", required=True, help="the novel-only view")
    ap.add_argument("--pattern", default="ENST",
                    help="echo marker sought in pred_id (default ENST)")
    args = ap.parse_args(argv)

    n_in, n_echo, n_kept = split_view(args.join, args.out, args.pattern)
    frac = (n_echo / n_in) if n_in else 0.0
    sys.stderr.write(
        f"[novel_view] {os.path.basename(args.join)}: {n_in} predictions, "
        f"{n_echo} echoes ({frac:.4f}), {n_kept} novel -> {args.out}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
