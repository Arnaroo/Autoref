#!/usr/bin/env python3
import argparse
import collections
import os
import sys


PASS, FAIL, INCONCLUSIVE = 0, 1, 2


def transcript_key(fragment_name):
    return fragment_name.rsplit("|mol", 1)[0]


def read_source(header):
    parts = header[1:].rstrip("\n").split()
    if len(parts) < 2:
        return None
    return parts[1].split(",")[0]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", required=True)
    ap.add_argument("--reads", default="reads.fastq")
    ap.add_argument("--labels", default="labels.tsv")
    ap.add_argument("--expect-transcripts", type=int)
    ap.add_argument("--expect-observed", type=int)
    ap.add_argument("--expect-zero-transcripts", type=int)
    ap.add_argument("--max-zero-frac", type=float)
    ap.add_argument("--per-class", action="store_true")
    a = ap.parse_args()

    if not os.path.isdir(a.dir):
        print(f"check_read_coverage: INCONCLUSIVE: no such directory: {a.dir}")
        return INCONCLUSIVE
    reads_p = os.path.join(a.dir, a.reads)
    labels_p = os.path.join(a.dir, a.labels)
    for p in (reads_p, labels_p):
        if not os.path.isfile(p):
            print(f"check_read_coverage: INCONCLUSIVE: missing {p}")
            print("  Nothing was measured. This is not a pass.")
            return INCONCLUSIVE

    labels = {}
    with open(labels_p, encoding="utf-8") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        if not hdr or hdr[0] != "transcript_id":
            print(f"check_read_coverage: INCONCLUSIVE: {a.labels} has no transcript_id column")
            return INCONCLUSIVE
        ci = hdr.index("class") if "class" in hdr else None
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f and f[0]:
                labels[f[0]] = f[ci] if ci is not None and len(f) > ci else "<no-class>"

    per_tx = collections.Counter()
    n_reads = 0
    headerless = 0
    with open(reads_p, encoding="utf-8", errors="replace") as fh:
        for i, line in enumerate(fh):
            if i % 4:
                continue
            n_reads += 1
            src = read_source(line)
            if src is None:
                headerless += 1
                continue
            per_tx[transcript_key(src)] += 1

    if headerless:
        print(f"check_read_coverage: INCONCLUSIVE: {headerless}/{n_reads} read headers "
              f"carry no source field")
        print("  These are not badread headers; the source of each read cannot be known.")
        return INCONCLUSIVE

    observed = set(per_tx)
    truth = set(labels)
    joined = observed & truth
    if not joined:
        print("check_read_coverage: INCONCLUSIVE: no read source joins to a labels row")
        print(f"  labels key sample : {sorted(truth)[:3]}")
        print(f"  read   key sample : {sorted(observed)[:3]}")
        print("  transcript_key() does not match this collection's naming. Nothing measured.")
        return INCONCLUSIVE
    orphan = observed - truth

    zero = sorted(truth - observed)
    n_truth, n_obs, n_zero = len(truth), len(joined), len(zero)
    zero_frac = n_zero / n_truth if n_truth else 0.0
    ceiling = 1.0 - zero_frac

    print(f"# derived by check_read_coverage.py from {a.dir}")
    print(f"# reads={a.reads} labels={a.labels}; one pass over each")
    print(f"reads total                    : {n_reads}")
    print(f"transcripts in truth set       : {n_truth}")
    print(f"transcripts with >=1 read      : {n_obs}")
    print(f"transcripts with ZERO reads    : {n_zero}  ({zero_frac:.4%})")
    print(f"per-transcript RECALL CEILING  : {ceiling:.4%}  "
          f"<- no tool can exceed this on this collection")
    if orphan:
        print(f"read sources NOT in labels     : {len(orphan)}  "
              f"sample={sorted(orphan)[:3]}")

    if a.per_class or zero:
        by_class = collections.Counter(labels[t] for t in zero)
        if by_class:
            print("zero-read transcripts by class :")
            tot_by_class = collections.Counter(labels.values())
            for cls, k in sorted(by_class.items(), key=lambda kv: (-kv[1], kv[0])):
                print(f"    {cls:<22} {k:>4} of {tot_by_class[cls]:>4}")

    fails = []
    if a.expect_transcripts is not None and n_truth != a.expect_transcripts:
        fails.append(f"transcripts: got {n_truth}, --expect-transcripts {a.expect_transcripts}")
    if a.expect_observed is not None and n_obs != a.expect_observed:
        fails.append(f"observed: got {n_obs}, --expect-observed {a.expect_observed}")
    if a.expect_zero_transcripts is not None and n_zero != a.expect_zero_transcripts:
        fails.append(f"zero-read: got {n_zero}, "
                     f"--expect-zero-transcripts {a.expect_zero_transcripts}")
    if a.max_zero_frac is not None and zero_frac > a.max_zero_frac:
        fails.append(f"zero fraction {zero_frac:.4%} exceeds --max-zero-frac "
                     f"{a.max_zero_frac:.4%}")

    if fails:
        print(f"\ncheck_read_coverage: FAIL ({FAIL})")
        for f in fails:
            print(f"  - {f}")
        return FAIL
    print(f"\ncheck_read_coverage: PASS  ({n_obs}/{n_truth} transcripts observable)")
    return PASS


if __name__ == "__main__":
    sys.exit(main())
