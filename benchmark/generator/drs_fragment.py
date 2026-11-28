#!/usr/bin/env python3
import argparse, os, random, sys


REACH_BETA = {
    "clean":    (5.0, 1.0),
    "mild":     (2.0, 2.0),
    "degraded": (1.0, 3.0),
}
MIN_FRAG = 50


DEGRADED_ANCHOR_FRAC = 0.20
DEGRADED_ANCHOR_BETA = (5.0, 1.0)
DEGRADED_TAG_BETA    = (1.0, 3.0)


HARD_CUT_MEAN  = 0.55
HARD_CUT_CONC  = 40.0
SOFT_ANCHOR_FRAC = 0.20
SOFT_ANCHOR_BETA = (5.0, 1.0)
SOFT_TAPER_BETA  = (2.0, 2.5)


def _beta_from_mean_conc(mean, conc):
    a = conc * mean
    b = conc * (1.0 - mean)
    return a, b


def read_fasta(path):
    name, buf = None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(buf)
                name, buf = line[1:].split()[0], []
            elif line:
                buf.append(line)
    if name is not None:
        yield name, "".join(buf)


def read_labels(path):
    rows = {}
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) != len(header):
                continue
            d = dict(zip(header, f))
            rows[d["transcript_id"]] = d
    return rows


def draw_reach(rng, integrity, frag_mode="drs3p"):
    if frag_mode == "trunc3p_hard":
        a, b = _beta_from_mean_conc(HARD_CUT_MEAN, HARD_CUT_CONC)
        return rng.betavariate(a, b)
    if frag_mode == "trunc3p_soft":
        a, b = (SOFT_ANCHOR_BETA if rng.random() < SOFT_ANCHOR_FRAC
                else SOFT_TAPER_BETA)
        return rng.betavariate(a, b)
    if integrity == "degraded":
        a, b = (DEGRADED_ANCHOR_BETA if rng.random() < DEGRADED_ANCHOR_FRAC
                else DEGRADED_TAG_BETA)
        return rng.betavariate(a, b)
    a, b = REACH_BETA.get(integrity, REACH_BETA["mild"])
    return rng.betavariate(a, b)


def fragment_transcript(rng, seq, integrity, target_cov, frag_mode="drs3p"):
    L = len(seq)
    five_anchored = frag_mode.startswith("trunc3p")
    frags = []
    for _ in range(target_cov):
        reach = draw_reach(rng, integrity, frag_mode)
        flen = max(MIN_FRAG, int(round(reach * L)))
        flen = min(flen, L)
        if five_anchored:
            start, end = 1, flen
        else:
            start, end = L - flen + 1, L
        frags.append((start, end, reach, flen))
    return frags


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--corpus-dir", required=True,
                    help="Phase-1 output dir (truth_transcripts.fasta + labels.tsv)")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--cov-scale", type=float, default=1.0,
                    help="multiply every target_cov (integer round, min 1)")
    args = ap.parse_args(argv)

    seqs = dict(read_fasta(os.path.join(args.corpus_dir, "truth_transcripts.fasta")))
    labels = read_labels(os.path.join(args.corpus_dir, "labels.tsv"))
    os.makedirs(args.out_dir, exist_ok=True)

    rng = random.Random(args.seed)
    fa = open(os.path.join(args.out_dir, "fragments.fasta"), "w")
    man = open(os.path.join(args.out_dir, "fragments.tsv"), "w")
    man.write("\t".join(("fragment_id", "transcript_id", "class", "frag_start",
                         "frag_end", "frag_len", "reach", "integrity",
                         "target_cov", "frag_mode", "anchor")) + "\n")

    n_frag = 0
    for tid in sorted(seqs):
        seq = seqs[tid]
        meta = labels.get(tid)
        if meta is None or not seq:
            continue
        integrity = meta.get("integrity", "mild")
        frag_mode = meta.get("frag_mode", "drs3p") or "drs3p"
        anchor = "5p" if frag_mode.startswith("trunc3p") else "3p"
        cov = max(1, int(round(int(meta.get("target_cov", 1)) * args.cov_scale)))
        for k, (s, e, reach, flen) in enumerate(
                fragment_transcript(rng, seq, integrity, cov, frag_mode)):
            frag_id = f"{tid}|mol{k:03d}"
            fa.write(f">{frag_id}\n")
            sub = seq[s - 1:e]
            for i in range(0, len(sub), 80):
                fa.write(sub[i:i + 80] + "\n")
            man.write("\t".join(str(x) for x in (
                frag_id, tid, meta["class"], s, e, flen,
                f"{reach:.4f}", integrity, cov, frag_mode, anchor)) + "\n")
            n_frag += 1
    fa.close()
    man.close()
    sys.stderr.write(f"[drs] wrote {n_frag} fragments from {len(seqs)} transcripts "
                     f"to {args.out_dir}\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
