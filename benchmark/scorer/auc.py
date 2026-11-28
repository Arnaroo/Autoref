#!/usr/bin/env python3
import argparse, hashlib, math, random, sys, time


CALIB = 50


def is_decoy(cls):
    return cls.startswith("decoy_")


NON_TARGET_CLASSES = {"wt_allele"}


def fnum(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def auc_u(pos, neg):
    pos = [s for s in pos if s is not None and not math.isnan(s)]
    neg = [s for s in neg if s is not None and not math.isnan(s)]
    npos, nneg = len(pos), len(neg)
    if npos == 0 or nneg == 0:
        return float("nan")
    allv = sorted([(s, 0) for s in neg] + [(s, 1) for s in pos])
    ranks = [0.0] * len(allv)
    i = 0
    while i < len(allv):
        j = i
        while j + 1 < len(allv) and allv[j + 1][0] == allv[i][0]:
            j += 1
        avg = (i + j) / 2.0 + 1.0
        for k in range(i, j + 1):
            ranks[k] = avg
        i = j + 1
    sum_pos = sum(r for r, (_, lab) in zip(ranks, allv) if lab == 1)
    u = sum_pos - npos * (npos + 1) / 2.0
    return u / (npos * nneg)


def average_precision(pos, neg):
    pos = [s for s in pos if s is not None and not math.isnan(s)]
    neg = [s for s in neg if s is not None and not math.isnan(s)]
    npos, nneg = len(pos), len(neg)
    if npos == 0 or nneg == 0:
        return float("nan")
    items = sorted([(s, 1) for s in pos] + [(s, 0) for s in neg],
                   key=lambda t: -t[0])
    ap = 0.0
    tp = fp = 0
    prev_recall = 0.0
    i = 0
    n = len(items)
    while i < n:
        j = i
        while j + 1 < n and items[j + 1][0] == items[i][0]:
            j += 1
        for k in range(i, j + 1):
            if items[k][1] == 1:
                tp += 1
            else:
                fp += 1
        recall = tp / npos
        precision = tp / (tp + fp)
        ap += (recall - prev_recall) * precision
        prev_recall = recall
        i = j + 1
    return ap


def pctl(xs, q):
    s = sorted(xs)
    if not s:
        return float("nan")
    idx = q * (len(s) - 1)
    lo, hi = int(math.floor(idx)), int(math.ceil(idx))
    if lo == hi:
        return s[lo]
    return s[lo] + (s[hi] - s[lo]) * (idx - lo)


def boot_ci(pos, neg, stat, B, rng, progress=None):
    npos, nneg = len(pos), len(neg)
    out = []
    t0 = time.time()
    for i in range(B):
        ps = [pos[rng.randrange(npos)] for _ in range(npos)]
        ns = [neg[rng.randrange(nneg)] for _ in range(nneg)]
        v = stat(ps, ns)
        if not math.isnan(v):
            out.append(v)
        if progress is not None and i + 1 == CALIB and B > CALIB:
            per = (time.time() - t0) / CALIB
            sys.stderr.write(f"[auc]   {progress}: n={npos + nneg} "
                             f"projected {per * B:.0f} s for B={B}\n")
            sys.stderr.flush()
    if not out:
        return float("nan"), float("nan")
    return pctl(out, 0.025), pctl(out, 0.975)


def derive_seed(base, *parts):
    h = hashlib.sha256(("%d|" % base + "|".join(parts)).encode()).hexdigest()
    return int(h[:16], 16)


def load_join(path):
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            if not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) != len(header):
                continue
            yield dict(zip(header, f))


def split_contrast(rows, contrast):
    pos, neg, unscored, n_in = [], [], 0, 0
    for r in rows:
        cls = r.get("truth_class", "")
        matched = r.get("matched", "") == "1" and cls not in NON_TARGET_CLASSES
        s = fnum(r.get("score", ""))
        if matched and not is_decoy(cls):
            bucket = pos
        elif matched and is_decoy(cls):
            bucket = neg
        else:
            if contrast == "decoy_rej":
                continue
            bucket = neg
        n_in += 1
        if s is None:
            unscored += 1
            continue
        bucket.append(s)
    return pos, neg, unscored, n_in


def classify(pos, neg, n_unscored, n_in):
    if n_in == 0:
        return "NO_PREDICTIONS"
    if not pos and not neg:
        return "NO_SCORE"
    if not pos:
        return "NO_POSITIVES"
    if not neg:
        return "NO_NEGATIVES"
    if len(set(pos + neg)) == 1:
        return "CONSTANT_SCORE"
    return "PARTIAL_SCORE" if n_unscored else "OK"


COLS = ["tool", "contrast", "status", "n_pos", "n_neg", "n_unscored",
        "prevalence", "roc_auc", "roc_ci_lo", "roc_ci_hi",
        "pr_auc", "pr_ci_lo", "pr_ci_hi", "pr_auc_lift", "boot_B"]


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--joins", nargs="+", required=True,
                    help="one or more overlap_join.py output TSVs")
    ap.add_argument("--labels", default=None,
                    help="labels.tsv; accepted for symmetry with score.py and "
                         "recorded in the digest, not used as a denominator "
                         "(AUC is a within-prediction-set ranking question)")
    ap.add_argument("--boot", type=int, default=10000,
                    help="bootstrap resamples")
    ap.add_argument("--seed", type=int, default=20260815)
    ap.add_argument("--max-predictions", type=int, default=0,
                    help="refuse (status=OVER_CAP) any join with more than N "
                         "predictions; 0 disables. This bounds the run time; "
                         "the alternative is a job killed mid-bootstrap.")
    ap.add_argument("--out", required=True)
    args = ap.parse_args(argv)

    dig = [f"# auc.py B={args.boot} seed={args.seed} "
           f"max_predictions={args.max_predictions or 'none'}",
           f"# labels={args.labels}",
           "# ROC-AUC is comparable across tools (rank-based, within-tool).",
           "# PR-AUC is NOT: its floor is the per-tool positive prevalence.",
           "# Raw scores and score thresholds are NOT comparable across tools."]

    out_rows = []
    for path in args.joins:
        rows = list(load_join(path))
        if not rows:
            sys.stderr.write(f"[auc] EMPTY join, skipped: {path}\n")
            continue
        tool = rows[0].get("tool", "?")

        if args.max_predictions and len(rows) > args.max_predictions:
            for contrast in ("decoy_rej", "tp_vs_fp"):
                rec = dict.fromkeys(COLS, "")
                rec.update(tool=tool, contrast=contrast, status="OVER_CAP",
                           n_pos="", n_neg="", n_unscored="", boot_B=args.boot)
                out_rows.append(rec)
            dig.append(f"[{tool}] REFUSED: OVER_CAP — {len(rows)} predictions > "
                       f"cap {args.max_predictions}; metrics left EMPTY. "
                       f"Score the novel-only view, or use a fixed subsample "
                       f"size and seed. B is NOT lowered to fit.")
            continue

        for contrast in ("decoy_rej", "tp_vs_fp"):
            pos, neg, n_unscored, n_in = split_contrast(rows, contrast)
            status = classify(pos, neg, n_unscored, n_in)
            rec = dict.fromkeys(COLS, "")
            rec.update(tool=tool, contrast=contrast, status=status,
                       n_pos=len(pos), n_neg=len(neg), n_unscored=n_unscored,
                       boot_B=args.boot)

            if status in ("OK", "PARTIAL_SCORE"):
                prev = len(pos) / (len(pos) + len(neg))
                roc = auc_u(pos, neg)
                pr = average_precision(pos, neg)
                r1 = random.Random(derive_seed(args.seed, tool, contrast, "roc"))
                r2 = random.Random(derive_seed(args.seed, tool, contrast, "pr"))
                rlo, rhi = boot_ci(pos, neg, auc_u, args.boot, r1,
                                   f"{tool}/{contrast}/roc")
                plo, phi = boot_ci(pos, neg, average_precision, args.boot, r2,
                                   f"{tool}/{contrast}/pr")
                rec.update(prevalence=f"{prev:.4f}",
                           roc_auc=f"{roc:.4f}", roc_ci_lo=f"{rlo:.4f}",
                           roc_ci_hi=f"{rhi:.4f}",
                           pr_auc=f"{pr:.4f}", pr_ci_lo=f"{plo:.4f}",
                           pr_ci_hi=f"{phi:.4f}",
                           pr_auc_lift=f"{pr - prev:+.4f}")
                dig.append(f"[{tool}/{contrast}] n+={len(pos)} n-={len(neg)} "
                           f"prev={prev:.3f}  ROC {roc:.4f} [{rlo:.4f},{rhi:.4f}]"
                           f"  PR {pr:.4f} [{plo:.4f},{phi:.4f}] "
                           f"lift {pr - prev:+.4f}" +
                           (f"  ** PARTIAL: {n_unscored} unscored predictions **"
                            if status == "PARTIAL_SCORE" else ""))
            else:
                dig.append(f"[{tool}/{contrast}] REFUSED: {status} "
                           f"(n+={len(pos)} n-={len(neg)} unscored={n_unscored}) "
                           f"— metrics left EMPTY, not zero and not 0.5")
            out_rows.append(rec)

    with open(args.out, "w") as f:
        f.write("\t".join(COLS) + "\n")
        for r in out_rows:
            f.write("\t".join(str(r[c]) for c in COLS) + "\n")

    sys.stderr.write("\n".join(dig) + "\n")
    sys.stderr.write(f"[auc] wrote {args.out}\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
