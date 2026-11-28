#!/usr/bin/env python3
import argparse, math, sys
from collections import defaultdict


def is_decoy(cls):
    return cls.startswith("decoy_")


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


def fnum(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


NON_TARGET_CLASSES = {"wt_allele"}


def row_kind(r):
    cls = r["truth_class"]
    if r["matched"] != "1" or cls in NON_TARGET_CLASSES:
        return "none"
    return "decoy" if is_decoy(cls) else "real"


def load_labels(path):
    real_ids = set()
    class_total = defaultdict(int)
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        idx = {h: i for i, h in enumerate(header)}
        for line in fh:
            if not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) != len(header):
                continue
            cls = f[idx["class"]]
            if cls in NON_TARGET_CLASSES:
                continue
            class_total[cls] += 1
            if not is_decoy(cls):
                real_ids.add(f[idx["transcript_id"]])
    return real_ids, class_total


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


def op_point_at_fdr(rows, fdr):
    scored = []
    for r in rows:
        s = fnum(r.get("score", ""))
        scored.append((s, r))
    scored.sort(key=lambda t: (t[0] is None, -(t[0] if t[0] is not None else 0.0)))
    total_real_hits = sum(1 for _, r in scored if row_kind(r) == "real")
    tp = fp = 0
    best = (float("nan"), 0, float("nan"), float("nan"), 0)
    i = 0
    n = len(scored)
    while i < n:
        j = i
        while (j + 1 < n and scored[j + 1][0] == scored[i][0]):
            j += 1
        for k in range(i, j + 1):
            r = scored[k][1]
            if row_kind(r) == "real":
                tp += 1
            else:
                fp += 1
        ncut = j + 1
        prec = tp / ncut if ncut else float("nan")
        emp_fdr = 1.0 - prec
        if emp_fdr <= fdr:
            rec = tp / total_real_hits if total_real_hits else float("nan")
            best = (scored[i][0], ncut, prec, rec, tp)
        i = j + 1
    return best


def score_tool(tool, rows, real_ids, fdr):
    n_pred = len(rows)
    n_match = sum(1 for r in rows if row_kind(r) != "none")
    tp_real = fp_decoy = fp_none = 0
    real_hit = set()
    per_class_hit = defaultdict(set)
    pos_scores, neg_scores = [], []
    for r in rows:
        cls = r["truth_class"]
        s = fnum(r.get("score", ""))
        kind = row_kind(r)
        if kind == "real":
            tp_real += 1
            real_hit.add(r["best_truth"])
            per_class_hit[cls].add(r["best_truth"])
            if s is not None:
                pos_scores.append(s)
        elif kind == "decoy":
            fp_decoy += 1
            if s is not None:
                neg_scores.append(s)
        else:
            fp_none += 1
            if s is not None:
                neg_scores.append(s)
    precision = tp_real / n_pred if n_pred else float("nan")
    recall = len(real_hit) / len(real_ids) if real_ids else float("nan")
    f1 = (2 * precision * recall / (precision + recall)
          if precision + recall > 0 else float("nan"))
    dauc = auc_u(pos_scores, neg_scores)
    cut_s, cut_n, prec_f, rec_f, _ = op_point_at_fdr(rows, fdr)
    summary = dict(
        tool=tool, n_pred=n_pred, n_matched=n_match, tp_real=tp_real,
        fp_decoy=fp_decoy, fp_none=fp_none, precision=precision, recall=recall,
        f1=f1, decoy_rej_auc=dauc, n_real_truth=len(real_ids),
        recall_all_real=len(real_hit), fdr_cut_score=cut_s, fdr_cut_n=cut_n,
        prec_at_fdr=prec_f, recall_at_fdr=rec_f)
    return summary, per_class_hit


def fmt(v):
    if isinstance(v, float):
        return "nan" if math.isnan(v) else f"{v:.4f}"
    return str(v)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--joins", nargs="+", required=True,
                    help="one or more overlap_join.py output TSVs (tool name in column 1)")
    ap.add_argument("--labels", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--by-class", default="", help="optional per-class recall TSV")
    ap.add_argument("--fdr", type=float, default=0.05)
    args = ap.parse_args(argv)

    real_ids, class_total = load_labels(args.labels)

    cols = ["tool", "n_pred", "n_matched", "tp_real", "fp_decoy", "fp_none",
            "precision", "recall", "f1", "decoy_rej_auc", "n_real_truth",
            "recall_all_real", "fdr_cut_score", "fdr_cut_n", "prec_at_fdr",
            "recall_at_fdr"]
    summaries, class_hits = [], {}
    for jp in args.joins:
        rows = list(load_join(jp))
        by_tool = defaultdict(list)
        for r in rows:
            by_tool[r["tool"]].append(r)
        for tool, trows in by_tool.items():
            s, ph = score_tool(tool, trows, real_ids, args.fdr)
            summaries.append(s)
            class_hits[tool] = ph

    with open(args.out, "w") as out:
        out.write("\t".join(cols) + "\n")
        for s in summaries:
            out.write("\t".join(fmt(s[c]) for c in cols) + "\n")

    if args.by_class:
        real_classes = sorted(c for c in class_total if not is_decoy(c))
        with open(args.by_class, "w") as out:
            out.write("tool\t" + "\t".join(
                f"{c}({class_total[c]})" for c in real_classes) + "\n")
            for tool in sorted(class_hits):
                ph = class_hits[tool]
                out.write(tool + "\t" + "\t".join(
                    str(len(ph.get(c, ()))) for c in real_classes) + "\n")

    for s in summaries:
        sys.stderr.write(
            f"[score] {s['tool']}: pred={s['n_pred']} tp_real={s['tp_real']} "
            f"P={fmt(s['precision'])} R={fmt(s['recall'])} F1={fmt(s['f1'])} "
            f"decoy_rej_auc={fmt(s['decoy_rej_auc'])} "
            f"R@FDR{args.fdr:g}={fmt(s['recall_at_fdr'])}\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
