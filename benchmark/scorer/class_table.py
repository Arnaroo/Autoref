#!/usr/bin/env python3
import argparse
import collections
import csv
import importlib.util
import os
import sys


def load_module(path):
    sys.dont_write_bytecode = True
    spec = importlib.util.spec_from_file_location("score_sweep", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def read_join(path):
    rows = []
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            rows.append(r)
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--labels", required=True)
    ap.add_argument("--work", required=True)
    ap.add_argument("--sweep", required=True)
    ap.add_argument("--pred", action="append", default=[])
    ap.add_argument("--view", action="append", default=[])
    ap.add_argument("--known-gtf", required=True)
    ap.add_argument("--score-sweep", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    ss = load_module(a.score_sweep)
    pred = dict(x.split("=", 1) for x in a.pred)
    view = dict(x.split("=", 1) for x in a.view)
    arms = list(pred)

    cls_of, n_cls = {}, collections.Counter()
    for r in csv.DictReader(open(a.labels), delimiter="\t"):
        cls_of[r["transcript_id"]] = r["class"]
        n_cls[r["class"]] += 1
    classes = sorted(c for c in n_cls if c != "wt_allele")
    variant_classes = set(ss.MINTIE_POSITIVE) | set(ss.MINTIE_NEGATIVE)

    kc = ss.KnownChains(a.known_gtf)
    table = {}
    arm_summary = {}
    for arm in arms:
        v = view.get(arm, "raw")
        base = os.path.join(a.work, "joins", arm + (".novel" if v == "novel" else ""))
        reg, fix = read_join(base + ".tsv"), read_join(base + ".twinfix.tsv")
        models = ss.load_pred_gtf(pred[arm])
        known_pred = {}
        for pid, (c, st, ex) in models.items():
            known_pred[pid] = kc.known(c, st, ex) is not None
        hit_reg = collections.defaultdict(set)
        hit_fix = collections.defaultdict(set)
        novel_support = collections.defaultdict(set)
        n_wt = 0
        for r in reg:
            if r["matched"] != "1":
                continue
            cls = r["truth_class"]
            if cls == "wt_allele":
                n_wt += 1
                continue
            hit_reg[cls].add(r["best_truth"])
            if not known_pred.get(r["pred_id"], False):
                novel_support[cls].add(r["best_truth"])
        for r in fix:
            if r["matched"] == "1":
                hit_fix[r["truth_class"]].add(r["best_truth"])
        calls = {}
        vc = os.path.join(a.sweep, arm, "variant_calls.tsv")
        if os.path.exists(vc):
            for r in csv.DictReader((l for l in open(vc) if not l.startswith("#")), delimiter="\t"):
                calls[r["transcript_id"]] = r
        kf = {}
        kfp = os.path.join(a.sweep, arm, "gtf_known_filter.tsv")
        if os.path.exists(kfp):
            rows = [l for l in open(kfp) if not l.startswith("#")]
            kf = dict(zip(rows[0].rstrip("\n").split("\t"), rows[1].rstrip("\n").split("\t")))
        arm_summary[arm] = dict(view=v, n_reg=len(reg), wt_matched=n_wt,
                                n_known_models=sum(known_pred.values()), n_models=len(models),
                                kept=kf.get("kept_as_calls", "na"))
        for cls in classes:
            d = dict(n=n_cls[cls], overlap_hit=len(hit_reg[cls]), overlap_hit_twinfix=len(hit_fix[cls]),
                     overlap_hit_known_only=len(hit_reg[cls] - novel_support[cls]))
            if cls in variant_classes:
                rows = [c for t, c in calls.items() if cls_of.get(t) == cls]
                d["gene_hit"] = sum(1 for c in rows if c["gene_hit"] == "1")
                d["strict_hit"] = sum(1 for c in rows if c["strict_hit"] == "1")
                d["strict_applicable"] = sum(1 for c in rows if c["strict_hit"] != "na")
            table[(arm, cls)] = d

    with open(a.out, "w") as f:
        f.write("arm\tview\tclass\tn\toverlap_hit\toverlap_hit_twinfix\toverlap_hit_known_only\tgene_hit\tstrict_hit\tstrict_applicable\n")
        for arm in arms:
            for cls in classes:
                d = table[(arm, cls)]
                f.write("\t".join(str(x) for x in (
                    arm, arm_summary[arm]["view"], cls, d["n"], d["overlap_hit"], d["overlap_hit_twinfix"], d["overlap_hit_known_only"],
                    d.get("gene_hit", ""), d.get("strict_hit", ""), d.get("strict_applicable", ""))) + "\n")
    with open(a.out[:-4] + ".md" if a.out.endswith(".tsv") else a.out + ".md", "w") as f:
        f.write("Per class: overlap_hit / overlap_hit_twinfix / gene_hit / strict_hit (overlap_hit_known_only in brackets: hits that only known calls support)\n\n")
        f.write("| class | n | " + " | ".join(arms) + " |\n|---|---|" + "---|" * len(arms) + "\n")
        for cls in classes:
            cells = []
            for arm in arms:
                d = table[(arm, cls)]
                if cls in variant_classes:
                    den = d.get("strict_applicable", 0)
                    r3 = "%d/%d" % (d["strict_hit"], den) if den else "na"
                    cells.append("%d [%d] / %d / %d / %s" % (d["overlap_hit"], d["overlap_hit_known_only"], d["overlap_hit_twinfix"], d["gene_hit"], r3))
                else:
                    cells.append("%d [%d] / %d" % (d["overlap_hit"], d["overlap_hit_known_only"], d["overlap_hit_twinfix"]))
            f.write("| %s | %d | %s |\n" % (cls, n_cls[cls], " | ".join(cells)))
        f.write("\n| arm | view | models | known models | kept as calls | rows matched to wt_allele |\n")
        f.write("|---|---|---|---|---|---|\n")
        for arm in arms:
            s = arm_summary[arm]
            f.write("| %s | %s | %d | %d | %s | %d |\n" % (arm, s["view"], s["n_models"],
                    s["n_known_models"], s["kept"], s["wt_matched"]))
    sys.stderr.write("[class_table] %d arms x %d classes -> %s\n" % (len(arms), len(classes), a.out))


if __name__ == "__main__":
    main()
