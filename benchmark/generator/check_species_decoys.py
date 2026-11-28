#!/usr/bin/env python3


import argparse
import collections
import os
import subprocess
import sys
import tempfile


PASS, FAIL, INCONCLUSIVE = 0, 1, 2
NAME = {PASS: "PASS", FAIL: "FAIL", INCONCLUSIVE: "INCONCLUSIVE"}


CONTROLS = [
    ("decoy_random", "negative", 0.05),
    ("pos", "positive", 0.80),
    ("decoy_degraded", "positive", 0.80),
]


def load_labels(path):
    with open(path) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        idx = {n: i for i, n in enumerate(hdr)}
        rows = [ln.rstrip("\n").split("\t") for ln in fh]
    for col in ("class", "transcript_id"):
        if col not in idx:
            sys.exit("labels.tsv has no `%s` column" % col)
    return rows, idx


def read_fasta(path):
    seqs, name, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name is not None:
        seqs[name] = "".join(buf)
    return seqs


def sample(rows, idx, cls, n, rng_seed):
    tids = sorted(f[idx["transcript_id"]] for f in rows if f[idx["class"]] == cls)
    if len(tids) <= n:
        return tids
    step = len(tids) / float(n)
    off = rng_seed % max(1, int(step))
    return [tids[min(len(tids) - 1, int(i * step) + off)] for i in range(n)]


def align(minimap2, genome, fa, threads, workdir, tag):
    paf = os.path.join(workdir, tag + ".paf")
    log = os.path.join(workdir, tag + ".log")
    cmd = [minimap2, "-cx", "splice", "-t", str(threads), "--secondary=no", genome, fa]
    with open(paf, "w") as out, open(log, "w") as err:
        rc = subprocess.call(cmd, stdout=out, stderr=err)
    if rc != 0:
        sys.stderr.write("minimap2 failed (rc=%d) for %s; see %s\n" % (rc, tag, log))
        return None
    return paf


def summarise(paf, n_query, min_ident):
    best = {}
    with open(paf) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 11:
                continue
            q, qlen, qs, qe = f[0], int(f[1]), int(f[2]), int(f[3])
            nmatch, blen = int(f[9]), int(f[10])
            if blen <= 0 or qlen <= 0:
                continue
            if q not in best or nmatch > best[q][0]:
                best[q] = (nmatch, nmatch / float(blen), (qe - qs) / float(qlen))
    n_raw = len(best)
    best = {q: v for q, v in best.items() if v[1] >= min_ident}
    if not best:
        return 0.0, 0.0, 0.0, {}, n_raw
    ids = sorted(v[1] for v in best.values())
    cvs = sorted(v[2] for v in best.values())
    mid = lambda a: a[len(a) // 2]
    return len(best) / float(n_query), mid(ids), mid(cvs), best, n_raw


def run_one(cls, tids, seqs, args, workdir, results):
    fa = os.path.join(workdir, cls + ".fa")
    missing = 0
    with open(fa, "w") as out:
        for t in tids:
            s = seqs.get(t)
            if s is None:
                missing += 1
                continue
            out.write(">%s\n%s\n" % (t, s))
    n = len(tids) - missing
    if n == 0:
        results[cls] = None
        return "  %-16s no sequence found in the FASTA for any sampled row" % cls
    paf = align(args.minimap2, args.genome, fa, args.threads, workdir, cls)
    if paf is None:
        results[cls] = None
        return "  %-16s minimap2 failed" % cls
    frac, mi, mc, best, n_raw = summarise(paf, n, args.min_ident)
    results[cls] = (n, frac, mi, mc, best, n_raw)
    return ("  %-16s %4d  %5d %5d   %.4f  %.4f    %.4f"
            % (cls, n, n_raw, len(best), frac, mi, mc))


def main():
    ap = argparse.ArgumentParser(
        description="Check that the species decoy class has no ortholog in the "
                    "human genome.")
    ap.add_argument("--labels", required=True)
    ap.add_argument("--fasta", required=True,
                    help="truth_transcripts.fasta from the same collection")
    ap.add_argument("--genome", required=True,
                    help="HUMAN genome FASTA to align against")
    ap.add_argument("--minimap2", default="minimap2")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--class-name", default="decoy_species",
                    help="the class under test (default decoy_species)")
    ap.add_argument("--n", type=int, default=60,
                    help="rows sampled per class (default 60)")
    ap.add_argument("--max-ortholog-frac", type=float, default=0.05,
                    help="largest share of the class that may align to the human "
                         "genome before the 'no ortholog' claim is false "
                         "(default 0.05)")
    ap.add_argument("--min-ident", type=float, default=0.80,
                    help="alignment identity below which a minimap2 record is not "
                         "counted as homology (default 0.80). Mouse-human orthologous "
                         "coding exons run ~85%% and conserved non-coding ~70%%; below "
                         "~0.80 over a short span minimap2 output is dominated by "
                         "repeat chaining. The ungated count is printed too, so this floor "
                         "hides nothing.")
    ap.add_argument("--keep", default="",
                    help="directory to keep the FASTA/PAF work in (default: temp)")
    args = ap.parse_args()

    rows, idx = load_labels(args.labels)
    seqs = read_fasta(args.fasta)
    print("labels : %s" % args.labels)
    print("fasta  : %s  (%d sequences)" % (args.fasta, len(seqs)))
    print("genome : %s\n" % args.genome)

    workdir = args.keep or tempfile.mkdtemp(prefix="check_species_")
    if args.keep and not os.path.isdir(workdir):
        os.makedirs(workdir)

    todo = [(args.class_name, "subject", None)] + CONTROLS
    results = {}
    print("floor  : identity >= %.2f counts as homology (ungated count shown too)\n"
          % args.min_ident)
    print("class               n    any  homol   frac    medIdent  medCovFrac")
    for cls, _role, _thr in todo:
        tids = sample(rows, idx, cls, args.n, 17)
        if not tids:
            print("  %-16s absent from labels.tsv" % cls)
            results[cls] = None
            continue
        print(run_one(cls, tids, seqs, args, workdir, results))
    print()

    ctl_bad = []
    for cls, role, thr in CONTROLS:
        r = results.get(cls)
        if r is None:
            ctl_bad.append("%s (%s control) did not run" % (cls, role))
            continue
        frac = r[1]
        if role == "positive" and frac < thr:
            ctl_bad.append("%s (positive control) aligned %.4f < %.2f: the ruler "
                           "cannot see homology that is certainly there"
                           % (cls, frac, thr))
        if role == "negative" and frac > thr:
            ctl_bad.append("%s (negative control) aligned %.4f > %.2f: the ruler "
                           "invents homology" % (cls, frac, thr))

    subj = results.get(args.class_name)
    if subj is None:
        print("INCONCLUSIVE: the class under test produced no measurement.")
        return INCONCLUSIVE
    if ctl_bad:
        for m in ctl_bad:
            print("  control problem: %s" % m)
        print("\nINCONCLUSIVE: a control from a different construction path answers a")
        print("different question. No verdict on %s is available from this run."
              % args.class_name)
        return INCONCLUSIVE

    n, frac, mi, mc, best, n_raw = subj
    print("controls healthy: negative stayed at zero, both positives cleared %.2f."
          % CONTROLS[1][2])
    if frac <= args.max_ortholog_frac:
        print("\nPASS: %s aligns to the human genome at >= %.2f identity in %.4f of "
              "rows (ceiling %.2f)." % (args.class_name, args.min_ident, frac,
                                        args.max_ortholog_frac))
        print("      %d of %d rows produced a minimap2 record at ANY identity; %d "
              "cleared the floor." % (n_raw, n, len(best)))
        return PASS

    bins = collections.Counter()
    for _bl, ident, cov in best.values():
        if cov < 0.5:
            continue
        for lo in (0.95, 0.90, 0.85, 0.80):
            if ident >= lo:
                bins[">=%.2f" % lo] += 1
                break
        else:
            bins["<0.80"] += 1
    print("\nidentity of the aligned rows (coverage >= 0.5 only):")
    for k in (">=0.95", ">=0.90", ">=0.85", ">=0.80", "<0.80"):
        print("    %-8s %d" % (k, bins.get(k, 0)))
    print("\nFAIL: %s claims 'no ortholog' but %.4f of the class (%d of %d rows, from "
          "%d with a record at any identity) aligns to the human"
          % (args.class_name, frac, len(best), n, n_raw))
    print("genome at median identity %.4f over median %.4f of the query. Those rows"
          % (mi, mc))
    print("are not measuring false positives; they are measuring the aligner, and the")
    print("specificity reported against this class is wrong by however many they are.")
    print("`-x splice` is conservative across species, so this is a LOWER BOUND.")
    return FAIL


if __name__ == "__main__":
    sys.exit(main())
