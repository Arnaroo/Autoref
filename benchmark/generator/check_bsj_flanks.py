#!/usr/bin/env python3
import argparse
import subprocess
import sys
from collections import Counter


COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


DETECTOR_PAIRS = ("GT-AG", "GC-AG", "AT-AC")


def revcomp(s):
    return s.translate(COMP)[::-1]


def faidx_batch(ref, regions, chunk=400):
    out = {}
    for k in range(0, len(regions), chunk):
        batch = regions[k:k + chunk]
        if not batch:
            continue
        proc = subprocess.run(["samtools", "faidx", ref] + batch,
                              capture_output=True, text=True)
        if proc.returncode != 0:
            sys.stderr.write(proc.stderr[:2000])
            raise SystemExit("samtools faidx failed")
        name, buf = None, []
        for line in proc.stdout.splitlines():
            if line.startswith(">"):
                if name is not None:
                    out[name] = "".join(buf).upper()
                name, buf = line[1:].strip(), []
            else:
                buf.append(line.strip())
        if name is not None:
            out[name] = "".join(buf).upper()
    return out


def parse_coords(s):
    spans = []
    for part in s.split(","):
        part = part.strip()
        if not part:
            continue
        a, b = part.split("-")
        spans.append((int(a), int(b)))
    return spans


def reg(chrom, a, b):
    return "%s:%d-%d" % (chrom, a, b)


def rate(counter, canon):
    n = sum(counter.values())
    return n, (canon / n if n else 0.0)


def report(title, pairs, canon, top=8):
    n, r = rate(pairs, canon)
    print("=== %s ===" % title)
    print("measured        : %d" % n)
    if n:
        print("canonical GT-AG : %d / %d  (%.4f)" % (canon, n, r))
        det = sum(c for p, c in pairs.items() if p in DETECTOR_PAIRS)
        note = ("" if det == canon else
                "   <-- DIFFERS: quote this line, not the one above")
        print("detector pairs   : %d / %d  (%.4f)%s"
              % (det, n, det / n, note))
    print("pairs           :")
    for p, c in pairs.most_common(top):
        print("   %-10s %d" % (p, c))
    print()
    return n, r


def check_class(rows, idx, class_name, args):
    def col(f, n):
        return f[idx[n]]

    targets = [f for f in rows if col(f, "class") == class_name]
    if not targets:
        print("no rows of class %s in %s -- nothing to check"
              % (class_name, args.labels))
        return 0

    want = []
    for f in targets:
        spans = parse_coords(col(f, "coords"))
        if len(spans) < 2:
            continue
        lo = min(a for a, _ in spans)
        hi = max(b for _, b in spans)
        if lo - 2 < 1:
            continue
        want.append((col(f, "transcript_id"), col(f, "chr"), lo, hi,
                     col(f, "strand")))

    regions = []
    for _, chrom, lo, hi, _ in want:
        regions.append(reg(chrom, lo - 2, lo - 1))
        regions.append(reg(chrom, hi + 1, hi + 2))
    seqs = faidx_batch(args.genome, regions)

    pairs, canon = Counter(), 0
    for _tid, chrom, lo, hi, strand in want:
        up = seqs.get(reg(chrom, lo - 2, lo - 1), "")
        dn = seqs.get(reg(chrom, hi + 1, hi + 2), "")
        if len(up) != 2 or len(dn) != 2:
            continue
        donor, acceptor = (revcomp(up), revcomp(dn)) if strand == "-" else (dn, up)
        pair = donor + "-" + acceptor
        pairs[pair] += 1
        canon += (pair == "GT-AG")

    cwant = []
    for f in targets:
        spans = sorted(parse_coords(col(f, "coords")))
        chrom, strand = col(f, "chr"), col(f, "strand")
        for k in range(len(spans) - 1):
            istart, iend = spans[k][1] + 1, spans[k + 1][0] - 1
            if iend - istart + 1 < 4:
                continue
            cwant.append((chrom, istart, iend, strand))

    cregions = []
    for chrom, istart, iend, _ in cwant:
        cregions.append(reg(chrom, istart, istart + 1))
        cregions.append(reg(chrom, iend - 1, iend))
    cseqs = faidx_batch(args.genome, cregions)

    cpairs, ccanon = Counter(), 0
    for chrom, istart, iend, strand in cwant:
        a = cseqs.get(reg(chrom, istart, istart + 1), "")
        b = cseqs.get(reg(chrom, iend - 1, iend), "")
        if len(a) != 2 or len(b) != 2:
            continue
        donor, acceptor = (revcomp(b), revcomp(a)) if strand == "-" else (a, b)
        pair = donor + "-" + acceptor
        cpairs[pair] += 1
        ccanon += (pair == "GT-AG")

    cn, crate = report("CONTROL: internal introns of the same %s chains"
                       % class_name, cpairs, ccanon)
    n, r = report("%s back-splice junctions (rows in class: %d)"
                  % (class_name, len(targets)), pairs, canon, top=12)

    if cn == 0 or crate < args.min_control:
        print("INCONCLUSIVE: control %.4f < %.4f. The ruler is not trustworthy on"
              % (crate, args.min_control))
        print("this genome, so the %.4f above must NOT be quoted. On a random-ACGT"
              % r)
        print("genome this is expected; on a real assembly it is a bug.")
        return 2
    if r < args.min_canonical:
        print("FAIL: control is healthy (%.4f), so %.4f is a real property of the"
              % (crate, r))
        print("collection. Junctions are not landing on native boundaries on both sides.")
        return 1
    print("PASS: control %.4f, %s %.4f (floor %.4f)."
          % (crate, class_name, r, args.min_canonical))
    return 0


def discover_classes(rows, idx):
    found = set()
    for f in rows:
        if f[idx["retained_introns"]].startswith("bsj"):
            found.add(f[idx["class"]])
    return sorted(found)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--labels", required=True)
    ap.add_argument("--genome", required=True)
    ap.add_argument("--class-name", default="",
                    help="single class to check; default is EVERY class in the "
                         "collection whose retained_introns carries a `bsj` tag")
    ap.add_argument("--min-canonical", type=float, default=0.95,
                    help="floor for the class itself (default 0.95)")
    ap.add_argument("--min-control", type=float, default=0.95,
                    help="floor for the internal-intron control (default 0.95)")
    args = ap.parse_args()

    rows = []
    with open(args.labels) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        idx = {n: i for i, n in enumerate(hdr)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < len(hdr):
                continue
            rows.append(f)

    if args.class_name:
        names = [args.class_name]
    else:
        names = discover_classes(rows, idx)
        if not names:
            print("no back-splice-tagged rows in %s -- nothing to check"
                  % args.labels)
            return 0
        print("discovered back-splice classes: %s\n" % ", ".join(names))

    worst, verdicts = 0, []
    for cls in names:
        print("=" * 70)
        print("### CLASS: %s" % cls)
        print("=" * 70)
        rc = check_class(rows, idx, cls, args)
        verdicts.append((cls, rc))
        worst = max(worst, rc, key=(0, 2, 1).index)

    if len(verdicts) > 1:
        print("=" * 70)
        print("SUMMARY")
        for cls, rc in verdicts:
            print("  %-16s %s" % (cls, {0: "PASS", 1: "FAIL",
                                        2: "INCONCLUSIVE"}[rc]))
        print("overall: %s" % {0: "PASS", 1: "FAIL",
                               2: "INCONCLUSIVE"}[worst])
    return worst


if __name__ == "__main__":
    sys.exit(main())
