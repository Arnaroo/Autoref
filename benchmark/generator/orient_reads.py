#!/usr/bin/env python3
import argparse, sys


COMPLEMENT = str.maketrans("ACGTNacgtnUu", "TGCANtgcanAa")
VALID_BASES = set("ACGTNacgtnUu")


def revcomp(seq):
    return seq.translate(COMPLEMENT)[::-1]


class OrientError(Exception):
    pass


def orient_record(head, seq, qual, lineno):
    if len(seq) != len(qual):
        raise OrientError(
            "line %d: sequence length %d != quality length %d"
            % (lineno, len(seq), len(qual)))

    if " srcstrand=" in head:
        return head, seq, qual, "passthrough"

    fields = head.split(" ")
    if len(fields) < 2:
        raise OrientError(
            "line %d: header has no whitespace field 2: %r" % (lineno, head))

    parts = fields[1].rsplit(",", 2)
    if len(parts) != 3:
        raise OrientError(
            "line %d: field 2 did not split into 3 comma parts: %r"
            % (lineno, fields[1]))
    contig, token, span = parts

    if token == "+strand":
        src = "+"
        out_seq, out_qual, verdict = seq, qual, "kept"
    elif token == "-strand":
        src = "-"
        bad = set(seq) - VALID_BASES
        if bad:
            raise OrientError(
                "line %d: sequence carries non-nucleotide characters %r"
                % (lineno, sorted(bad)))
        out_seq, out_qual, verdict = revcomp(seq), qual[::-1], "flipped"
    else:
        raise OrientError(
            "line %d: strand token is neither '+strand' nor '-strand': %r"
            % (lineno, token))

    fields[1] = "%s,+strand,%s" % (contig, span)
    return " ".join(fields) + " srcstrand=" + src, out_seq, out_qual, verdict


def run(fin, fout, log):
    n_in = n_flipped = n_kept = n_pass = 0
    names_in = set()
    lineno = 0
    while True:
        head = fin.readline()
        if not head:
            break
        lineno += 1
        seq = fin.readline()
        plus = fin.readline()
        qual = fin.readline()
        if not qual:
            raise OrientError("line %d: truncated FASTQ record" % lineno)
        lineno += 3
        head = head.rstrip("\n")
        seq = seq.rstrip("\n")
        qual = qual.rstrip("\n")
        if not head.startswith("@"):
            raise OrientError("line %d: record does not start with '@'" % lineno)
        if not plus.startswith("+"):
            raise OrientError("line %d: third line does not start with '+'" % lineno)

        n_in += 1
        names_in.add(head[1:].split(" ")[0])
        head, seq, qual, verdict = orient_record(head, seq, qual, lineno)
        if verdict == "flipped":
            n_flipped += 1
        elif verdict == "kept":
            n_kept += 1
        else:
            n_pass += 1
        fout.write(head + "\n" + seq + "\n+\n" + qual + "\n")

    n_out = n_flipped + n_kept + n_pass
    if n_out != n_in:
        raise OrientError("record count changed: in=%d out=%d" % (n_in, n_out))
    if len(names_in) != n_in:
        raise OrientError(
            "read names are not unique: %d records, %d distinct names"
            % (n_in, len(names_in)))

    pct = (100.0 * n_flipped / n_in) if n_in else 0.0
    log.write("orient_reads: records=%d flipped=%d (%.2f%%) kept=%d passthrough=%d\n"
              % (n_in, n_flipped, pct, n_kept, n_pass))
    return n_in


def main():
    ap = argparse.ArgumentParser(
        description="Restore transcript orientation to badread output (stage 3b).")
    ap.add_argument("--in", dest="inp", required=True, help="reads_raw.fastq")
    ap.add_argument("--out", dest="out", required=True, help="reads.fastq")
    args = ap.parse_args()

    tmp = args.out + ".partial"
    try:
        with open(args.inp) as fin, open(tmp, "w") as fout:
            run(fin, fout, sys.stderr)
    except OrientError as e:
        sys.stderr.write("orient_reads: FATAL: %s\n" % e)
        try:
            import os
            os.remove(tmp)
        except OSError:
            pass
        return 1
    import os
    os.replace(tmp, args.out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
