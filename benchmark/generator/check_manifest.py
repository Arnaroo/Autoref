#!/usr/bin/env python3
import argparse
import hashlib
import os
import sys


PASS, FAIL, INCONCLUSIVE = 0, 1, 2
CHUNK = 1 << 20


def unit_for(name):
    low = name.lower()
    if low.endswith((".fasta", ".fa")):
        return "records"
    if low.endswith((".fastq", ".fq")):
        return "reads"
    if low.endswith(".tsv"):
        return "rows"
    if low.endswith(".gff3"):
        return "features"
    return "lines"


def scan(path, unit):
    h = hashlib.sha256()
    n_lines = 0
    n_gt = 0
    n_feat = 0
    at_line_start = True
    trailing_newline = True

    with open(path, "rb") as fh:
        while True:
            buf = fh.read(CHUNK)
            if not buf:
                break
            h.update(buf)
            start = 0
            while True:
                nl = buf.find(b"\n", start)
                seg_start = start
                if nl == -1:
                    seg = buf[seg_start:]
                    if seg:
                        if at_line_start:
                            if seg.startswith(b">"):
                                n_gt += 1
                            if not seg.startswith(b"#") and seg.strip():
                                n_feat += 1
                        at_line_start = False
                    break
                seg = buf[seg_start:nl]
                if at_line_start:
                    if seg.startswith(b">"):
                        n_gt += 1
                    if not seg.startswith(b"#") and seg.strip():
                        n_feat += 1
                n_lines += 1
                at_line_start = True
                start = nl + 1
            trailing_newline = buf.endswith(b"\n")

    if not trailing_newline:
        n_lines += 1

    if unit == "records":
        count = n_gt
    elif unit == "reads":
        if n_lines % 4 != 0:
            raise ValueError(
                "FASTQ line count %d is not a multiple of 4 (truncated file)" % n_lines)
        count = n_lines // 4
    elif unit == "rows":
        count = max(n_lines - 1, 0)
    elif unit == "features":
        count = n_feat
    else:
        count = n_lines
    return h.hexdigest(), count


def parse_manifest(path):
    header, entries = [], []
    with open(path) as fh:
        for raw in fh:
            line = raw.rstrip("\n")
            if not line.strip():
                continue
            if line.startswith("#"):
                header.append(line)
                continue
            parts = line.split(None, 1)
            if len(parts) != 2:
                raise ValueError("unparseable manifest line: %r" % line)
            sha, name = parts[0], parts[1].strip()
            if name.startswith("*"):
                name = name[1:]
            if len(sha) != 64 or any(c not in "0123456789abcdefABCDEF" for c in sha):
                raise ValueError("not a sha256 digest: %r" % sha)
            entries.append((sha.lower(), name))
    return header, entries


def main():
    ap = argparse.ArgumentParser(
        description="Verify a collection manifest and derive record counts from the same bytes.")
    ap.add_argument("--dir", required=True, help="collection directory")
    ap.add_argument("--manifest", default="MANIFEST.sha256",
                    help="manifest filename relative to --dir (default MANIFEST.sha256)")
    ap.add_argument("--expect", action="append", default=[], metavar="NAME=COUNT",
                    help="assert a derived count; repeatable")
    args = ap.parse_args()

    cdir = args.dir
    man = os.path.join(cdir, args.manifest)

    if not os.path.isdir(cdir):
        sys.stderr.write("check_manifest: INCONCLUSIVE: no such directory: %s\n" % cdir)
        return INCONCLUSIVE
    if not os.path.isfile(man):
        sys.stderr.write(
            "check_manifest: INCONCLUSIVE: no manifest at %s\n"
            "  This collection has no manifest. Write one before citing counts from it.\n" % man)
        return INCONCLUSIVE

    try:
        header, entries = parse_manifest(man)
    except (OSError, ValueError) as e:
        sys.stderr.write("check_manifest: INCONCLUSIVE: bad manifest: %s\n" % e)
        return INCONCLUSIVE
    if not entries:
        sys.stderr.write("check_manifest: INCONCLUSIVE: manifest lists no artefacts\n")
        return INCONCLUSIVE

    expect = {}
    for spec in args.expect:
        if "=" not in spec:
            sys.stderr.write("check_manifest: INCONCLUSIVE: bad --expect %r\n" % spec)
            return INCONCLUSIVE
        k, v = spec.split("=", 1)
        try:
            expect[k.strip()] = int(v)
        except ValueError:
            sys.stderr.write("check_manifest: INCONCLUSIVE: bad --expect count %r\n" % spec)
            return INCONCLUSIVE

    for line in header:
        print(line)
    print("# derived by check_manifest.py from %s" % os.path.abspath(man))
    print("# sha256 and count come from ONE pass over the same bytes")
    print("%-64s  %10s  %-8s  %s" % ("sha256", "count", "unit", "name"))

    failures = []
    seen_names = set()
    for sha_exp, name in entries:
        if name in seen_names:
            failures.append("%s: listed twice in the manifest" % name)
            continue
        seen_names.add(name)

        path = os.path.join(cdir, name)
        unit = unit_for(name)
        if not os.path.isfile(path):
            failures.append("%s: listed in manifest but absent from %s" % (name, cdir))
            print("%-64s  %10s  %-8s  %s" % ("MISSING", "-", unit, name))
            continue
        try:
            sha_got, count = scan(path, unit)
        except (OSError, ValueError) as e:
            failures.append("%s: %s" % (name, e))
            print("%-64s  %10s  %-8s  %s" % ("UNREADABLE", "-", unit, name))
            continue

        print("%-64s  %10d  %-8s  %s" % (sha_got, count, unit, name))
        if sha_got != sha_exp:
            failures.append("%s: sha256 mismatch\n    manifest: %s\n    on disk:  %s"
                            % (name, sha_exp, sha_got))
        if name in expect and expect[name] != count:
            failures.append("%s: count mismatch: expected %d, derived %d"
                            % (name, expect[name], count))
        expect.pop(name, None)

    for leftover in sorted(expect):
        failures.append("%s: --expect names an artefact the manifest does not list" % leftover)

    print()
    if failures:
        sys.stderr.write("check_manifest: FAIL (%d)\n" % len(failures))
        for f in failures:
            sys.stderr.write("  - %s\n" % f)
        return FAIL

    print("check_manifest: PASS  (%d artefacts, hashes verified, counts derived)"
          % len(entries))
    return PASS


if __name__ == "__main__":
    sys.exit(main())
