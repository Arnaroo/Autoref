#!/usr/bin/env bash
set -euo pipefail
GTF="" OUT="" GFFREAD=gffread
while [[ $# -gt 0 ]]; do
    case "$1" in
        --gtf)     GTF="$2";     shift 2;;
        --out)     OUT="$2";     shift 2;;
        --gffread) GFFREAD="$2"; shift 2;;
        *) echo "unknown argument: $1" >&2; exit 2;;
    esac
done
[[ -s "$GTF" && -n "$OUT" ]] || { echo "--gtf and --out required" >&2; exit 2; }
mkdir -p "$(dirname "$OUT")"
"$GFFREAD" --bed -o "$OUT.raw" "$GTF"
cut -f1-12 "$OUT.raw" > "$OUT"
rm -f "$OUT.raw"
