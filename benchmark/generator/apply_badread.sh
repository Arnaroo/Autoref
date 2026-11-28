#!/usr/bin/env bash
set -euo pipefail
if [[ $# -ne 4 ]]; then
    echo "usage: apply_badread.sh BADREAD SEED FRAGMENTS.fasta OUT.fastq" >&2
    exit 2
fi
BADREAD="$1"
SEED="$2"
FRAG="$3"
OUT="$4"
export TERM=dumb
"$BADREAD" simulate \
    --reference "$FRAG" \
    --quantity 1x \
    --length 200000,100 \
    --identity 90,99,3 \
    --error_model nanopore2023 \
    --qscore_model nanopore2023 \
    --seed "$SEED" \
    --junk_reads 0 --random_reads 0 --chimeras 0 \
    --glitches 0,0,0 \
    --start_adapter 0,0 --end_adapter 0,0 \
    > "$OUT"
