#!/usr/bin/env bash
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/../assembler_args.sh"
CMD=( stringtie -L -j 2 -G "$GTF" -o "$OUT/stringtie2.gtf" -p "$THREADS" "$GENOME_BAM" )
echo "cmd: ${CMD[*]}" > "$OUT/cmdline.log"
"${CMD[@]}"
