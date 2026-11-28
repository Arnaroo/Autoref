#!/usr/bin/env bash
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/autoref_common.sh"
for f in "$FASTQ" "$ASSEMBLY_REPORT"; do
    [[ -n "$f" && -e "$f" ]] || { echo "autoref_maximal.sh needs --fastq and --assembly-report" >&2; exit 3; }
done
run_autoref "$HERE" "${COMMON[@]}" --precision-gate=off --denovo-concordance \
    --full-discovery --permissive-fastq "$FASTQ" --permissive-threads "$THREADS" --minimap2 "$MINIMAP2" \
    --emit-backsplice --backsplice-chain --backsplice-out "$OUT/backsplice_calls.tsv" \
    --two-locus --two-locus-out "$OUT/two_locus_calls.tsv" --emit-chimeric \
    --chimera-out "$OUT/chimera_calls.tsv" --chimera-assembly-report "$ASSEMBLY_REPORT" \
    --topology-premrna --topology-splice-intermediate "${OUTPUTS[@]}"
