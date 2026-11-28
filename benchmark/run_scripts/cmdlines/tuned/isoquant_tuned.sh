#!/usr/bin/env bash
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/../assembler_args.sh"
need_genome
CMD=( isoquant.py --data_type nanopore --reference "$GENOME" --genedb "$GTF" --bam "$GENOME_BAM"
      --threads "$THREADS" --output "$OUT" --prefix isoquant
      --model_construction_strategy all --report_canonical all )
echo "cmd: ${CMD[*]}" > "$OUT/cmdline.log"
"${CMD[@]}"
MODELS=$(find "$OUT" -name "*transcript_models.gtf" -print | head -1)
COUNTS=$(find "$OUT" -name "*transcript_model_counts.tsv" -print | head -1)
[[ -s "$MODELS" && -s "$COUNTS" ]] || { echo "IsoQuant wrote no models or counts" >&2; exit 4; }
python3 "$HERE/../../add_readcount_attr.py" --gtf "$MODELS" --readmap "$COUNTS" --map-mode value \
    --attr reads --out "${MODELS%.gtf}.scored.gtf"
