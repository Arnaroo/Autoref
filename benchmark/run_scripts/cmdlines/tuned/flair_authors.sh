#!/usr/bin/env bash
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/../assembler_args.sh"
need_genome
[[ -n "$READS" && -e "$READS" ]] || { echo "--reads FASTQ required" >&2; exit 2; }
bedtools bamtobed -bed12 -i "$GENOME_BAM" > "$OUT/reads.bed12"
CORRECT=( flair correct --query "$OUT/reads.bed12" --genome "$GENOME" --gtf "$GTF"
          --threads "$THREADS" --output "$OUT/flair" )
COLLAPSE=( flair collapse --genome "$GENOME" --gtf "$GTF" --query "$OUT/flair_all_corrected.bed"
           --reads "$READS" --support 3 --check_splice --stringent --annotation_reliant generate --generate_map --threads "$THREADS" --output "$OUT/flair" )
{ echo "correct: ${CORRECT[*]}"; echo "collapse: ${COLLAPSE[*]}"; } > "$OUT/cmdline.log"
"${CORRECT[@]}"
"${COLLAPSE[@]}"
[[ -s "$OUT/flair.isoforms.gtf" ]] || { echo "FLAIR wrote no flair.isoforms.gtf" >&2; exit 4; }
[[ -s "$OUT/flair.isoform.read.map.txt" ]] || { echo "FLAIR wrote no flair.isoform.read.map.txt" >&2; exit 4; }
python3 "$HERE/../../add_readcount_attr.py" --gtf "$OUT/flair.isoforms.gtf" \
    --readmap "$OUT/flair.isoform.read.map.txt" --attr reads --out "$OUT/flair.isoforms.scored.gtf"
