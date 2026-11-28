#!/usr/bin/env bash
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/../assembler_args.sh"
need_genome
echo "cmd: Rscript bambu_run_tuned.R $GENOME $GTF $GENOME_BAM $OUT NDR=1.0 min.txScore.singleExon=0 remove.subsetTx=FALSE" > "$OUT/cmdline.log"
Rscript "$HERE/bambu_run_tuned.R" "$GENOME" "$GTF" "$GENOME_BAM" "$OUT" NDR=1.0 min.txScore.singleExon=0 remove.subsetTx=FALSE
shopt -s nullglob
GTFS=( "$OUT"/bambu_*extended_annotations.gtf )
shopt -u nullglob
[[ "${#GTFS[@]}" -eq 1 && -s "${GTFS[0]}" ]] || { echo "expected one bambu_*extended_annotations.gtf in $OUT" >&2; exit 4; }
[[ -s "$OUT/bambu_NDR.tsv" ]] || { echo "bambu_run_tuned.R wrote no bambu_NDR.tsv" >&2; exit 4; }
python3 "$HERE/../../add_readcount_attr.py" --gtf "${GTFS[0]}" --readmap "$OUT/bambu_NDR.tsv" \
    --map-mode value --attr NDR --out "${GTFS[0]%.gtf}.scored.gtf"
