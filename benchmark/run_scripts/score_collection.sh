#!/usr/bin/env bash
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SC="$HERE/../scorer"
LABELS="" GFF="" KNOWN="" BW="" RUN="" LB="" LS=""
while [[ $# -gt 0 ]]; do
    case "$1" in
        --labels)       LABELS="$2"; shift 2;;
        --planted-gff3) GFF="$2";    shift 2;;
        --known-gtf)    KNOWN="$2";  shift 2;;
        --arms-dir)     BW="$2";     shift 2;;
        --lindtie-b)    LB="$2";     shift 2;;
        --lindtie-s)    LS="$2";     shift 2;;
        --out-dir)      RUN="$2";    shift 2;;
        *) echo "unknown argument: $1" >&2; exit 2;;
    esac
done
for f in "$LABELS" "$GFF" "$KNOWN"; do [[ -n "$f" && -s "$f" ]] || { echo "missing input: '$f'" >&2; exit 3; }; done
[[ -n "$BW" && -d "$BW" ]] || { echo "--arms-dir required" >&2; exit 2; }
[[ -n "$RUN" && ! -e "$RUN" ]] || { echo "--out-dir must name a new folder" >&2; exit 2; }
only1() {
    local -a h
    mapfile -t h < <(eval "ls -1 $1 2>/dev/null" | sort)
    [[ "${#h[@]}" -eq 1 ]] || { echo "${#h[@]} files match $1" >&2; exit 5; }
    printf '%s' "${h[0]}"
}
ARMS=(
  "bambu|$BW/bambu/bambu_*extended_annotations.scored.gtf|NDR|invert|novel"
  "isoquant|$BW/isoquant/*/*transcript_models.scored.gtf|reads||novel"
  "stringtie2|$BW/stringtie2/stringtie2.gtf|cov||raw"
  "flair|$BW/flair/flair.isoforms.scored.gtf|reads||raw"
  "autoref|$BW/autoref/autoref_discoveries.gff3|score||raw"
  "autoref_permissive|$BW/autoref_permissive/autoref_discoveries.gff3|score||raw"
  "autoref_maximal|$BW/autoref_maximal/autoref_discoveries.gff3|score||raw"
)
declare -A PRED
for row in "${ARMS[@]}"; do
    IFS='|' read -r arm glob attr inv view <<<"$row"
    PRED[$arm]=$(only1 "$glob")
done
VARIANTS=no
head -1 "$LABELS" | tr '\t' '\n' | grep -qx variant && VARIANTS=yes
CHIM=$BW/autoref/chimeras.tsv
if [[ "$VARIANTS" == yes ]]; then
    [[ -s "$CHIM" ]] || { echo "the operating point's chimeras.tsv is absent or empty: $CHIM" >&2; exit 5; }
fi
mkdir -p "$RUN/joins" "$RUN/sweep" "$RUN/report"
RAW=() NOV=() AUCJ=() PREDS=() VIEWS=()
J=$RUN/joins
for row in "${ARMS[@]}"; do
    IFS='|' read -r arm glob attr inv view <<<"$row"
    pred=${PRED[$arm]}
    flags=(--score-attr "$attr"); [[ "$inv" == invert ]] && flags+=(--score-invert)
    python3 "$SC/overlap_join.py" --labels "$LABELS" --truth-gff3 "$GFF" --min-overlap 0.30 --pred "$pred" \
        --tool "$arm" --out "$J/$arm.tsv" "${flags[@]}"
    python3 "$SC/novel_view.py" --join "$J/$arm.tsv" --out "$J/$arm.novel.tsv"
    python3 "$SC/twin_echo_view.py" --join "$J/$arm.tsv" --out "$J/$arm.twinfix.tsv"
    python3 "$SC/twin_echo_view.py" --join "$J/$arm.novel.tsv" --out "$J/$arm.novel.twinfix.tsv"
    RAW+=("$J/$arm.tsv"); NOV+=("$J/$arm.novel.tsv")
    if [[ "$view" == novel ]]; then AUCJ+=("$J/$arm.novel.tsv"); else AUCJ+=("$J/$arm.tsv"); fi
    PREDS+=(--pred "$arm=$pred"); VIEWS+=(--view "$arm=$view")
done
python3 "$SC/score.py" --labels "$LABELS" --fdr 0.05 --joins "${RAW[@]}" \
    --out "$RUN/comparison.tsv" --by-class "$RUN/comparison_byclass.tsv"
python3 "$SC/score.py" --labels "$LABELS" --fdr 0.05 --joins "${NOV[@]}" \
    --out "$RUN/comparison_novel.tsv" --by-class "$RUN/comparison_byclass_novel.tsv"
python3 "$SC/auc.py" --labels "$LABELS" --joins "${AUCJ[@]}" \
    --boot 10000 --seed 20260815 --max-predictions 50000 --out "$RUN/auc.tsv"
for row in "${ARMS[@]}"; do
    [[ "$VARIANTS" == yes ]] || break
    IFS='|' read -r arm glob attr inv view <<<"$row"
    python3 "$SC/score_sweep.py" --mode gtf --pred "${PRED[$arm]}" --labels "$LABELS" \
        --known-gtf "$KNOWN" --tool "$arm" --out-dir "$RUN/sweep/$arm"
done
python3 "$SC/class_table.py" --labels "$LABELS" --work "$RUN" --sweep "$RUN/sweep" \
    "${PREDS[@]}" "${VIEWS[@]}" --known-gtf "$KNOWN" --score-sweep "$SC/score_sweep.py" \
    --out "$RUN/class_table.tsv"
if [[ "$VARIANTS" == no ]]; then
    echo "[score] done: $RUN (no variant column: the variant-class steps do not apply)"
    exit 0
fi
mkdir -p "$RUN/sweep/autoref_junction"
python3 "$SC/autoref_chimeras_to_calls.py" --chimeras "$CHIM" --calls "$RUN/sweep/autoref_junction/calls.tsv"
python3 "$SC/score_sweep.py" --mode calls --labels "$LABELS" --pred "$RUN/sweep/autoref_junction/calls.tsv" \
    --tool autoref_junction --out-dir "$RUN/sweep/autoref_junction"
for spec in "B $LB" "S $LS"; do
    set -- $spec
    arm=$1; res=${2:-}
    [[ -n "$res" ]] || continue
    [[ -s "$res" ]] || { echo "LINDTIE results table empty: $res" >&2; exit 5; }
    python3 "$SC/lindtie_to_calls.py" --results "$res" --calls "$RUN/lindtie_${arm}_calls.tsv" \
        --side "$RUN/lindtie_${arm}_side.tsv" 2> "$RUN/lindtie_${arm}_adapter.log"
    python3 "$SC/score_sweep.py" --mode calls --labels "$LABELS" --pred "$RUN/lindtie_${arm}_calls.tsv" \
        --tool "lindtie_$arm" --out-dir "$RUN/sweep/lindtie_$arm" 2> "$RUN/lindtie_${arm}_sweep.log"
    python3 "$SC/lindtie_class_report.py" --labels "$LABELS" --side "$RUN/lindtie_${arm}_side.tsv" \
        --scorer-calls "$RUN/sweep/lindtie_$arm/variant_calls.tsv" --arm "$arm" --out-dir "$RUN/report" \
        --span-rule none > "$RUN/summary_$arm.md"
done
python3 "$SC/variant_class_table.py" --sweep "$RUN/sweep" --out "$RUN/variant_class_table.tsv"
echo "[score] done: $RUN"
