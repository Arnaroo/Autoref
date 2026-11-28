#!/usr/bin/env bash
set -euo pipefail
LINDTIE="" CASE="" CONTROL="" OUT="" CONFIG=""
while [[ $# -gt 0 ]]; do
    case "$1" in
        --lindtie) LINDTIE="$2"; shift 2;;
        --case)    CASE="$2";    shift 2;;
        --control) CONTROL="$2"; shift 2;;
        --config)  CONFIG="$2";  shift 2;;
        --out-dir) OUT="$2";     shift 2;;
        *) echo "unknown argument: $1" >&2; exit 2;;
    esac
done
[[ -f "$LINDTIE/main.nf" ]] || { echo "--lindtie must name a LINDTIE v0.2.2 clone" >&2; exit 2; }
[[ -s "$CASE" && -s "$CONFIG" && -n "$OUT" ]] || { echo "--case, --config and --out-dir required" >&2; exit 2; }
mkdir -p "$OUT/cases" "$OUT/controls" "$OUT/tmp"
ln -sfn "$(readlink -f "$CASE")" "$OUT/cases/$(basename "$CASE")"
[[ -n "$CONTROL" ]] && ln -sfn "$(readlink -f "$CONTROL")" "$OUT/controls/$(basename "$CONTROL")"
cd "$OUT"
export TMPDIR="$OUT/tmp"
nextflow run "$LINDTIE/main.nf" -params-file "$LINDTIE/params.yaml" -profile singularity,local \
    -c "$CONFIG" \
    --cases_fastq_dir "$OUT/cases" --controls_fastq_dir "$OUT/controls" --minimap2_preset map-ont \
    -work-dir "$OUT/work" -with-report report.html -with-trace trace.txt -with-timeline timeline.html \
    > nextflow.stdout 2> nextflow.stderr
