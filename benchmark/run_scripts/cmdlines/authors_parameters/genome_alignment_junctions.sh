#!/usr/bin/env bash
set -euo pipefail
GENOME="" READS="" JUNC="" OUT="" MINIMAP2=minimap2 T2GD=t2gd-cli THREADS=16
while [[ $# -gt 0 ]]; do
    case "$1" in
        --genome)    GENOME="$2";   shift 2;;
        --reads)     READS="$2";    shift 2;;
        --junctions) JUNC="$2";     shift 2;;
        --out-dir)   OUT="$2";      shift 2;;
        --minimap2)  MINIMAP2="$2"; shift 2;;
        --t2gd)      T2GD="$2";     shift 2;;
        --threads)   THREADS="$2";  shift 2;;
        *) echo "unknown argument: $1" >&2; exit 2;;
    esac
done
[[ -s "$GENOME" && -s "$READS" && -s "$JUNC" && -n "$OUT" ]] || { echo "--genome, --reads, --junctions and --out-dir required" >&2; exit 2; }
mkdir -p "$OUT"
CMD=( "$MINIMAP2" -ax splice -uf -k 14 --secondary=no --seed 42 --junc-bed "$JUNC" -t "$THREADS" "$GENOME" "$READS" )
SORT=( "$T2GD" sort -i genome_junc.sam -o genome_junc.bam -t "$THREADS" --index )
{ echo "align: ${CMD[*]}"; echo "sort: ${SORT[*]}"; } > "$OUT/cmdline.log"
"${CMD[@]}" > "$OUT/genome_junc.sam"
( cd "$OUT" && "${SORT[@]}" )
[[ -s "$OUT/genome_junc.bam" ]] || { echo "the sort wrote no genome_junc.bam" >&2; exit 4; }
rm -f "$OUT/genome_junc.sam"
