#!/usr/bin/env bash
set -euo pipefail
MINIMAP2=minimap2
SAMTOOLS=samtools
THREADS=1
READS="" GENOME="" TRANSCRIPTOME="" BACKGROUND="" OUTDIR="" LABEL="mix"
while [[ $# -gt 0 ]]; do
    case "$1" in
        --reads)         READS="$2";         shift 2;;
        --genome)        GENOME="$2";        shift 2;;
        --transcriptome) TRANSCRIPTOME="$2"; shift 2;;
        --background)    BACKGROUND="$2";    shift 2;;
        --out-dir)       OUTDIR="$2";        shift 2;;
        --label)         LABEL="$2";         shift 2;;
        --minimap2)      MINIMAP2="$2";      shift 2;;
        --samtools)      SAMTOOLS="$2";      shift 2;;
        --threads)       THREADS="$2";       shift 2;;
        *) echo "unknown argument: $1" >&2; exit 2;;
    esac
done
[[ -f "$READS" ]] || { echo "--reads FASTQ required" >&2; exit 2; }
[[ -f "$GENOME" ]] || { echo "--genome FASTA required" >&2; exit 2; }
[[ -n "$OUTDIR" ]] || { echo "--out-dir required" >&2; exit 2; }
mkdir -p "$OUTDIR"
LOG="$OUTDIR/mix.log"
echo "[mix] minimap2 $("$MINIMAP2" --version 2>&1); $("$SAMTOOLS" --version 2>&1 | head -1)" | tee "$LOG"
GENOME_BAM="$OUTDIR/${LABEL}.genome.splice.sorted.bam"
"$MINIMAP2" -ax splice -k 14 --seed 42 -t "$THREADS" "$GENOME" "$READS" 2>>"$LOG" \
    | "$SAMTOOLS" sort -@ 1 -O bam -o "$GENOME_BAM" -
"$SAMTOOLS" index "$GENOME_BAM"
echo "[mix] $GENOME_BAM: $("$SAMTOOLS" view -c "$GENOME_BAM") records" | tee -a "$LOG"
if [[ -n "$TRANSCRIPTOME" && -n "$BACKGROUND" ]]; then
    [[ -f "$TRANSCRIPTOME" ]] || { echo "--transcriptome not found: $TRANSCRIPTOME" >&2; exit 2; }
    [[ -f "$BACKGROUND" ]] || { echo "--background not found: $BACKGROUND" >&2; exit 2; }
    SYNTH_TX="$OUTDIR/${LABEL}.synth.tx.sorted.bam"
    "$MINIMAP2" -ax map-ont -k 14 -N 10 --MD --seed 42 -t "$THREADS" "$TRANSCRIPTOME" "$READS" 2>>"$LOG" \
        | "$SAMTOOLS" sort -@ 1 -O bam -o "$SYNTH_TX" -
    "$SAMTOOLS" index "$SYNTH_TX"
    MIXED_TX="$OUTDIR/${LABEL}.tx.sorted.bam"
    "$SAMTOOLS" merge -f -@ 1 -O bam "$OUTDIR/.${LABEL}.merge.bam" "$SYNTH_TX" "$BACKGROUND"
    "$SAMTOOLS" sort -@ 1 -O bam -o "$MIXED_TX" "$OUTDIR/.${LABEL}.merge.bam"
    rm -f "$OUTDIR/.${LABEL}.merge.bam"
    "$SAMTOOLS" index "$MIXED_TX"
    echo "[mix] $MIXED_TX: $("$SAMTOOLS" view -c "$MIXED_TX") records, the allocation input" | tee -a "$LOG"
fi
