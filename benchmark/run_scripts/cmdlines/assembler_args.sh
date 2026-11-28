GENOME_BAM="" GENOME="" GTF="" READS="" OUT="" THREADS=16 SAMTOOLS=samtools
while [[ $# -gt 0 ]]; do
    case "$1" in
        --genome-bam) GENOME_BAM="$2"; shift 2;;
        --genome)     GENOME="$2";     shift 2;;
        --gtf)        GTF="$2";        shift 2;;
        --reads)      READS="$2";      shift 2;;
        --threads)    THREADS="$2";    shift 2;;
        --samtools)   SAMTOOLS="$2";   shift 2;;
        --out-dir)    OUT="$2";        shift 2;;
        *) echo "unknown argument: $1" >&2; exit 2;;
    esac
done
[[ -n "$GENOME_BAM" && -e "$GENOME_BAM" ]] || { echo "--genome-bam required" >&2; exit 2; }
[[ -n "$GTF" && -e "$GTF" ]] || { echo "--gtf required" >&2; exit 2; }
[[ -n "$OUT" ]] || { echo "--out-dir required" >&2; exit 2; }
mkdir -p "$OUT"
need_genome() {
    [[ -n "$GENOME" && -e "$GENOME" ]] || { echo "--genome required" >&2; exit 2; }
    [[ -e "$GENOME.fai" ]] || "$SAMTOOLS" faidx "$GENOME"
}
