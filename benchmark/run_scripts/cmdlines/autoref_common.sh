AUTOREF="" READS_TABLE="" PROCESS_TABLE="" REALLOCATED_BAM="" GTF="" GENOME="" GENOME_BAM="" OUT=""
FASTQ="" MINIMAP2=minimap2 ASSEMBLY_REPORT="" SAMTOOLS=samtools THREADS=16
while [[ $# -gt 0 ]]; do
    case "$1" in
        --autoref)         AUTOREF="$2";         shift 2;;
        --reads-table)     READS_TABLE="$2";     shift 2;;
        --process-table)   PROCESS_TABLE="$2";   shift 2;;
        --reallocated-bam) REALLOCATED_BAM="$2"; shift 2;;
        --gtf)             GTF="$2";             shift 2;;
        --genome)          GENOME="$2";          shift 2;;
        --genome-bam)      GENOME_BAM="$2";      shift 2;;
        --fastq)           FASTQ="$2";           shift 2;;
        --minimap2)        MINIMAP2="$2";        shift 2;;
        --assembly-report) ASSEMBLY_REPORT="$2"; shift 2;;
        --samtools)        SAMTOOLS="$2";        shift 2;;
        --threads)         THREADS="$2";         shift 2;;
        --out-dir)         OUT="$2";             shift 2;;
        *) echo "unknown argument: $1" >&2; exit 2;;
    esac
done
for f in "$AUTOREF" "$READS_TABLE" "$PROCESS_TABLE" "$REALLOCATED_BAM" "$GTF" "$GENOME" "$GENOME_BAM"; do
    [[ -n "$f" && -e "$f" ]] || { echo "missing input: '$f'" >&2; exit 3; }
done
[[ -n "$OUT" ]] || { echo "--out-dir required" >&2; exit 2; }
mkdir -p "$OUT/bam"
ln -sfn "$REALLOCATED_BAM" "$OUT/bam/reallocated.bam"
if [[ -e "$REALLOCATED_BAM.bai" ]]; then
    ln -sfn "$REALLOCATED_BAM.bai" "$OUT/bam/reallocated.bam.bai"
elif [[ ! -e "$OUT/bam/reallocated.bam.bai" ]]; then
    "$SAMTOOLS" index -@ "$THREADS" -o "$OUT/bam/reallocated.bam.bai" "$REALLOCATED_BAM"
fi
COMMON=( --reads "$READS_TABLE" --process "$PROCESS_TABLE" --bam "$OUT/bam/reallocated.bam"
         --annotation "$GTF" --genome "$GENOME" --genomic-bam "$GENOME_BAM"
         --genic-denovo --genic-candidates-out "$OUT/genic_candidates.tsv"
         --splice-graph-split --split-min-reads=2 )
OUTPUTS=( --integrity-parent-weight 1.0 --threads "$THREADS"
          --out-gff "$OUT/enriched.gff" --out-fasta "$OUT/enriched.fa"
          --discoveries "$OUT/discoveries.tsv" --candidates-out "$OUT/candidates.tsv"
          --out-summary "$OUT/summary.txt" )

run_autoref() {
    local here="$1"; shift
    local cmd=( "$AUTOREF" "$@" )
    echo "cmd: ${cmd[*]}" > "$OUT/cmdline.log"
    set +e
    "${cmd[@]}" > "$OUT/console.txt" 2>&1
    local rc=$?
    set -e
    [[ "$rc" -eq 0 ]] || { echo "autoref exited $rc; see $OUT/console.txt" >&2; exit "$rc"; }
    [[ -s "$OUT/discoveries.tsv" ]] || { echo "autoref wrote no discoveries.tsv; see $OUT/console.txt" >&2; exit 6; }
    python3 "$here/../autoref_to_gff3.py" --discoveries "$OUT/discoveries.tsv" \
        --out "$OUT/autoref_discoveries.gff3" --score-col combined --source autoref
    [[ -s "$OUT/autoref_discoveries.gff3" ]] || { echo "no GFF3 written" >&2; exit 7; }
}
