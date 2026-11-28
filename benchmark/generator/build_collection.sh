#!/usr/bin/env bash
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
RECIPE="" TARGET_GENOME="" TARGET_GTF="" FOREIGN_GENOME="" OUT=""
MINIMAP2=minimap2
BADREAD=badread
THREADS=8
while [[ $# -gt 0 ]]; do
    case "$1" in
        --recipe)         RECIPE="$2";         shift 2;;
        --target-genome)  TARGET_GENOME="$2";  shift 2;;
        --target-gtf)     TARGET_GTF="$2";     shift 2;;
        --foreign-genome) FOREIGN_GENOME="$2"; shift 2;;
        --out-dir)        OUT="$2";            shift 2;;
        --minimap2)       MINIMAP2="$2";       shift 2;;
        --badread)        BADREAD="$2";        shift 2;;
        --threads)        THREADS="$2";        shift 2;;
        *) echo "unknown argument: $1" >&2; exit 2;;
    esac
done
for v in RECIPE TARGET_GENOME TARGET_GTF OUT; do
    [[ -n "${!v}" ]] || { echo "build_collection.sh: --$(echo "$v" | tr 'A-Z_' 'a-z-') is required" >&2; exit 2; }
done
GEN_SEED="" FRAG_SEED="" BADREAD_SEED="" SCREEN="no" GEN_OPTIONS=""
while IFS= read -r line || [[ -n "$line" ]]; do
    [[ -z "${line// }" ]] && continue
    key="${line%%=*}"
    val="${line#*=}"
    case "$key" in
        GEN_SEED|FRAG_SEED|BADREAD_SEED|SCREEN|GEN_OPTIONS) printf -v "$key" '%s' "$val" ;;
        *) echo "build_collection.sh: unknown recipe key '$key' in $RECIPE" >&2; exit 2 ;;
    esac
done < "$RECIPE"
for v in GEN_SEED FRAG_SEED BADREAD_SEED; do
    [[ "${!v}" =~ ^[0-9]+$ ]] || { echo "build_collection.sh: $RECIPE lacks an integer $v" >&2; exit 2; }
done
for f in "$TARGET_GENOME" "$TARGET_GENOME.fai" "$TARGET_GTF"; do
    [[ -s "$f" ]] || { echo "missing input: $f" >&2; exit 3; }
done
[[ -z "$FOREIGN_GENOME" || -s "$FOREIGN_GENOME.fai" ]] || { echo "missing input: $FOREIGN_GENOME.fai" >&2; exit 3; }
[[ -e "$OUT/labels.tsv" ]] && { echo "refusing: $OUT already holds a collection" >&2; exit 2; }
mkdir -p "$OUT"
got="$("$BADREAD" --version 2>&1 | head -1 || true)"
[[ "$got" == "Badread v0.4.1" ]] || { echo "Badread v0.4.1 required, found '$got'" >&2; exit 4; }

GEN_ARGS=(--target-genome "$TARGET_GENOME" --target-gtf "$TARGET_GTF"
          --minimap2 "$MINIMAP2" --species-screen-threads "$THREADS"
          --out-dir "$OUT" --seed "$GEN_SEED")
[[ -n "$FOREIGN_GENOME" ]] && GEN_ARGS+=(--foreign-genome "$FOREIGN_GENOME")
[[ "$SCREEN" == "yes" ]] && GEN_ARGS+=(--target-screen-genome "$TARGET_GENOME")
read -r -a EXTRA <<< "$GEN_OPTIONS"
echo "[build] stage 1: planting"
python3 "$HERE/gen_transcripts.py" "${GEN_ARGS[@]}" "${EXTRA[@]}" 2> >(tee "$OUT/build_stderr.txt" >&2)
if grep -q "SHORT:" "$OUT/build_stderr.txt"; then
    echo "[build] a class came back short; its proportions would be over a smaller denominator" >&2
    exit 6
fi
echo "[build] stage 2: molecules"
python3 "$HERE/drs_fragment.py" --corpus-dir "$OUT" --out-dir "$OUT" --seed "$FRAG_SEED"

echo "[build] standing checks"
declare -A RC
python3 "$HERE/check_bsj_flanks.py" --labels "$OUT/labels.tsv" --genome "$TARGET_GENOME" \
    && RC[bsj]=0 || RC[bsj]=$?
python3 "$HERE/check_collection_claims.py" --labels "$OUT/labels.tsv" --genome "$TARGET_GENOME" \
    --gtf "$TARGET_GTF" > "$OUT/check_claims.txt" && RC[claims]=0 || RC[claims]=$?
cat "$OUT/check_claims.txt"
PATH="$(dirname "$(command -v "$MINIMAP2")"):$PATH" \
python3 "$HERE/check_species_decoys.py" --labels "$OUT/labels.tsv" --fasta "$OUT/truth_transcripts.fasta" \
    --genome "$TARGET_GENOME" --threads "$THREADS" && RC[species]=0 || RC[species]=$?
VARIANT_CHECKS="variant-ranges variant-vs-coords gene-exclusivity minus-strand wild-type-twins novel-exon-flanks annotation-claims"
INCONCLUSIVE=$(awk '/^SUMMARY$/ {s = 1; next} /^overall:/ {s = 0} s && $2 == "INCONCLUSIVE" {print $1}' \
    "$OUT/check_claims.txt" | tr '\n' ' ')
NO_VARIANTS=yes
head -1 "$OUT/labels.tsv" | tr '\t' '\n' | grep -qx variant && NO_VARIANTS=no
GATE=0
for k in bsj claims species; do
    echo "[build]   $k exit ${RC[$k]}"
    if [[ "$k" == claims && "${RC[$k]}" -eq 2 && "$NO_VARIANTS" == yes ]]; then
        only_variant=yes
        for c in $INCONCLUSIVE; do [[ " $VARIANT_CHECKS " == *" $c "* ]] || only_variant=no; done
        if [[ "$only_variant" == yes ]]; then
            echo "[build]   claims: inconclusive only on the variant checks, and this design plants no variant rows"
            continue
        fi
    fi
    [[ "${RC[$k]}" -eq 0 ]] || GATE=1
done
[[ "$GATE" -eq 0 ]] || { echo "[build] a standing check did not pass" >&2; exit 1; }
NTRANS=$(( $(wc -l < "$OUT/labels.tsv") - 1 ))

echo "[build] stage 3: errors"
bash "$HERE/apply_badread.sh" "$BADREAD" "$BADREAD_SEED" "$OUT/fragments.fasta" "$OUT/reads_raw.fastq" \
    2> "$OUT/badread.log"
echo "[build] stage 4: orientation"
python3 "$HERE/orient_reads.py" --in "$OUT/reads_raw.fastq" --out "$OUT/reads.fastq"

( cd "$OUT" && sha256sum truth_transcripts.fasta truth.gff3 labels.tsv fragments.fasta fragments.tsv \
      reads_raw.fastq reads.fastq > MANIFEST.sha256 )
python3 "$HERE/check_manifest.py" --dir "$OUT" --expect labels.tsv="$NTRANS"
python3 "$HERE/check_read_coverage.py" --dir "$OUT" --per-class --expect-transcripts "$NTRANS" \
    --max-zero-frac 0.05
echo "[build] done: $NTRANS planted transcripts in $OUT"
