#!/usr/bin/env bash
# Align the 6 K562 runs with STAR, reproducing GSE296212's published parameters.
#
# The parameters are the authors' own, copied verbatim from the series
# !Sample_data_processing so our Alu/SVA numbers sit on the same footing as their
# published L1 numbers:
#
#   --outFilterMultimapNmax 10000  --winAnchorMultimapNmax 20000
#   --alignTranscriptsPerReadNmax 1000000  --alignEndsType EndToEnd
#   --outSAMmultNmax 1  --outMultimapperOrder Random
#
# READ THIS BEFORE INTERPRETING ANYTHING DOWNSTREAM. The last two are the
# consequential pair: STAR finds up to 10000 alignments for a repeat-derived read
# but reports exactly ONE, chosen at random among them. So:
#
#   * Subfamily-level totals are approximately unbiased -- random assignment
#     spreads a read evenly over the equivalent copies it could have come from,
#     and aggregating puts them back together.
#   * PER-COPY counts are close to meaningless. A read is credited to an
#     arbitrary member of its subfamily, not the one it came from. Do not read
#     the per-copy column as locus-level expression; it exists only so the
#     downstream filter can drop copies with no support at all.
#
# This is also why the authors' own L1HS_1..L1HS_332 per-locus columns should be
# treated with the same caution.
#
# --outSAMattributes NH HI AS nM keeps NH, so multi-mapping depth stays
# inspectable after the fact even though only one alignment is kept.
#
# Reproducibility. --runRNGseed is set explicitly (RNG_SEED, default 777), but
# STAR seeds one generator per thread and hands reads to threads by timing, so
# WHICH copy a multimapper lands on still varies with THREADS and scheduling.
# Subfamily totals barely move (0.03% between two runs); per-copy random-arm
# counts do. Everything per copy is therefore read from unique (NH==1) reads.
# THREADS is recorded in the stamp. STAR_EXTRA appends arguments (e.g. the
# capped comparison run, --outFilterMultimapNmax 100); it is part of the stamp.
# BAMs are written under a .part prefix, checked with samtools quickcheck,
# indexed, then moved into place.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$ROOT/src/paths.sh"
IDX="${1:-$STAR_INDEX}"
FQ="${2:-$WORK/fastq_trimmed}"
OUT="${3:-$WORK/bam}"
THREADS="${THREADS:-16}"
RNG_SEED="${RNG_SEED:-777}"
STAR_EXTRA="${STAR_EXTRA:-}"

for t in STAR samtools; do command -v "$t" >/dev/null || { echo "missing $t" >&2; exit 1; }; done
mkdir -p "$OUT"

# SAMPLES (extended regex, default all) restricts the run, e.g. for 25_len_equalise.sh.
# RUNS: the sample sheet (default config/runs.tsv; 27 passes its simulated libraries).
tail -n +2 "${RUNS:-$ROOT/config/runs.tsv}" | while IFS=$'\t' read -r sample fraction rep run srx layout kit; do
    [ -z "${sample:-}" ] && continue
    [[ "$sample" =~ ${SAMPLES:-.} ]] || continue
    bam="$OUT/${sample}.Aligned.sortedByCoord.out.bam"
    r1="$FQ/${sample}_1.fastq.gz"
    r2="$FQ/${sample}_2.fastq.gz"
    for f in "$r1" "$r2"; do
        [ -s "$f" ] || { echo "missing $f -- run 01_trim.sh first" >&2; exit 1; }
    done
    fp=$(fingerprint "$ROOT/src/03_align.sh" "idx=$IDX" "seed=$RNG_SEED" "threads=$THREADS" \
         "extra=$STAR_EXTRA" -- "$r1" "$r2" "$IDX/SA")
    if stamp_ok "$bam" "$fp"; then
        echo "== $sample up to date, skipping"
        continue
    fi
    echo "== aligning $sample"
    pre="$OUT/${sample}.part."
    STAR --runThreadN "$THREADS" \
         --genomeDir "$IDX" \
         --readFilesIn "$r1" "$r2" \
         --readFilesCommand zcat \
         --runMode alignReads \
         --outSAMtype BAM SortedByCoordinate \
         --outFilterMultimapNmax 10000 \
         --alignTranscriptsPerReadNmax 1000000 \
         --outSAMmultNmax 1 \
         --outMultimapperOrder Random \
         --winAnchorMultimapNmax 20000 \
         --alignEndsType EndToEnd \
         --outSAMattributes NH HI AS nM \
         --runRNGseed "$RNG_SEED" \
         --outTmpDir "$TMPDIR/star_${sample}_$$" \
         $STAR_EXTRA \
         --outFileNamePrefix "$pre"
    samtools quickcheck "${pre}Aligned.sortedByCoord.out.bam"
    samtools index -@ "$THREADS" "${pre}Aligned.sortedByCoord.out.bam"
    for f in Aligned.sortedByCoord.out.bam Aligned.sortedByCoord.out.bam.bai Log.final.out Log.out SJ.out.tab; do
        mv "${pre}$f" "$OUT/${sample}.$f"
    done
    rm -f "${pre}Log.progress.out"
    stamp_write "$bam" "$fp"
done

echo
echo "alignment summary (uniquely + multi-mapped %):"
for log in "$OUT"/*.Log.final.out; do
    s=$(basename "$log" .Log.final.out)
    u=$(awk -F'\t' '/Uniquely mapped reads %/{print $2}' "$log")
    m=$(awk -F'\t' '/% of reads mapped to multiple loci/{print $2}' "$log")
    printf "  %-26s unique %-8s multi %s\n" "$s" "$u" "$m"
done
