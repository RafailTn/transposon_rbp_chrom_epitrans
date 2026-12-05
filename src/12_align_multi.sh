#!/usr/bin/env bash
# Second alignment for the EM arm: identical to 03_align.sh except that STAR
# reports EVERY alignment of a multi-mapping read instead of one at random.
#
# 03_align.sh keeps the authors' --outSAMmultNmax 1 --outMultimapperOrder Random,
# which spreads a repeat read over equivalent loci at random -- not only within a
# subfamily but across subfamilies that share sequence (AluY vs AluSx). That is
# kept as the primary arm for comparability with the published L1 numbers. This
# arm hands all alignments to TEcount (13_em_count.sh), whose EM assigns them in
# proportion to the evidence instead. Subfamilies whose retention differs much
# between the two arms are quantification-sensitive and should be reported so.
#
# Multi-mapping limits follow the TEtranscripts recommendation (100 / 100)
# rather than the authors' 10000; reads with >100 equally good loci carry almost
# no subfamily information. Everything else -- EndToEnd, the index, the trimmed
# FASTQs -- is shared with 03, so the arms differ only in multi-mapper handling.
# Output is unsorted (mates adjacent), as TEcount expects.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$ROOT/src/paths.sh"
IDX="${1:-$STAR_INDEX}"
FQ="${2:-$WORK/fastq_trimmed}"
OUT="${3:-$WORK/bam_multi}"
THREADS="${THREADS:-16}"

command -v STAR >/dev/null || { echo "missing STAR" >&2; exit 1; }
mkdir -p "$OUT"

tail -n +2 "$ROOT/config/runs.tsv" | while IFS=$'\t' read -r sample fraction rep run srx layout kit; do
    [ -z "${sample:-}" ] && continue
    bam="$OUT/${sample}.Aligned.out.bam"
    r1="$FQ/${sample}_1.fastq.gz"
    r2="$FQ/${sample}_2.fastq.gz"
    for f in "$r1" "$r2"; do
        [ -s "$f" ] || { echo "missing $f -- run 01_trim.sh first" >&2; exit 1; }
    done
    fp=$(fingerprint "$ROOT/src/12_align_multi.sh" "idx=$IDX" -- "$r1" "$r2" "$IDX/SA")
    if stamp_ok "$bam" "$fp"; then
        echo "== $sample up to date, skipping"
        continue
    fi
    echo "== aligning $sample (all multi-mapper alignments)"
    STAR --runThreadN "$THREADS" \
         --genomeDir "$IDX" \
         --readFilesIn "$r1" "$r2" \
         --readFilesCommand zcat \
         --runMode alignReads \
         --outSAMtype BAM Unsorted \
         --outFilterMultimapNmax 100 \
         --winAnchorMultimapNmax 100 \
         --alignEndsType EndToEnd \
         --outSAMattributes NH HI AS nM \
         --outTmpDir "$TMPDIR/star_multi_${sample}_$$" \
         --outFileNamePrefix "$OUT/${sample}.part."
    samtools quickcheck "$OUT/${sample}.part.Aligned.out.bam"
    for f in Aligned.out.bam Log.final.out Log.out SJ.out.tab; do
        mv "$OUT/${sample}.part.$f" "$OUT/${sample}.$f"
    done
    rm -f "$OUT/${sample}.part.Log.progress.out"
    stamp_write "$bam" "$fp"
done
