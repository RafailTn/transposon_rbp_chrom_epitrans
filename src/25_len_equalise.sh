#!/usr/bin/env bash
# Read-length sensitivity arm: every read cut to exactly LEN nt, then realigned.
#
# WHY. The unique-read tests (17/18/22, the unique context arm of 10/11, 24)
# compare TE-body reads with non-repeat reads, chromatin against cytoplasm. A
# read inside a repeat stays unique only if it is long enough to reach a
# diagnostic difference. If one fraction's libraries carry shorter effective
# reads (more adapter trimming, a higher "too short" rate), fewer of its TE reads
# stay unique, and every TE looks displaced toward the other fraction -- with no
# biology involved. Cutting both mates of every pair to the same length removes
# that difference: if a TE-vs-intron score survives here, read length is not
# what produced it.
#
# What it does, for the libraries matching LEN_SAMPLES (default: the Takara
# chromatin/cytoplasm pairs of the lines with 2 + 2, K562 and T47D; MCF7's 1 + 1
# cannot run the per-gene test anyway):
#   cutadapt -l LEN -m LEN    work/fastq_trimmed -> work/fastq_len<LEN>
#                             (pairs with either mate shorter than LEN dropped)
#   03_align.sh               same STAR 2.7.2b settings -> work/bam_len<LEN>
# Then run_all.sh counts the arm with 17 (ARM=len<LEN>) and scores it with 18/22.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$ROOT/src/paths.sh"
LEN="${LEN:-50}"
LEN_SAMPLES="${LEN_SAMPLES:-^(K562|T47D)_(chr|cyto)_Takara_rep[0-9]+$}"
THREADS="${THREADS:-8}"
FQ="$WORK/fastq_trimmed"
OUT_FQ="$WORK/fastq_len$LEN"
OUT_BAM="$WORK/bam_len$LEN"

command -v cutadapt >/dev/null || { echo "missing cutadapt" >&2; exit 1; }
mkdir -p "$OUT_FQ"

tail -n +2 "$ROOT/config/runs.tsv" | while IFS=$'\t' read -r sample fraction rep run srx layout kit; do
    [[ "$sample" =~ $LEN_SAMPLES ]] || continue
    o2="$OUT_FQ/${sample}_2.fastq.gz"
    for m in 1 2; do
        [ -s "$FQ/${sample}_$m.fastq.gz" ] || { echo "missing $FQ/${sample}_$m.fastq.gz -- run 01_trim.sh" >&2; exit 1; }
    done
    # Stamped on LEN and the trimmed inputs: a re-trim re-cuts (and so realigns).
    fp=$(fingerprint "$ROOT/src/25_len_equalise.sh" "len=$LEN" -- "$FQ/${sample}_1.fastq.gz" "$FQ/${sample}_2.fastq.gz")
    if stamp_ok "$o2" "$fp"; then echo "== $sample already cut to $LEN"; continue; fi
    echo "== cutting $sample to $LEN nt"
    cutadapt -j "$THREADS" -l "$LEN" -m "$LEN" --pair-filter=any \
        -o "$OUT_FQ/${sample}_1.part.fastq.gz" -p "$OUT_FQ/${sample}_2.part.fastq.gz" \
        "$FQ/${sample}_1.fastq.gz" "$FQ/${sample}_2.fastq.gz" > "$OUT_FQ/${sample}.cutadapt.log"
    mv "$OUT_FQ/${sample}_1.part.fastq.gz" "$OUT_FQ/${sample}_1.fastq.gz"
    mv "$OUT_FQ/${sample}_2.part.fastq.gz" "$o2"
    stamp_write "$o2" "$fp"
    grep -E 'Total read pairs|Pairs written' "$OUT_FQ/${sample}.cutadapt.log" | sed 's/^/    /'
done

SAMPLES="$LEN_SAMPLES" bash "$ROOT/src/03_align.sh" "$STAR_INDEX" "$OUT_FQ" "$OUT_BAM"
