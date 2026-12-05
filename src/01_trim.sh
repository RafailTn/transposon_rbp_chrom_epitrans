#!/usr/bin/env bash
# Adapter-, quality- and length-trim the FASTQs before alignment.
#
# THIS STEP IS NOT OPTIONAL, for a reason specific to this pipeline. 03_align.sh
# runs STAR with --alignEndsType EndToEnd, which is the authors' setting and
# forbids soft-clipping. An untrimmed adapter therefore cannot be clipped off the
# end of a read -- the read simply fails to align, and does so silently. The loss
# is worst for short inserts, which for a fragmented chromatin RNA library is a
# large fraction. Skipping this does not error; it quietly deletes data.
#
# The authors used Cutadapt v1.9.1. This uses whatever modern Cutadapt the env
# provides (see deps_chrrna/pixi.toml): 1.9.1 predates Python 3 support and
# cannot be installed alongside the rest of the toolchain. Adapter removal is
# not where the versions differ meaningfully -- the alignment parameters are,
# and STAR is pinned to the authors' exact 2.7.2b.
#
# Adapters are the standard Illumina TruSeq pair, matching the NEBNext Ultra II
# Directional and Takara kits used for these libraries.
#
# The Takara libraries additionally get the first 3 nt of READ 2 clipped. They
# are SMARTer Stranded Pico v2-type libraries, whose R2 starts with 3 non-templated
# bases from the template-switching oligo: checked on the raw FASTQ, R2 opens with
# GGG in ~50% of reads (GGC ~22%, CGG ~14%), NEB R2 shows no such bias. Under
# --alignEndsType EndToEnd those bases cannot be soft-clipped, so they become
# forced mismatches -- costing alignments and, worse for repeats, lowering the
# score that decides between candidate loci. Takara's own guidance is to clip
# them. Override per sample with CLIP_R2_<sample>=N, or for all with CLIP_R2_DEFAULT.
#
# The same 3 bases also end READ 1 whenever the insert is shorter than the read:
# R1 runs through the insert, then the reverse complement of R2's 3 TSO bases,
# then the adapter. Cutadapt would remove the adapter and leave those 3 bases,
# forced mismatches again, on exactly the short fragments. So for kit=Takara
# the R1 adapter is "NNN" + adapter, with min_overlap=6 for that adapter only:
# with the default overlap of 3, "NNN" alone would match the last 3 bases of
# every read and clip them all.
#
# Kit comes from the `kit` column of config/runs.tsv, not the sample name.
# Outputs are stamped (paths.sh): changing an adapter, MINLEN, QUAL, a clip or
# the input FASTQ redoes the sample; a truncated output is never reused.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$ROOT/src/paths.sh"
FQ="${1:-$WORK/fastq}"
OUT="${2:-$WORK/fastq_trimmed}"
THREADS="${THREADS:-8}"

A1="${ADAPTER_R1:-AGATCGGAAGAGCACACGTCTGAACTCCAGTCA}"
A2="${ADAPTER_R2:-AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT}"
MINLEN="${MINLEN:-25}"
QUAL="${QUAL:-20}"

command -v cutadapt >/dev/null || { echo "missing cutadapt" >&2; exit 1; }
mkdir -p "$OUT"

tail -n +2 "$ROOT/config/runs.tsv" | while IFS=$'\t' read -r sample fraction rep run srx layout kit; do
    [ -z "${sample:-}" ] && continue
    o1="$OUT/${sample}_1.fastq.gz"
    o2="$OUT/${sample}_2.fastq.gz"
    r1="$FQ/${sample}_1.fastq.gz"
    r2="$FQ/${sample}_2.fastq.gz"
    for f in "$r1" "$r2"; do
        [ -s "$f" ] || { echo "missing $f -- run 00_fetch.sh first" >&2; exit 1; }
    done
    var="CLIP_R2_${sample}"
    case "$kit" in Takara) clip_def=3; a1="NNN${A1};min_overlap=6" ;;
                   NEB)    clip_def=0; a1="$A1" ;;
                   *) echo "unknown kit '$kit' for $sample in runs.tsv" >&2; exit 1 ;; esac
    clip="${!var:-${CLIP_R2_DEFAULT:-$clip_def}}"
    fp=$(fingerprint "$ROOT/src/01_trim.sh" "a1=$a1" "a2=$A2" "clip=$clip" "q=$QUAL" "m=$MINLEN" -- "$r1" "$r2")
    if stamp_ok "$o2" "$fp"; then
        echo "== $sample up to date, skipping"
        continue
    fi
    echo "== trimming $sample (kit $kit; R1 adapter $a1; R2 5' clip: $clip nt)"
    cutadapt -j "$THREADS" \
        -a "$a1" -A "$A2" \
        -U "$clip" \
        -q "$QUAL" -m "$MINLEN" \
        --pair-filter=any \
        -o "$o1.part.fastq.gz" -p "$o2.part.fastq.gz" \
        "$r1" "$r2" > "$OUT/${sample}.cutadapt.log"
    mv "$o1.part.fastq.gz" "$o1"
    mv "$o2.part.fastq.gz" "$o2"
    stamp_write "$o2" "$fp"
    grep -E 'Total read pairs|Pairs written|Reads with adapters' \
        "$OUT/${sample}.cutadapt.log" | sed 's/^/    /'
done

echo
echo "trimmed reads in $OUT"
echo "A 'Pairs written' fraction below ~80% is worth investigating before aligning."
