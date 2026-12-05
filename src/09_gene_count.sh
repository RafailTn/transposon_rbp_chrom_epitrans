#!/usr/bin/env bash
# Count GENCODE genes (exons) and host introns, to give the TE analysis a
# gene-based normalisation and an intronic baseline.
#
# Outputs per sample:
#   <sample>.genes.txt    featureCounts over GENCODE exons, by gene_id, unique
#                         alignments only (no -M: standard gene counting).
#                         Used for gene-based size factors (10_context.py), and
#                         by 15_compare_geo.py against the authors' gene rows.
#   <sample>.intron.{multi,unique}.txt       host-strand clean baseline
#   <sample>.intron_anti.{multi,unique}.txt  anti-host clean baseline, counted
#                         with the strand flipped
#                         (data/gencode_intron{,_anti}.saf from 08). "multi"
#                         counts with -M like the random-placement TE arm,
#                         "unique" without it like the unique arm: 10 pairs each
#                         TE arm with the baseline counted the same way. (The
#                         first version paired unique TE counts with an -M
#                         baseline.)
# Baseline fragments must lie >= BASE_FRAC (default 0.9) inside the clean
# intervals (--fracOverlap). The clean space is fragmented (~2.9 M intervals
# between repeats and exon margins), and with featureCounts' default 1-bp
# overlap a fragment sitting mostly in an Alu and touching a clean gap was
# counted as baseline: 28 found 42% of the cytoplasmic anti baseline on SINE
# sequence that way, and 50% of the chromatin one on some repeat.
# All outputs are stamped (paths.sh): a rebuilt SAF or a new BAM recounts.
#
# Same strand handling as 05_count.sh: STRAND_<sample> or STRAND_DEFAULT, and
# --countReadPairs so the unit is the fragment.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$ROOT/src/paths.sh"
BAMDIR="${1:-$WORK/bam}"
OUT="${2:-$WORK/gene_counts}"
INTRON_SAF="${INTRON_SAF:-$DATA_DIR/gencode_intron.saf}"
INTRON_ANTI_SAF="${INTRON_ANTI_SAF:-$DATA_DIR/gencode_intron_anti.saf}"
THREADS="${THREADS:-16}"
BASE_FRAC="${BASE_FRAC:-0.9}"
STRAND_DEFAULT="${STRAND_DEFAULT:-2}"

command -v featureCounts >/dev/null || { echo "missing featureCounts (subread)" >&2; exit 1; }
for f in "$GTF" "$INTRON_SAF" "$INTRON_ANTI_SAF"; do
    [ -s "$f" ] || { echo "missing $f (intron SAF: run 08_context.py)" >&2; exit 1; }
done
mkdir -p "$OUT"

tail -n +2 "$ROOT/config/runs.tsv" | while IFS=$'\t' read -r sample fraction rep run srx layout kit; do
    [ -z "${sample:-}" ] && continue
    bam="$BAMDIR/${sample}.Aligned.sortedByCoord.out.bam"
    [ -s "$bam" ] || { echo "missing $bam -- run 03_align.sh first" >&2; exit 1; }
    var="STRAND_${sample}"
    strand="${!var:-$STRAND_DEFAULT}"

    # count <out> <-s> <annotation> [featureCounts args...]
    count() {
        local out="$1" st="$2" ann="$3"; shift 3
        local fp; fp=$(fingerprint "$ROOT/src/09_gene_count.sh" "s=$st" "args=$*" -- "$bam" "$ann")
        if stamp_ok "$out" "$fp"; then echo "== $(basename "$out") up to date"; return; fi
        echo "== $(basename "$out") (-s $st)"
        featureCounts -T "$THREADS" -p --countReadPairs -s "$st" "$@" -a "$ann" -o "$out.part" "$bam"
        mv "$out.part" "$out"; mv "$out.part.summary" "$out.summary"
        stamp_write "$out" "$fp"
    }
    count "$OUT/${sample}.genes.txt" "$strand" "$GTF" -t exon -g gene_id
    for arm in multi unique; do
        m=(); [ "$arm" = multi ] && m=(-M)
        count "$OUT/${sample}.intron.$arm.txt" "$strand" "$INTRON_SAF" "${m[@]}" -F SAF --fracOverlap "$BASE_FRAC"
        count "$OUT/${sample}.intron_anti.$arm.txt" "$((3 - strand))" "$INTRON_ANTI_SAF" "${m[@]}" -F SAF --fracOverlap "$BASE_FRAC"
    done
done

echo
echo "gene assignment rates:"
for f in "$OUT"/*.genes.txt.summary; do
    s=$(basename "$f" .genes.txt.summary)
    awk -F'\t' -v s="$s" '
        $1=="Assigned"{a=$2} {if(NR>1) t+=$2}
        END{printf "  %-26s %12d / %12d  (%.1f%%)\n", s, a, t, 100*a/t}' "$f"
done
