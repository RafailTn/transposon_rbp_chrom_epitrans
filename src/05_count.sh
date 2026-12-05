#!/usr/bin/env bash
# Count reads over TE copies, sense and antisense, with featureCounts.
#
# Matches the authors' quantification flags (-M -F SAF -p, plus their -s) so the
# Alu/SVA numbers are produced the same way as the L1 numbers they published --
# the only difference is that the SAF has Alu and SVA in it.
#
# --countReadPairs is required on top of -p. Since subread 2.0.2, -p alone only
# declares the input paired and still counts READS, so every fragment is counted
# twice and DESeq2 treats two mates of one fragment as independent evidence. (The
# first run of this pipeline had exactly that bug.) The authors' deposited tables
# are htseq-count output whose totals equal read counts, not fragments -- so this
# is a deliberate departure from them, and our totals are ~half of theirs.
#
# -M decides whether multimappers are counted at all. STAR writes one alignment
# per read (--outSAMmultNmax 1) but still sets NH to the number of loci, and
# featureCounts treats NH > 1 as multi-mapping. So -M is what puts the randomly
# placed multimappers into work/counts, and its absence is what makes
# work/counts_unique unique. Do not "simplify" it away.
#
# -O --fraction. RepeatMasker splits one element into several records and nests
# copies inside others (an Alu inside an L1). Without -O a fragment overlapping
# two records is Unassigned_Ambiguity and dropped: 8-10% of assigned fragments in
# Takara chromatin, 3.6% in NEB, concentrated in old, fragmented subfamilies --
# a kit- and age-dependent loss. With -O --fraction a fragment over k records
# gives each 1/k, so it is kept exactly once in total. Per-copy tables are
# therefore fractional; 06/10 round only the subfamily sums.
#
# Orientation comes from counting two SAF files that differ only in the Strand
# column, with the SAME -s value, rather than from flipping -s. See make_saf.py.
#
# UNIQUE ARM. Every sample is also counted WITHOUT -M into work/counts_unique/
# (OUT_UNIQUE): only NH==1 fragments, i.e. reads that can only be that copy. The
# random-placement counts above are fine summed to a subfamily, but splitting a
# subfamily by the context of the copy a multimapper happened to land on (10/11)
# is not: for a multimapper that label says nothing about the read's origin. The
# unique arm is where context-level statements are read; young subfamilies
# (AluY, L1HS, SVA_E/F) thin out in it by construction.
#
# Per-sample strand override (from 04_strandedness.sh), e.g.:
#   STRAND_DEFAULT=2 STRAND_K562_cyto_Takara_rep1=1 bash 05_count.sh
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$ROOT/src/paths.sh"
BAMDIR="${1:-$WORK/bam}"
SAFDIR="${2:-$DATA_DIR}"
OUT="${3:-$WORK/counts}"
OUT_UNIQUE="${OUT_UNIQUE:-$WORK/counts_unique}"
THREADS="${THREADS:-16}"
STRAND_DEFAULT="${STRAND_DEFAULT:-2}"

command -v featureCounts >/dev/null || { echo "missing featureCounts (subread)" >&2; exit 1; }
for f in "$SAFDIR/te_sense.saf" "$SAFDIR/te_antisense.saf"; do
    [ -s "$f" ] || { echo "missing $f -- run make_saf.py first" >&2; exit 1; }
done
mkdir -p "$OUT" "$OUT_UNIQUE"

# RUNS: the sample sheet (default config/runs.tsv; 27 passes its simulated libraries).
tail -n +2 "${RUNS:-$ROOT/config/runs.tsv}" | while IFS=$'\t' read -r sample fraction rep run srx layout kit; do
    [ -z "${sample:-}" ] && continue
    bam="$BAMDIR/${sample}.Aligned.sortedByCoord.out.bam"
    [ -s "$bam" ] || { echo "missing $bam -- run 03_align.sh first" >&2; exit 1; }

    var="STRAND_${sample}"
    strand="${!var:-$STRAND_DEFAULT}"

    for arm in random unique; do
        if [ "$arm" = random ]; then dir="$OUT"; multi="-M"; else dir="$OUT_UNIQUE"; multi=""; fi
        for orient in sense antisense; do
            dest="$dir/${sample}.${orient}.txt"
            saf="$SAFDIR/te_${orient}.saf"
            fp=$(fingerprint "$ROOT/src/05_count.sh" "arm=$arm" "s=$strand" -- "$bam" "$saf")
            if stamp_ok "$dest" "$fp"; then
                echo "== $sample $orient ($arm) up to date"
                continue
            fi
            echo "== $sample $orient ($arm, -s $strand)"
            featureCounts $multi -O --fraction -F SAF -T "$THREADS" -p --countReadPairs -s "$strand" \
                -a "$saf" -o "$dest.part" "$bam"
            mv "$dest.part" "$dest"; mv "$dest.part.summary" "$dest.summary"
            stamp_write "$dest" "$fp"
        done
    done
done

echo
echo "assignment rates:"
for f in "$OUT"/*.summary; do
    s=$(basename "$f" .txt.summary)
    awk -F'\t' -v s="$s" '
        $1=="Assigned"{a=$2} {if(NR>1) t+=$2}
        END{printf "  %-38s %12d / %12d  (%.1f%%)\n", s, a, t, 100*a/t}' "$f"
done
echo
echo "Next:"
echo "  python src/06_enrich_chrrna.py"
