#!/usr/bin/env bash
# EM quantification of TE subfamilies with TEtranscripts' TEcount, sense and
# antisense, from the all-alignments BAMs of 12_align_multi.sh.
#
# ONE TEcount run per sample over a COMBINED TE GTF: every copy appears twice,
# once on its own strand (gene_id = subfamily) and once flipped (gene_id =
# subfamily + "_as"), counted with one --stranded setting. A multimapper is then
# resolved by a single EM across both orientations. The first version ran sense
# and antisense as separate TEcount jobs, so a multimapper with candidate copies
# in both orientations could be assigned wholly to sense in one run and wholly
# to antisense in the other -- counted twice. 14 splits the _as rows back out.
# The GTF is built from data/te_copy_key.tsv in TEtranscripts' format.
#
# LIKE-FOR-LIKE ARM (cap100). 12 caps multimappers at 100 loci, 03 at 10,000, so
# "random arm vs EM arm" mixed two differences: quantification, and the reads
# with > 100 loci that only the random arm keeps (much of AluY, L1HS, SVA). The
# cap100 arm picks ONE alignment per read at random (seeded, awk srand(SEED))
# from the same 12 BAMs and counts it like 05's random arm into
# work/counts_cap100: EM vs cap100 is the quantification difference alone,
# cap100 vs the 03 random arm is the read-loss difference alone (15).
#
# Outputs are stamped (paths.sh).
#
# --stranded reverse corresponds to featureCounts -s 2 (the verdict from
# 04_strandedness.sh for every library). Override per sample with
# EMSTRAND_<sample>=forward|reverse.
#
# Needs the 'em' pixi env (TEcount requires python 3.10):
#   cd deps_chrrna && pixi install -e em
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$ROOT/src/paths.sh"
BAMDIR="${1:-$WORK/bam_multi}"
OUT="${2:-$WORK/counts_em}"
GENE_GTF="${GENE_GTF:-$GTF}"
TECOUNT="${TECOUNT:-$ROOT/deps_chrrna/.pixi/envs/em/bin/TEcount}"
EMSTRAND_DEFAULT="${EMSTRAND_DEFAULT:-reverse}"
JOBS="${JOBS:-6}"
EMDIR="$DATA_DIR/em"

[ -x "$TECOUNT" ] || { echo "missing $TECOUNT -- cd deps_chrrna && pixi install -e em" >&2; exit 1; }
mkdir -p "$OUT" "$EMDIR"
export LC_ALL=C

SEED="${SEED:-1}"
OUT_CAP="${OUT_CAP:-$WORK/counts_cap100}"
mkdir -p "$OUT_CAP"
fp=$(fingerprint "$ROOT/src/13_em_count.sh" -- "$DATA_DIR/te_copy_key.tsv")
if ! stamp_ok "$EMDIR/te_both.gtf" "$fp"; then
    echo "== building the combined TEtranscripts GTF from te_copy_key.tsv"
    awk -F'\t' -v OFS='\t' 'NR>1{
        cls = ($3=="Alu") ? "SINE" : ($3=="L1") ? "LINE" : "Retroposon"
        a = sprintf("gene_id \"%s\"; transcript_id \"%s\"; family_id \"%s\"; class_id \"%s\";", $2, $1, $3, cls)
        b = sprintf("gene_id \"%s_as\"; transcript_id \"%s_as\"; family_id \"%s\"; class_id \"%s\";", $2, $1, $3, cls)
        flip = ($7=="+") ? "-" : "+"
        print $4, "rmsk", "exon", $5, $6, ".", $7,   ".", a
        print $4, "rmsk", "exon", $5, $6, ".", flip, ".", b
    }' "$DATA_DIR/te_copy_key.tsv" > "$EMDIR/te_both.gtf.part"
    mv "$EMDIR/te_both.gtf.part" "$EMDIR/te_both.gtf"
    stamp_write "$EMDIR/te_both.gtf" "$fp"
fi
fp=$(fingerprint "$ROOT/src/13_em_count.sh" -- "$GENE_GTF")
if ! stamp_ok "$EMDIR/genes.gtf" "$fp"; then
    zcat -f "$GENE_GTF" > "$EMDIR/genes.gtf.part" && mv "$EMDIR/genes.gtf.part" "$EMDIR/genes.gtf"
    stamp_write "$EMDIR/genes.gtf" "$fp"
fi

run_one() {
    local sample="$1"
    local var="EMSTRAND_${sample}"
    local strand="${!var:-$EMSTRAND_DEFAULT}"
    local prefix="$OUT/${sample}.both" bam="$BAMDIR/${sample}.Aligned.out.bam"
    local fp; fp=$(fingerprint "$ROOT/src/13_em_count.sh" "s=$strand" -- "$bam" "$EMDIR/te_both.gtf" "$EMDIR/genes.gtf")
    if stamp_ok "${prefix}.cntTable" "$fp"; then
        echo "== $sample EM up to date"
        return
    fi
    echo "== $sample EM (--stranded $strand)"
    "$TECOUNT" -b "$bam" \
        --GTF "$EMDIR/genes.gtf" --TE "$EMDIR/te_both.gtf" \
        --mode multi --stranded "$strand" --format BAM \
        --outdir "$OUT" --project "${sample}.both" > "${prefix}.log" 2>&1
    stamp_write "${prefix}.cntTable" "$fp"
}
export -f run_one fingerprint stamp_ok stamp_write
export OUT EMDIR TECOUNT EMSTRAND_DEFAULT BAMDIR ROOT
for v in $(compgen -e | grep '^EMSTRAND_'); do export "$v"; done

tail -n +2 "${RUNS:-$ROOT/config/runs.tsv}" | cut -f1 | grep -v '^$' | while read -r s; do
    [ -s "$BAMDIR/${s}.Aligned.out.bam" ] || { echo "missing $BAMDIR/${s}.Aligned.out.bam" >&2; exit 1; }
    echo "$s"
done | xargs -P "$JOBS" -L 1 bash -c 'run_one "$0"'

# cap100 arm: one random alignment per read from the same BAMs. STAR writes all
# alignments of a read consecutively, each carrying NH and HI; per read name a
# random HI in 1..NH is chosen (both mates share it).
STRAND_DEFAULT="${STRAND_DEFAULT:-2}"
tail -n +2 "${RUNS:-$ROOT/config/runs.tsv}" | cut -f1 | grep -v '^$' | while read -r s; do
    bam="$BAMDIR/${s}.Aligned.out.bam"
    var="STRAND_${s}"; strand="${!var:-$STRAND_DEFAULT}"
    rm -f "$OUT_CAP/${s}.pick.bam"        # a pick lives within one sample's iteration only
    for orient in sense antisense; do
        dest="$OUT_CAP/${s}.${orient}.txt"
        fp=$(fingerprint "$ROOT/src/13_em_count.sh" "seed=$SEED" "s=$strand" -- "$bam" "$DATA_DIR/te_${orient}.saf")
        stamp_ok "$dest" "$fp" && continue
        pick="$OUT_CAP/${s}.pick.bam"
        if [ ! -s "$pick" ]; then
            echo "== $s cap100: one random alignment per read"
            samtools view -h "$bam" | awk -F'\t' -v OFS='\t' -v seed="$SEED" '
                BEGIN { srand(seed) }
                /^@/ { print; next }
                { nh = 1; hi = 1
                  for (i = 12; i <= NF; i++) {
                      if ($i ~ /^NH:i:/) nh = substr($i, 6) + 0
                      else if ($i ~ /^HI:i:/) hi = substr($i, 6) + 0 }
                  if ($1 != last) { last = $1; want = int(rand() * nh) + 1 }
                  if (hi == want) print }' | samtools view -b -o "$pick.part" -
            mv "$pick.part" "$pick"
        fi
        echo "== $s cap100 $orient"
        featureCounts -M -O --fraction -F SAF -T "${THREADS:-16}" -p --countReadPairs -s "$strand" \
            -a "$DATA_DIR/te_${orient}.saf" -o "$dest.part" "$pick" > /dev/null 2>&1
        mv "$dest.part" "$dest"; mv "$dest.part.summary" "$dest.summary"
        stamp_write "$dest" "$fp"
    done
    rm -f "$OUT_CAP/${s}.pick.bam"
done

echo
echo "TEcount tables in $OUT, cap100 counts in $OUT_CAP"
echo "next: python src/14_em_matrix.py; python src/06_enrich_chrrna.py $OUT_CAP results/cap100"
