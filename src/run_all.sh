#!/usr/bin/env bash
# The whole pipeline, in order, for every cell line in config/runs.tsv.
#
#   cd deps_chrrna && pixi install --frozen && pixi install --frozen -e em && cd ..
#   THREADS=32 bash src/run_all.sh            # or: pixi run --manifest-path deps_chrrna all
#
# Steps are stamped (src/paths.sh): a step's output is reused only if its script,
# parameters and inputs are unchanged, so this is also the resume command, and a
# changed parameter or upstream file redoes exactly what depends on it. Paths
# come from src/paths.sh and can be overridden in the environment; nothing here
# is machine-specific. Tool versions of every run go to logs/versions.txt.
#
# Steps:
#   refs      00_refs.sh, make_saf.py, 08_context.py      references, SAFs, contexts
#   reads     00_fetch.sh, 01_trim.sh                      SRA -> trimmed FASTQ
#   align     02_star_index.sh, 03_align.sh, 04, 25        STAR 2.7.2b, strand check,
#                                                          length-equalised arm (LEN, default 50)
#   count     05, 09, 12, 13                               TE (random + unique), genes,
#                                                          EM arm + cap100 arm
#   cell      06, 07, 10, 11 (random and unique arms),     per cell line
#             14 + 07 (EM), 06 + 07 (cap100), 15, 16, 24 (intergenic ref),
#             17-19 + 22 (Alu, L1; host_same channel; 22 SCRAMBLE control),
#             17/18/22 for the other read channels (CHANNELS) and the length arm,
#             27 (mRNA-TE mismapping), 28 (anti-baseline content) for LEN_CELLS
#   all       20, 21, 23 (fractionation QC), 26 (antisense artefact),
#             29 (primary claims: the pre-specified acceptance rules, README)
# Run a subset with STEPS, e.g.  STEPS="count cell all" bash src/run_all.sh
set -euo pipefail
export LC_ALL=C

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$ROOT/src/paths.sh"
ENV_BIN="${ENV_BIN:-$ROOT/deps_chrrna/.pixi/envs/default/bin}"
export PATH="$ENV_BIN:$PATH"
export THREADS="${THREADS:-16}"
STEPS="${STEPS:-refs reads align count cell all}"
CHANNELS="${CHANNELS:-anti_same anti_opp host_opp}"   # extra read channels of 17 (host_same always runs)
LEN="${LEN:-50}"
LEN_CELLS="${LEN_CELLS:-K562 T47D}"                   # lines with 2 + 2 Takara libraries
CELLS="${CELLS:-$(tail -n +2 "$ROOT/config/runs.tsv" | cut -f1 | cut -d_ -f1 | awk 'NF && !seen[$0]++')}"
LOG="$ROOT/logs"
mkdir -p "$LOG"

want() { [[ " $STEPS " == *" $1 "* ]]; }
run() {   # run <log name> <command...>
    echo "== $(date '+%F %T')  $1"
    "${@:2}" > "$LOG/$1.log" 2>&1 || { echo "FAILED: $1 (see $LOG/$1.log)" >&2; exit 1; }
}
res_of() { if [ "$1" = K562 ]; then echo "$ROOT/results"; else echo "$ROOT/results/$1"; fi; }
stamped() {   # stamped <log> <output> <script> [param...] -- [input...]: run <script> unless stamped
    local log="$1" out="$2" script="$3"; shift 3
    local fp; fp=$(fingerprint "$script" "$@")
    if stamp_ok "$out" "$fp"; then echo "== $log up to date"; return; fi
    case "$script" in *.py) run "$log" python "$script" ;; *) run "$log" bash "$script" ;; esac
    stamp_write "$out" "$fp"
}

{
    echo "== $(date '+%F %T')  THREADS=$THREADS  STEPS=$STEPS"
    # Each tool's own version flag; TEcount lives in the em env (13 calls it there).
    ver() { "$@" 2>&1 | grep -m1 . ; }
    printf "%-14s %s\n" STAR "$(ver STAR --version)" samtools "$(ver samtools --version)" \
        featureCounts "$(ver featureCounts -v)" cutadapt "$(ver cutadapt --version)" \
        fasterq-dump "$(ver fasterq-dump --version)" python "$(ver python --version)" \
        Rscript "$(ver Rscript --version)" blastn "$(ver blastn -version)" \
        TEcount "$(ver "$ROOT/deps_chrrna/.pixi/envs/em/bin/TEcount" --version)"
    Rscript -e 'for (p in c("DESeq2","fgsea","msigdbr","apeglm")) if (requireNamespace(p, quietly=TRUE)) cat(sprintf("%-14s %s\n", p, packageVersion(p)))' 2>/dev/null
} >> "$LOG/versions.txt"

if want refs; then
    run 00_refs bash src/00_refs.sh
    stamped make_saf "$DATA_DIR/te_copy_key.tsv" src/make_saf.py -- "$TE_GTF"
    stamped 08_context "$DATA_DIR/gencode_intron_anti.saf" src/08_context.py \
        "margin=${EXON_MARGIN:-300}" -- "$GTF" "$DATA_DIR/te_copy_key.tsv" "$REF_DIR/hg38_rmsk.txt.gz"
fi
if want reads; then
    run 00_fetch bash src/00_fetch.sh
    run 01_trim bash src/01_trim.sh
fi
if want align; then
    stamped 02_star_index "$STAR_INDEX/SA" src/02_star_index.sh -- "$GENOME_FA"
    run 03_align bash src/03_align.sh
    run 04_strandedness bash src/04_strandedness.sh
    # Every library must be reverse-stranded (-s 2) unless overridden per sample.
    awk -F'\t' 'NR > 1 && $4 != 2 {print $1}' "$ROOT/results/strandedness.tsv" | while read -r s; do
        v="STRAND_$s"
        [ -n "${!v:-}" ] || { echo "$s is not -s 2 (results/strandedness.tsv); set $v" >&2; exit 1; }
    done
    LEN="$LEN" run 25_len_equalise bash src/25_len_equalise.sh
fi
if want count; then
    run 05_count bash src/05_count.sh
    run 09_gene_count bash src/09_gene_count.sh
    run 12_align_multi bash src/12_align_multi.sh
    run 13_em_count bash src/13_em_count.sh
fi
if want cell; then
    for cell in $CELLS; do
        export CELL="$cell"
        res="$(res_of "$cell")"
        run "06_$cell" python src/06_enrich_chrrna.py
        run "07_$cell" Rscript src/07_deseq2.R
        run "10_$cell" python src/10_context.py
        run "11_$cell" Rscript src/11_context_deseq2.R
        run "10u_$cell" python src/10_context.py "$WORK/counts_unique" "$WORK/gene_counts" "$res/unique"
        run "11u_$cell" Rscript src/11_context_deseq2.R "$res/unique"
        run "14_$cell" python src/14_em_matrix.py
        run "07em_$cell" Rscript src/07_deseq2.R "$res/em"
        run "06cap_$cell" python src/06_enrich_chrrna.py "$WORK/counts_cap100" "$res/cap100"
        run "07cap_$cell" Rscript src/07_deseq2.R "$res/cap100"
        run "15_$cell" python src/15_crosscheck.py
        run "16_$cell" python src/16_boundary.py
        run "24_$cell" python src/24_intergenic_ref.py
        for fam in Alu L1; do
            export FAMILY="$fam"
            run "17_${fam}_$cell" python src/17_gene_alu.py
            run "18_${fam}_$cell" Rscript src/18_gene_alu_gsea.R "$res" "$fam"
            run "19_${fam}_$cell" Rscript src/19_gene_alu_matched.R "$res" "$fam"
            run "22_${fam}_$cell" python src/22_gene_shift.py
            if [[ " $LEN_CELLS " == *" $cell "* ]]; then
                SCRAMBLE=1 run "22scr_${fam}_$cell" python src/22_gene_shift.py
            fi
            for ch in $CHANNELS; do
                export CHANNEL="$ch"
                run "17_${fam}_${ch}_$cell" python src/17_gene_alu.py
                run "18_${fam}_${ch}_$cell" Rscript src/18_gene_alu_gsea.R "$res" "$fam"
                run "22_${fam}_${ch}_$cell" python src/22_gene_shift.py
            done
            unset CHANNEL
            if [[ " $LEN_CELLS " == *" $cell "* ]]; then
                export ARM="len$LEN"
                run "17_${fam}_len_$cell" python src/17_gene_alu.py "$WORK/bam_len$LEN"
                run "18_${fam}_len_$cell" Rscript src/18_gene_alu_gsea.R "$res" "$fam"
                run "22_${fam}_len_$cell" python src/22_gene_shift.py "$WORK/bam_len$LEN"
                unset ARM
            fi
        done
        unset FAMILY
        if [[ " $LEN_CELLS " == *" $cell "* ]]; then
            run "27_$cell" python src/27_mismap_sim.py
            run "28_$cell" python src/28_anti_baseline_diag.py
        fi
    done
fi
if want all; then
    run 20_7sl_check python src/20_7sl_check.py
    run 21_line_comparison python src/21_line_comparison.py
    run 23_fraction_qc python src/23_fraction_qc.py
    run 26_antisense_artefact python src/26_antisense_artefact.py
    run 29_primary_claims python src/29_primary_claims.py
fi
echo "== done; logs in $LOG"
