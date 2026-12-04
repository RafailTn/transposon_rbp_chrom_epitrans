# Chromatin retention of L1 / Alu / SVA RNA in K562 (GSE296212, hg38)

Re-quantification of the GSE296212 chromatin and cytoplasmic RNA-seq from raw reads, to
ask whether TE RNA stays on chromatin or is exported — for **Alu and SVA** as well as L1.

Full write-up of the results: [Chromatin retention of L1, Alu and SVA RNA in K562](https://claude.ai/artifact/HjaW12Gc5ymympWN3CbniU).

## Why this exists

GSE296212 (SubSeries of GSE296213, "LINE-1 locus transcription nucleates oncogenic
chromatin architecture") deposits one `.txt.gz` count table per sample and nothing else:
~28,300 gene symbols plus 10,171 L1 loci, **0 Alu and 0 SVA rows**. The tables are
htseq-count output (read level, multi-mappers dropped), and the L1 rows are full-length
copies (they match our L1 copies >= 5 kb per subfamily). No sample ships a bigWig, BED
or BAM, so raw reads are the only route.

The assay fits: ribo-depleted (non-polyadenylated TE transcripts survive), stranded,
paired-end, already hg38.

## Samples

| sample | fraction | kit | run | role |
|---|---|---|---|---|
| K562_chr_Takara_rep1/2 | chromatin | Takara (SMARTer Pico v2-type) | SRR33381451 / 450 | contrast numerator |
| K562_cyto_Takara_rep1/2 | cytoplasm | Takara | SRR33381449 / 448 | contrast denominator |
| K562_chrRNA_rep1/2 | chromatin | NEB Ultra II Directional | SRR33381486 / 484 | independent chromatin check |
| T47D_chr_Takara_rep1/2 | chromatin | Takara | SRR33381456 / 455 | replication line, numerator |
| T47D_cyto_Takara_rep1/2 | cytoplasm | Takara | SRR33381454 / 453 | replication line, denominator |
| MCF7_chr_Takara_rep1 | chromatin | Takara | SRR33381458 | third line, numerator (no replicate) |
| MCF7_cyto_Takara_rep1 | cytoplasm | Takara | SRR33381457 | third line, denominator (no replicate) |

Sample metadata lives in `config/runs.tsv`. 17.3 GB of SRA, ~100 GB of FASTQ (deleted after alignment on 2026-12-02;
`00`/`01` refetch and retrim them, needed only to realign); the STAR index
needs ~32 GB RAM. The cytoplasm libraries are ~35% rRNA.

```
retention = log2( chromatin_takara / cytoplasm_takara )
```

chrRNA alone has no denominator ("Alu is abundant in chromatin RNA" mostly restates Alu
copy number); the Takara cytoplasm pair supplies it. NEB has no cytoplasm partner, so it
cannot replicate a retention result.

## Environment

`deps_chrrna/` is a self-contained pixi project; nothing else needs to be installed.

```bash
cd deps_chrrna && pixi install && pixi install -e em && cd ..
THREADS=32 bash src/run_all.sh          # everything, resumable; or: cd deps_chrrna && pixi run all
```

`run_all.sh` puts the env on `PATH` itself. To run single steps by hand:
`export PATH=$PWD/deps_chrrna/.pixi/envs/default/bin:$PATH LC_ALL=C THREADS=32`.

- `default`: STAR **2.7.2b** (pinned exactly — the GSE296212 version; multi-mapper
  handling is the measurement for repeats), sra-tools, cutadapt, subread, samtools,
  python 3.12/numpy, R/DESeq2, fgsea, msigdbr, BLAST (for `20`).
- `em`: TEtranscripts (`TEcount`), which needs python 3.10 and cannot share the default solve.

It is deliberately separate from the eCLIP project's `deps/`, whose `==` pins must not move.

## Paths

Nothing machine-specific is hard-coded. `src/paths.sh` (shell) and `src/paths.py`
(Python) hold every default, all project-relative, each overridable from the environment:

| variable | default | what |
|---|---|---|
| `REF_DIR` | `data/ref` | references fetched by `00_refs.sh` (md5s in `data/ref/SOURCES.tsv`) |
| `GTF` | `$REF_DIR/gencode.v47.primary_assembly.annotation.gtf.gz` | GENCODE 47 |
| `GENOME_FA` | `$REF_DIR/GRCh38.primary_assembly.genome.fa` | GRCh38 primary, GENCODE 47 |
| `TE_GTF` | `$REF_DIR/hg38_L1_Alu_SVA_canonical.gtf` | built from UCSC `rmsk` by `rmsk_to_canonical_gtf.sh` |
| `STAR_INDEX` | `data/star_index` | |
| `GEO_DIR` | `data/geo_tables` | authors' tables, listed in `config/geo_tables.tsv` |
| `WORK` | `work` | FASTQ, BAMs, counts |
| `TMPDIR` | `$WORK/tmp` | kept off a small system `/tmp` |

## Layout

```
chrrna/
├── config/runs.tsv     sample sheet: every step iterates over it
├── config/geo_tables.tsv  GSM accession + URL of each sample's author table
├── src/                the pipeline, 00–26 + make_saf.py; run_all.sh; paths.sh/.py
├── deps_chrrna/        pixi environment (pixi.toml, pixi.lock)
├── data/               ref/ (00_refs.sh), star_index/, TE and GENCODE-derived annotations, geo_tables/
├── work/               intermediates: fastq/ and fastq_trimmed/ (emptied; cutadapt logs kept), bam/, bam_multi/, counts*/, gene_*counts/, boundary_counts/, strand_check/
├── results/            final tables; results/em/ is the EM arm
├── logs/               run logs and step stdout
└── archive/v1/         the first, buggy run, kept for comparison
```

`data/`, `work/`, `archive/` and `logs/` are git-ignored. Every script resolves its
default paths from the project root, so steps run from any directory with no arguments;
arguments override the defaults.

## Pipeline

Every step skips a sample whose output exists — delete the output to redo it.

**Cell lines.** Fetch, trim, align and count steps cover every row of `runs.tsv`.
The analysis steps (`06`, `07`, `10`, `11`, `14`–`19`) work on one cell line at a
time, chosen by `CELL` (default `K562`, the `<CELL>_*` samples). They write to
`results/` for K562 and to `results/<CELL>/` otherwise, so each line has its own
gene size factors and models, and adding a line leaves the K562 tables
byte-identical. T47D: `CELL=T47D python src/06_enrich_chrrna.py`, etc.; the
whole chain is in `src/run_all.sh` (`CELLS="T47D" STEPS=cell`).
MCF7 has one library per fraction: `06`, `07` and `11` then give point
estimates (log2 ratios under the same size factors; no lfcSE, p or padj, and
NA up/down counts in the summary), and `18`/`19` skip, because the per-gene
model is saturated at 1 + 1, and `22` skips with them.

```bash
# references (GENCODE 47 + md5, UCSC rmsk -> TE GTF, GEO tables), SAFs, contexts
bash   src/00_refs.sh                                      # -> data/ref/, data/geo_tables/
python src/make_saf.py                                     # -> data/te_{sense,antisense}.saf, te_copy_key.tsv
python src/08_context.py                                   # -> data/te_context.tsv, gencode_intron{,_anti}.saf

# primary arm (authors' alignment settings)
bash   src/00_fetch.sh                                     # -> work/fastq
bash   src/01_trim.sh                                      # -> work/fastq_trimmed (TruSeq adapters + 3 nt off Takara R2)
bash   src/02_star_index.sh                                # -> data/star_index
bash   src/03_align.sh                                     # -> work/bam
bash   src/04_strandedness.sh                              # -> results/strandedness.tsv (-s 2 for all twelve; bleed-through)
bash   src/05_count.sh                                     # -> work/counts (random placement), work/counts_unique (NH==1)
python src/06_enrich_chrrna.py                             # -> results/subfamily_counts.tsv, chromatin_retention.tsv
Rscript src/07_deseq2.R                                    # TE-only normalisation: a ranking, not retention calls

# genomic context + gene-based normalisation
bash   src/09_gene_count.sh                                # -> work/gene_counts (genes, host-strand and host-antisense introns)
python src/10_context.py
Rscript src/11_context_deseq2.R                            # -> results/chromatin_retention_context*.tsv
python src/10_context.py work/counts_unique work/gene_counts results/unique
Rscript src/11_context_deseq2.R results/unique             # unique arm: where context statements are read

# EM arm (TEtranscripts over all alignments)
bash   src/12_align_multi.sh                               # -> work/bam_multi
bash   src/13_em_count.sh                                  # -> work/counts_em
python src/14_em_matrix.py                                 # -> results/em/
Rscript src/07_deseq2.R results/em

# cross-checks: authors' GEO tables, random vs EM arm, NEB vs Takara
python src/15_crosscheck.py

# Alu boundary test (own transcript vs read-through)
python src/16_boundary.py                                  # -> results/boundary_test.tsv

# host-gene test: intronic TE RNA vs the gene's own introns (unique reads)
python src/17_gene_alu.py                                  # -> results/gene_alu_counts.tsv
Rscript src/18_gene_alu_gsea.R                             # per-gene score, raw + regression-adjusted GSEA
Rscript src/19_gene_alu_matched.R                          # expression-matched GSEA; matched controls over all Hallmark sets
python src/22_gene_shift.py                                # position control: TE footprint rotated within its gene
FAMILY=L1 python src/17_gene_alu.py                        # same for intronic L1, + per-lineage counts
Rscript src/18_gene_alu_gsea.R results L1                  # -> results/gene_l1_*
Rscript src/19_gene_alu_matched.R results L1
FAMILY=L1 python src/22_gene_shift.py

# 7SL / BC200 check of the cytoplasmic young-Alu signal (all cell lines at once)
python src/20_7sl_check.py                                 # -> results/7sl_check_*.tsv

# per-gene TE-vs-intron point estimate, the same way for every line (needs 17 run for each)
python src/21_line_comparison.py                           # -> results/line_comparison_gene_scores.tsv

# robustness checks (see "Robustness checks" below)
python src/23_fraction_qc.py                               # -> results/fraction_qc{,_lines}.tsv
python src/24_intergenic_ref.py                            # -> results/intergenic_ref.tsv
CHANNEL=anti_same python src/17_gene_alu.py                # also anti_opp, host_opp; then 18 and 22
LEN=50 bash src/25_len_equalise.sh                         # -> work/bam_len50 (K562, T47D Takara)
ARM=len50 python src/17_gene_alu.py work/bam_len50         # then 18, and 22 work/bam_len50
python src/26_antisense_artefact.py                        # -> results/antisense_artefact.tsv
```

`run_all.sh` runs all of these (`CHANNELS`, `LEN`, `LEN_CELLS` choose the extras).

## Robustness checks

Five checks run on top of the main analysis. Each asks whether a confound could produce the
main results by itself.

1. **Fractionation quality (`23`).** Every retention number is a chromatin/cytoplasm ratio,
   so it is only as good as the fractionation. Leakage is read from the gene counts:
   - MALAT1/NEAT1, snRNAs and 7SK appearing in cytoplasm;
   - chrM mRNA appearing in chromatin;
   - the intronic share in cytoplasm.

   `fraction_qc_lines.tsv` gives the two leak indices per line (`nuclear_lnc_in_cyto`,
   `mt_mRNA_in_chr`). Compare them before comparing any retention level across lines. The
   table also lists each library's STAR read-length and too-short statistics.
2. **A reference for intergenic copies (`24`).** Intronic copies are compared with their
   host's introns, but intergenic copies only ever met mRNA. `24` compares them with matched
   non-repeat intergenic windows: same length, same chromosome, same decile of distance to
   the nearest gene, and outside every padded gene body and every RepeatMasker repeat. It
   uses unique fragments and 100 window sets. `excess` > 0 means more chromatin-bound than
   matched non-repeat intergenic RNA.
3. **All four intronic read channels (`17`/`18`/`22`, `CHANNEL`).**

   | channel | copies | reads | baseline |
   |---|---|---|---|
   | `host_same` (default) | intron_same | with host (TE sense) | host-strand introns |
   | `anti_same` | intron_same | against host (TE antisense) | anti-host introns, opposite-strand gene bodies removed |
   | `anti_opp` | intron_opp | against host (TE sense) | as above |
   | `host_opp` | intron_opp | with host (TE antisense) | host-strand introns |

   - The `anti_*` channels are where a copy's own transcription shows up: antisense Alu/SVA
     (`anti_same`), and sense transcription of copies inverted relative to their host
     (`anti_opp`).
   - `host_opp` is the pre-mRNA control. A copy that only rides along in host pre-mRNA should
     score about 0 there.
   - Outputs are `gene_<fam>_<channel>_*`.
4. **Read length (`25`, `ARM=len50`).** A TE read stays unique only if it is long enough. If one
   fraction carried shorter reads, its TE reads would be lost from every unique-read test.
   `25` cuts every mate of the K562 and T47D Takara libraries to exactly 50 nt, realigns with
   the same settings, and reruns `17`/`18`/`22` on the result (`gene_<fam>_len50_*`). A score
   that survives this is not a read-length effect.
5. **Antisense as a library artefact (`26`).** Strand bleed-through and template switching
   create antisense reads in proportion to sense reads at the same copy:
   expected antisense = f/(1−f) × sense, where f is the library's bleed fraction from `04`.
   Per library, family and context, `antisense_artefact.tsv` gives:
   - `log2_excess` of observed over expected antisense;
   - the share of antisense on copies with no sense read (`anti_zero_s`), where an artefact
     can't put reads;
   - the antisense/sense ratio across sense-depth quartiles (an artefact gives a flat ratio);
   - the Spearman correlation between sense and antisense counts.

   Read it for intergenic and `intron_same` copies. For `intron_opp`, antisense *is* host
   pre-mRNA.


## Results in brief

| Question | Answer | Output |
|---|---|---|
| Does the pipeline reproduce the authors? | Genes r = 0.97; full-length L1 abundance ρ 0.95–1.00; L1 retention ρ 0.93, 37/37 same direction | `results/crosscheck_summary.tsv` |
| L1 retention | Chromatin-retained in every context (median +5.5). Inside genes it is more retained than its own host's introns: per-gene median +0.84 (K562), +0.68 (T47D). The within-gene rotation null gives +0.5 to +1.1 for every lineage (z 2.4–6.5), while the pre-mRNA control channel is −0.5 to −0.9, so the effect is orientation-specific. It also holds intergenically against matched non-repeat windows (+1.7 K562, +1.1 T47D, +1.8 MCF7). L1HS not special | `results/gene_l1_*`, `results/intergenic_ref.tsv` |
| Alu retention | Unique-only counting barely moves the gene-normalised family medians (≤ 0.3, except SVA intergenic, n = 6, up to 0.65). The context-level `delta_vs_intron` now uses a strand-matched baseline, but the anti-host baseline turned out to be dominated by a cytoplasmic antisense species (+0.83 against +4.1 for host-strand introns), so read the per-gene tests below rather than the pooled deltas | `results/chromatin_retention_context*.tsv`, `results/unique/` |
| Is the intronic Alu signal sense-specific? | **Only partly.** Same-strand sense Alu sits below its host's introns (per-gene median −0.49 K562, −0.18 T47D; AluJ ≈ 0, AluS −0.58, AluY −0.78 in K562). But in the count-weighted rotation test the **pre-mRNA control** (host-strand reads over inverted Alus) is just as negative (AluS −1.02 vs −0.99 in K562, −1.35 vs −1.09 in T47D). The cytoplasm-leaning footprint is therefore largely orientation-independent and concentrated in highly expressed genes, which fits misassigned reads from mRNA-embedded Alus. Only the K562 per-gene median stays clearly below its control (AluS −0.58 vs −0.05, AluY −0.78 vs −0.34); T47D does not (−0.27 vs −0.14) | `results/gene_alu{,_host_opp}_shift_null.tsv`, `logs/18_*` |
| Alu's own transcription (anti-host channels) | Antisense Alu against the host (`anti_same`): too few genes for a lineage call, and no signal (median +0.20 K562, −0.18 T47D; rotation null p 0.33–0.69, T47D AluS p 0.013). Sense Alu inverted against the host (`anti_opp`): strongly cytoplasmic in K562 (median −1.27; AluS −2.2, AluY −3.1 in the rotation test, z −15 / −5.6), absent in T47D (−0.10, p 0.13–0.26). This fits the K562-specific cytoplasmic young-Alu RNA below | `results/gene_alu_anti_*` |
| Intergenic copies vs matched non-repeat windows | Windows: +4.8 to +6.0 log2 chromatin. Sense Alu −4.0 (K562), −1.8 (T47D); antisense Alu −1.3 / −2.1; sense SVA −5.8 / −3.5; sense L1 +1.7 / +1.1; antisense L1 n.s. Same signs in MCF7. Alu and SVA RNA away from genes is far less chromatin-bound than comparable non-repeat RNA (same unique-read caveat as above). K = 100 sets floors p at 0.0099, so subfamily-level BH needs a larger `K` | `results/*intergenic_ref.tsv` |
| Alu subfamilies | The age order AluJ > AluS > AluY holds in every channel and line, including the pre-mRNA control, so it is not by itself evidence about Alu transcripts | same |
| Is cytoplasmic young-Alu RNA its own transcript? | Ends at the first downstream T-run (Pol III-like), also inside same-strand host introns once exon-edge copies are excluded, but starts upstream; Pol III vs Pol II undecided | `results/boundary_test.tsv` |
| Host-gene functions | After expression + length matching, run over all 47 Hallmark sets with BH across them, TGF-β signalling is the top set in K562 (−1.17, padj 0.028; driven by ~6 genes: TJP1, SPTBN1, WWTR1, BMPR2, BCAR3, TRIM33). It does not replicate in T47D (p 0.59, whose top set is E2F targets, padj 0.024). Treat it as a K562 observation. The earlier OXPHOS hit was exon-edge mRNA reads in the intron baseline | `results/*gene_alu_matched_sets.tsv` |
| L1 host-gene functions | Intronic L1 RNA ~1.8x more retained than its clean introns (median +0.84), similar in every lineage (+0.3 to +0.6); nothing passes BH after matching (TNF-α/NF-κB −0.74, padj 0.20; TGF-β −0.71, p 0.02); no lineage has a pathway theme | `results/gene_l1_matched_sets.tsv` |
| Robustness | **Fractionation:** MALAT1/NEAT1 are 85–600x depleted from cytoplasm in every line, but K562 cytoplasm has ~6x more of them than T47D/MCF7 (leak index 0.012 vs 0.002), and T47D/MCF7 chromatin has 2x more chrM mRNA (0.30 vs 0.14). Fractionation differs between lines, so cross-line levels are confounded. **Read length:** mapped length is 198.5 nt in both fractions, and cutting every read to 50 nt leaves every per-gene and rotation result with the same sign and within 0.3 (per-gene medians within 0.06). **Strand bleed:** 0.1% (NEB) and 4–9% (Takara), so it can't explain NEB's higher antisense share. NEB antisense is 2^7–2^10 above what bleed would make, and 60–90% of it sits on copies with no sense read. In Takara chromatin, same-strand intronic antisense is close to the bleed expectation (L1 +0.09 to +0.65 log2, Alu +0.67 to +1.5), so Takara antisense inside introns is substantially bleed. Intergenic antisense is 4–13x above bleed | `results/fraction_qc*.tsv`, `results/strandedness.tsv`, `results/antisense_artefact.tsv`, `results/*_len50_*` |
| Does it replicate in T47D and MCF7? | L1 yes in both: retained everywhere (median +5.7 / +5.6), same-strand intronic L1 +2.75 / +2.61 above host introns. The Alu age order (AluJ > AluS > AluY) holds in both, but the level of sense Alu retention doesn't: intergenic −0.65 (K562), +0.38 (MCF7), +3.0 (T47D); same-strand intron Δ −1.67, −0.32, +0.29. The AluY T-run end (cytoplasm DN2/DN1) is sharp in K562 (0.05–0.28), weak in T47D (0.39–0.96), and in MCF7 sharp only at opposite-strand intronic copies (0.09; 0.43–0.48 elsewhere). T47D loses TGF-β (p 0.59; top set E2F targets, padj 0.007); MCF7 is 1 + 1, so point estimates only and no host-gene test. Per-gene point estimate (K562 / T47D / MCF7): Alu −0.60 / −0.32 / −0.44, L1 +0.65 / +0.49 / +0.52. Authors' tables: genes r 0.97, L1 retention ρ 0.97 in both | `results/T47D/`, `results/MCF7/`, `results/line_comparison_gene_scores.tsv` |
| Is the cytoplasmic young-Alu RNA 7SL or BC200? | No. ≤ 0.02% of sense AluY reads align better to 7SL and ≤ 0.31% to BC200 in every line, and 7SL is about 4–8x *higher* in T47D/MCF7 cytoplasm than K562. Sense AluY in cytoplasm: K562 1,268–1,416, MCF7 656, T47D 172–177 per M mapped, the reverse of the order on sense Alu retention (a correlation; cause not tested). A few hot loci do **not** explain it: without the 28 copies in any library's cytoplasmic top 10, unique AluY is still 625–694 (K562), 213 (MCF7), 70 (T47D) per M, so K562/T47D goes from ~7x to ~9x. Some loci are line-specific: TE500545 / TE139745 have 334–407 / 196–227 unique fragments in K562 chromatin and ≤ 2 in the other lines' chromatin (TE500545 has 18 in MCF7 cytoplasm) | `results/7sl_check_*.tsv` |

## Decisions that will bite if forgotten

**Retention calls come from the gene normalisation.** Cytoplasm carries ~20x fewer TE
fragments per mapped fragment than chromatin. TE-only size factors (`06`, `07`,
`norm == te` in `11`) erase that and put host introns at +0.8; gene median-of-ratios
factors put them at +4.1. No spike-ins, so
"cytoplasmic" means relative to mRNA.

**Context before family.** Sense Alus in 3′UTRs leave with mRNA; intronic TEs stay with
pre-mRNA. Pooled retention largely restates exon vs intron. `11` fits each context
separately with FIXED size factors (re-estimating per subset would make each subset
compositional) and reports `delta_vs_intron` for intronic TEs.

**The counting unit is the subfamily, not the copy.** STAR keeps one alignment per
multi-mapper, chosen at random, so per-copy counts are a random partition of the
subfamily total. Copies are used only as a support filter, a context label, the
full-length L1 subset, through their unique flanks (`16`), or with uniquely mapped
reads only (`17`).

**Count fragments.** featureCounts >= 2.0.2 needs `--countReadPairs` beside `-p`, or
each mate is counted. The first run had this bug.

**Takara R2 carries 3 template-switch bases** (`GGG` in ~50% of reads). Under the
authors' `--alignEndsType EndToEnd` they cannot be soft-clipped, so `01_trim.sh` clips
them (`CLIP_R2_<sample>` to override). Adapter trimming is mandatory for the same reason.

**Orientation comes from two SAF/GTF files** (TE strand as annotated vs flipped), counted
with the same `-s` / `--stranded`. Never flip `-s` to get antisense.

**Strandedness is checked per library** (`04`), from four housekeeping genes (two per
strand); the GEO `-s 2` note is SuperSeries boilerplate.

**No GTF in STAR `genomeGenerate`**: annotated junctions bias alignment away from the
intronic and intergenic reads being measured.

**The intron baseline masks rDNA and the exons of all gene types, widened by 300 bp**
(`EXON_MARGIN`, in `08` and `17`). Unmasked, rRNA in lncRNA "introns" was ~75% of
cytoplasmic intronic fragments; without the margin, mature-mRNA reads at exon edges were
most of the rest (cytoplasmic intron fragments fell 73% with it, and the host-intron
baseline rose from +2.5 to +4.1). Intronic TE copies within the margin of any exon are
their own context, `exon_flank_{same,opp}`, so `intron_*` TEs and the baseline are
cleaned the same way.

**Host-gene tests control expression and gene length** (`19`). Without the exon margin the
per-gene score tracked cytoplasmic expression (ρ +0.62); with it, expression is ~0 but
long genes still score differently (Alu ρ −0.21, L1 +0.19), so only matched results count.

**Sense and antisense are separate DESeq2 models**; their baselines differ.

**`06` produces no p-values.** Quote DESeq2 `padj`.

**Two quantification arms.** Subfamilies whose log2FC moves by >1 between random
placement and EM (`results/crosscheck_arms.tsv`) are quantification-sensitive.

## Open issues

- NEB chromatin is 60% antisense vs 36% for Takara chromatin. Strand bleed is ruled out
  (0.1% vs 4–9%; `26`); the cause is still unexplained.
- The anti-host intron baseline (`intron_anti`) is unexpectedly cytoplasmic in every line
  (+0.8 to +1.3 log2 against +4.1 to +4.3 for host-strand introns), more than strand bleed
  can make. Find out what it is before quoting any pooled anti-host delta.
- `23` finds 0 fragments for RN7SK (multi-copy, unique counting); the 7SK marker is
  uninformative.
- Clipping Takara R2 raised unique mapping but not the "too short" rate.
- Cytoplasmic young-Alu RNA: Pol III with upstream starts, or Pol II ending at an Alu
  polyadenylation signal? Next test: read 3′-end positions vs TTTT vs AATAAA, and
  poly(A)-tailed reads among the unmapped. The BAMs hold no unmapped reads; the trimmed
  FASTQs are in `work/fastq_trimmed` after `run_all.sh`.
- Cytoplasmic AluY RNA (K562 > MCF7 > T47D) runs opposite to sense Alu retention. The
  K562 excess is spread over many copies (it survives removing the top loci), while
  chromatin AluY levels overlap. Transcription, export, RNA stability and fractionation
  differences are not separated.
- T47D and MCF7 cytoplasm multi-map far less than K562 cytoplasm (23–25% vs 37–44%); not 7SL,
  rRNA content not measured.
- `export LC_ALL=C` before any `awk` over these TSVs.
