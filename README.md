# Chromatin retention of L1 / Alu / SVA RNA in K562 (GSE296212, hg38)

Re-quantification of the GSE296212 chromatin and cytoplasmic RNA-seq from raw reads, to
ask whether TE RNA stays on chromatin or is exported — for **Alu and SVA** as well as L1.

> **Status (2026-12-05): final.** Every table in `results/` comes from one full rerun from SRA (2026-12-04/05) that carries all the fixes of the 2026-12-04 methods review. Four primary claims and their acceptance rules were written down before that rerun; their verdicts are under "Primary claims". Everything else is exploratory. The earlier external write-up predates the review and is superseded.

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

Sample metadata lives in `config/runs.tsv`. 17.3 GB of SRA; after the final rerun `work/` holds
53 GB of raw FASTQ, 59 GB trimmed and 23 GB of the 50-nt arm (all re-creatable by `00`/`01`/`25`,
needed only to realign); the STAR index needs ~32 GB RAM. The cytoplasm libraries are ~35% rRNA.

```
retention = log2( chromatin_takara / cytoplasm_takara )
```

chrRNA alone has no denominator ("Alu is abundant in chromatin RNA" mostly restates Alu
copy number); the Takara cytoplasm pair supplies it. NEB has no cytoplasm partner, so it
cannot replicate a retention result.

## Environment

`deps_chrrna/` is a self-contained pixi project; nothing else needs to be installed.

```bash
cd deps_chrrna && pixi install --frozen && pixi install --frozen -e em && cd ..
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
| `REF_DIR` | `data/ref` | references fetched by `00_refs.sh`, checked against `config/expected_md5.tsv` |
| `GTF` | `$REF_DIR/gencode.v47.primary_assembly.annotation.gtf.gz` | GENCODE 47 (md5 from the GENCODE `MD5SUMS`) |
| `GENOME_FA` | `$REF_DIR/GRCh38.primary_assembly.genome.fa` | GRCh38 primary, GENCODE 47 |
| `TE_GTF` | `$REF_DIR/hg38_L1_Alu_SVA_canonical.gtf` | built from UCSC `rmsk` by `rmsk_to_canonical_gtf.sh` |
| `STAR_INDEX` | `data/star_index` | |
| `GEO_DIR` | `data/geo_tables` | authors' tables, listed in `config/geo_tables.tsv` |
| `DATA_DIR` | `data` | SAFs, contexts and other derived annotations |
| `WORK` | `work` | FASTQ, BAMs, counts, caches |
| `TMPDIR` | `$WORK/tmp` | kept off a small system `/tmp` |
| `RUNS` | `config/runs.tsv` | sample sheet read by `03`/`05` (`27` passes its simulated libraries) |

`config/runs.tsv` carries a `kit` column (NEB / Takara); `01` (the Takara trims) and
`07` (coldata) read it instead of matching sample names. `config/fastq_md5.tsv` holds
the md5 of every FASTQ that `00_fetch.sh` produced, and `00_fetch.sh` checks the read
count of each pair against the SRA spot count.

## Layout

```
chrrna/
├── config/             runs.tsv (sample sheet), geo_tables.tsv, expected_md5.tsv, fastq_md5.tsv
├── src/                the pipeline, 00–29 + make_saf.py; run_all.sh; paths.sh/.py
├── deps_chrrna/        pixi environment (pixi.toml, pixi.lock)
├── data/               ref/ (00_refs.sh), star_index/, TE and GENCODE-derived annotations, geo_tables/
├── work/               intermediates: fastq_trimmed/, bam/, bam_multi/, bam_len50/, counts*/, gene_*counts/, caches
├── results/            final tables (K562 at top level, results/T47D/, results/MCF7/); em/ and cap100/ are the arm comparisons
└── logs/               step logs, run_all_final.log (the rerun behind results/), versions.txt
```

`data/`, `work/` and `logs/` are git-ignored. Every script resolves its default paths
from the project root, so steps run from any directory with no arguments; arguments
override the defaults.

## Pipeline

**Stamps, not skip-if-exists.** Each step writes its output as `.part`, moves it into
place, and writes `<output>.stamp`: a hash of the script's md5, its parameters, and
the size and mtime of its inputs (`fingerprint`, `stamp_ok`, `stamp_write` in
`src/paths.sh`; `paths.fingerprint` in Python). A step is skipped only when the stamp
matches, so `run_all.sh` is also the resume command, and a changed script, parameter
or upstream file redoes exactly what depends on it. BAMs pass `samtools quickcheck`,
FASTQs `gzip -t`. STAR runs with `--runRNGseed 777`. `logs/versions.txt` records the
tool versions of every run.

**Cell lines.** Fetch, trim, align and count steps cover every row of `runs.tsv`.
The analysis steps (`06`, `07`, `10`, `11`, `14`–`19`, `22`, `24`, `27`, `28`) work on
one cell line at a time, chosen by `CELL` (default `K562`). They write to `results/`
for K562 and to `results/<CELL>/` otherwise. MCF7 has one library per fraction: `06`,
`07` and `11` then give point estimates (no lfcSE, p or padj, NA up/down counts), and
`18`/`19`/`22` skip, because the per-gene model is saturated at 1 + 1.

```bash
# references (GENCODE 47 + md5, UCSC rmsk -> TE GTF, GEO tables), SAFs, contexts
bash   src/00_refs.sh                                      # -> data/ref/, data/geo_tables/
python src/make_saf.py                                     # -> data/te_{sense,antisense}.saf, te_copy_key.tsv
python src/08_context.py                                   # -> data/te_context.tsv, clean intron baselines

# primary arm (authors' alignment settings)
bash   src/00_fetch.sh                                     # -> work/fastq (spot-count check, md5s)
bash   src/01_trim.sh                                      # -> work/fastq_trimmed (adapters; Takara: 3 nt off R2, NNN before the R1 adapter)
bash   src/02_star_index.sh                                # -> data/star_index
bash   src/03_align.sh                                     # -> work/bam
bash   src/04_strandedness.sh                              # -> results/strandedness.tsv; run_all stops unless every library is -s 2
bash   src/05_count.sh                                     # -> work/counts (random placement, -M), work/counts_unique (NH==1); -O --fraction
python src/06_enrich_chrrna.py                             # -> results/subfamily_counts.tsv, chromatin_retention.tsv (log2_rel_TE)
Rscript src/07_deseq2.R                                    # TE-only normalisation: a ranking, not retention calls

# genomic context + gene-based normalisation
bash   src/09_gene_count.sh                                # -> work/gene_counts (genes; clean intron baselines, unique + multi)
python src/10_context.py
Rscript src/11_context_deseq2.R                            # -> results/chromatin_retention_context*.tsv
python src/10_context.py work/counts_unique work/gene_counts results/unique
Rscript src/11_context_deseq2.R results/unique             # unique arm: where context statements are read

# EM arm (TEtranscripts over all alignments) and the like-for-like cap100 arm
bash   src/12_align_multi.sh                               # -> work/bam_multi (up to 100 loci per read)
bash   src/13_em_count.sh                                  # -> work/counts_em (one TEcount run per sample, both orientations), work/counts_cap100
python src/14_em_matrix.py                                 # -> results/em/
Rscript src/07_deseq2.R results/em
python src/06_enrich_chrrna.py work/counts_cap100 results/cap100; Rscript src/07_deseq2.R results/cap100

# cross-checks: authors' GEO tables, random vs cap100 vs EM, NEB vs Takara
python src/15_crosscheck.py

# Alu boundary test (fragment midpoints and junction-spanning fragments)
python src/16_boundary.py                                  # -> results/boundary_test.tsv

# host-gene test: intronic TE RNA vs the gene's own introns (unique fragments)
python src/17_gene_alu.py                                  # -> results/gene_alu_counts.tsv
Rscript src/18_gene_alu_gsea.R                             # per-gene score (shrunk), GSEA on score_shrunk
Rscript src/19_gene_alu_matched.R                          # stratified matched-set null over all Hallmark sets
python src/22_gene_shift.py                                # position control: footprint rotated within its gene
SCRAMBLE=1 python src/22_gene_shift.py                     # control of the control: should give excess ~0
FAMILY=L1 python src/17_gene_alu.py                        # same for intronic L1, + per-lineage counts
Rscript src/18_gene_alu_gsea.R results L1                  # -> results/gene_l1_*
Rscript src/19_gene_alu_matched.R results L1
FAMILY=L1 python src/22_gene_shift.py

# 7SL / BC200 check of the cytoplasmic young-Alu signal (all cell lines at once)
python src/20_7sl_check.py                                 # -> results/7sl_check_*.tsv

# per-gene TE-vs-intron point estimate, the same way for every line (needs 17 run for each)
python src/21_line_comparison.py                           # -> results/line_comparison_gene_scores.tsv

# robustness checks and diagnostics (see "Robustness checks" below)
python src/23_fraction_qc.py                               # -> results/fraction_qc{,_lines}.tsv
python src/24_intergenic_ref.py                            # -> results/intergenic_ref.tsv
CHANNEL=anti_same python src/17_gene_alu.py                # also anti_opp, host_opp; then 18 and 22
LEN=50 bash src/25_len_equalise.sh                         # -> work/bam_len50 (K562, T47D Takara)
ARM=len50 python src/17_gene_alu.py work/bam_len50         # then 18, and 22 work/bam_len50
python src/26_antisense_artefact.py                        # -> results/antisense_artefact.tsv
python src/27_mismap_sim.py                                # -> results/mismap_sim.tsv (K562, T47D)
python src/28_anti_baseline_diag.py                        # -> results/anti_baseline_diag{,_top}.tsv
python src/29_primary_claims.py                            # -> results/primary_claims.tsv
```

`run_all.sh` runs all of these (`CHANNELS`, `LEN`, `LEN_CELLS` choose the extras).

## Robustness checks

Each check asks whether a confound could produce a main result by itself.

1. **Fractionation quality (`23`).** Every retention number is a chromatin/cytoplasm ratio,
   so it is only as good as the fractionation. Leakage is read from the gene counts:
   MALAT1/NEAT1, snRNAs and 7SK in cytoplasm; chrM mRNA in chromatin; the intronic share in
   cytoplasm. `fraction_qc_lines.tsv` gives the two leak indices per line
   (`nuclear_lnc_in_cyto`, `mt_mRNA_in_chr`), plus each library's STAR read-length and
   too-short statistics. Compare them before comparing retention levels across lines.
2. **A reference for intergenic copies (`24`).** Intergenic copies have no host introns. `24`
   compares them with matched non-repeat intergenic windows: same length, same chromosome,
   same decile of distance to the nearest gene, outside every padded gene body, every
   RepeatMasker repeat and every assembly gap. Window starts are drawn uniformly over allowed
   bp; 1000 window sets. Counts are compact unique fragments (both mates MAPQ 255, proper
   pair, neither mate spliced, |TLEN| ≤ 1 kb) placed at their midpoint. `excess` > 0 means
   more chromatin-bound than matched non-repeat intergenic RNA; `excess_rep<k>` is the same
   from one replicate pair.
3. **All four intronic read channels (`17`/`18`/`22`, `CHANNEL`).**

   | channel | copies | reads | baseline |
   |---|---|---|---|
   | `host_same` (default) | intron_same | with host (TE sense) | host-strand introns |
   | `anti_same` | intron_same | against host (TE antisense) | anti-host introns, opposite-strand gene bodies removed |
   | `anti_opp` | intron_opp | against host (TE sense) | as above |
   | `host_opp` | intron_opp | with host (TE antisense) | host-strand introns |

   `host_opp` is the pre-mRNA control: host pre-mRNA running through an inverted footprint,
   which should score about 0. The `anti_*` channels are where a copy's own transcription
   shows up. Outputs are `gene_<fam>_<channel>_*`.
4. **Read length (`25`, `ARM=len50`).** A TE read stays unique only if it is long enough. `25`
   cuts every mate of the K562 and T47D Takara libraries to exactly 50 nt, realigns with the
   same settings, and reruns `17`/`18`/`22` (`gene_<fam>_len50_*`).
5. **Antisense as a library artefact (`26`).** Strand bleed-through and template switching
   create antisense reads in proportion to sense reads at the same copy. `26` simulates the
   artefact: each copy's sense count gets a gamma-Poisson posterior, is thinned at the
   library's bleed rate f from `04`, and the simulated antisense, its quartile profile and its
   zero-sense share are compared with the observed ones (`log2_excess` = log2 observed /
   simulated). Same-strand intronic copies whose antisense strand lies in another gene body
   are dropped. Read it for intergenic and `intron_same` copies; for `intron_opp`, antisense
   *is* host pre-mRNA.
6. **mRNA mismapping (`27`).** Fragments are simulated (2 × 100 nt, the library's fragment
   length distribution, read 1 antisense, 0.2% errors) from the TE-containing exonic segments
   of canonical transcripts, weighted by gene counts, aligned and counted with `03`/`05`
   exactly like the real libraries. `mis_frac` is the share of a channel's observed unique
   cytoplasmic TE fragments that misplaced mRNA could account for.
7. **What is in the baselines (`28`).** Every fragment featureCounts assigns to the clean
   intron baseline gets one exclusive class (multimapper, spliced, exon, rmsk class, clean),
   plus the top 20 features.
8. **Scramble control (`22`, `SCRAMBLE=1`).** The footprints are rotated once before the test,
   so the "observed" set is itself a null draw. The excess must be about 0 with a CI covering 0.

## Primary claims and acceptance rules (fixed before the final rerun)

Written 2026-12-04, **before** the rerun that carries the methods fixes, and
applied mechanically by `src/29_primary_claims.py` (`results/primary_claims.tsv`).
Anything not in this table is exploratory. Changing a rule means editing this table
first, with the reason, and never after seeing the verdict it would change. Lines
here are K562 and T47D, the two with 2 + 2 Takara libraries.

| # | Claim | Statistic | Accepted if (in **both** K562 and T47D) |
|---|---|---|---|
| C1 | Intronic **L1** sense RNA is more chromatin-retained than its own host's introns, beyond position | `22`: excess(host_same) − excess(host_opp), MH log2 OR over rotated footprints; CI from the two gene-bootstrap intervals | contrast CI excludes 0 with one sign in both lines; `excess_rep1` and `excess_rep2` agree in sign; mismapping floor (`27`, intron_same sense, cytoplasm) < 10% |
| C2 | Same for **Alu** | same | same |
| C3 | Intergenic L1 / Alu / SVA sense RNA differs from matched non-repeat intergenic RNA | `24`: family excess | family padj < 0.05; both replicate excesses share the sign; same sign in both lines; mismapping floor (`27`, intergenic sense, cytoplasm) < 10% |
| C4 | Intergenic antisense TE RNA exceeds library artefact | `26`: log2(observed / simulated artefact antisense) | > 1 (more than 2x) in every K562 NEB library and every Takara chromatin library of K562 and T47D |

**Control gate (C1, C2).** The `host_opp` channel (TE copies inverted against the host,
read on the host strand) is host pre-mRNA running through a TE footprint and has no
reason to differ from the host's introns. If, in either line, its `22` excess is
outside ±0.2 with a CI excluding 0, or its `18` per-gene median is outside ±0.2,
no claim is made about that family. The verdict is then "no claim (host_opp control
fails)", not "rejected".

The `22` bootstrap and the `24` window sets measure position and sampling variance
over fixed reads. Two replicate pairs per line are the only biological replication, so
the replicate sign rule carries the biological weight. A missing input gives "not
evaluable".

### Verdicts (final rerun, 2026-12-05)

| # | Family | Verdict | Evidence (K562; T47D) |
|---|---|---|---|
| C1 | L1 | **no claim**: host_opp control fails | contrast +0.69 [+0.60, +0.78]; +0.39 [+0.27, +0.51], both replicates positive, mismapping 0%. But host_opp excess is +0.24 [+0.18, +0.29] and +0.39 [+0.32, +0.47] |
| C2 | Alu | **no claim**: host_opp control fails | contrast −1.08 [−1.20, −0.96]; −0.39 [−0.48, −0.31], mismapping 0%. host_opp excess −0.26 and −0.36, per-gene median −0.42 and −0.67 |
| C3 | L1 | **rejected** (mismapping) | excess +1.22 (padj 0.021); +0.60 (padj 0.003), replicates agree; but the mismapping floor is 12.3% and 13.1%, above 10% |
| C3 | Alu | **accepted** | excess −4.49; −1.76 (padj 0.003 both), replicates agree, mismapping 1.1% and 9.5% |
| C3 | SVA | **accepted** | excess −6.27; −4.04 (padj 0.003 both), replicates agree, mismapping 2.9% and 6.7% |
| C4 | L1 | **accepted** | log2 excess NEB +9.5/+10.3; Takara chromatin K562 +3.0/+3.0, T47D +2.2/+2.2 |
| C4 | Alu | **accepted** | NEB +10.2/+10.7; K562 +3.7/+3.7; T47D +3.0/+2.7 |
| C4 | SVA | **accepted** | NEB +10.6/+10.6; K562 +5.4/+5.5; T47D +4.0/+3.9 |

What the accepted claims say, and do not say:

- **C3 Alu and SVA** are *negative*. Sense RNA from intergenic Alu and SVA copies is far
  more cytoplasmic, relative to chromatin, than non-repeat RNA from matched intergenic
  windows. Two explanations the checks rule out: mRNA mismapping (`27`: 1–10%) and 7SL or BC200
  reads (`20`: ≤ 0.02% and ≤ 0.28% of sense AluY reads align better to them). Not
  separated: an independent cytoplasmic Alu/SVA RNA, export or stability differences, and
  unannotated transcripts. The effect is 3–8x larger in K562 than in T47D (see
  fractionation below).
- **C4** says the antisense-strand reads at intergenic copies are real RNA and not library
  artefact. It does not say that TE copies drive antisense transcription. At an intergenic
  copy nothing fixes the direction of transcription, and in NEB chromatin intergenic
  antisense is about as abundant as sense (Alu 167k vs 115k, L1 299k vs 325k fragments).
- **C1/C2.** The host_opp control is not 0 even with clean baselines and compact fragments.
  Footprints inverted against the host differ from the host's introns by +0.2 to +0.4 (L1)
  and −0.26 to −0.36 (Alu) in the rotation test. So these footprints, or how they are counted,
  carry a bias of that size, and the rules allow no claim about intronic retention for either family.
  Descriptively, the host_same excess is well beyond its control in both lines, with the same
  sign in every replicate and lineage (below).

### How "reproduced" and "no claim for L1" fit together

The two statements answer different questions against different references.

1. **Reproduction: do the same reads give the same numbers?** Yes. Reprocessed
   independently from the raw reads, the authors' deposited measurements come out the same:
   genes r ≈ 0.97, full-length L1 abundance ρ 0.95–0.99, L1 chromatin/cytoplasm ratios
   ρ 0.94–0.96. This checks the data and the processing, not any interpretation.
2. **Is L1 RNA on chromatin rather than in the cytoplasm, relative to mRNA?** Yes, by about
   2^5.5 ≈ 45x, in every genomic context and in all three lines. This is the level of
   comparison the deposited data speak to, and nothing here contradicts it.
3. **Is L1 RNA retained beyond a much harder reference?** This is what C1 and C3 test. C1
   compares intronic L1 with the introns of its own host gene, which are nascent,
   chromatin-bound RNA themselves. C3 compares intergenic L1 with non-repeat RNA from matched
   intergenic windows. The question is whether L1 is special beyond being nascent
   transcription, and the acceptance rules were deliberately strict.

Why C1 and C3 fail for L1, and in which direction:

| Claim | L1 signal (K562 / T47D) | Why it fails |
|---|---|---|
| C1 | above its host's introns by +0.93 / +0.78 (rotation-test excess), positive in both replicates and every lineage | the host_opp control, which should be 0, is +0.24 / +0.39. The method may carry a bias of that size, so the gate allows no claim |
| C3 | above matched windows by +1.22 / +0.60, padj < 0.05, replicates agree | up to 12.3% / 13.1% of the cytoplasmic intergenic L1 fragments could be mRNA mismapped onto L1 copies, just above the 10% limit |

In both cases the L1 effect points the expected way and is larger than the problem that
sinks it. The C1 excess is roughly 2–4x the control's offset (contrast +0.69 / +0.39, CI
excluding 0). For C3, mismapped mRNA fragments are cytoplasmic, so removing them would make
intergenic L1 look *more* chromatin-bound, not less. The rules were not written with
direction in mind, and changing them after seeing the verdicts would defeat their purpose,
so the formal verdicts stay "no claim" and "rejected".

In short: the deposited measurements reproduce, and L1 RNA is strongly chromatin-associated.
The stronger statement, that L1 RNA is retained beyond ordinary nascent RNA, is supported
in direction by every test but does not clear the pre-specified bars, so this dataset
cannot establish it. The paper's central claim, that L1 transcription organises chromatin
architecture, rests on other assays and is not tested here.

## Results in brief

Only C3 (Alu, SVA) and C4 are claims. Everything below is descriptive or exploratory, and
is quoted with that label.

| Question | Answer | Output |
|---|---|---|
| Does the pipeline reproduce the authors? | Genes r 0.97 (0.966–0.973) in every library; full-length L1 abundance ρ 0.95–0.99; L1 retention ρ 0.94–0.96 | `results/*crosscheck_summary.tsv` |
| Is the rerun reproducible? | With a different thread count, unique-arm counts are identical. Random-arm subfamily totals move by a median of 0.15% (max 2.6%), because multimapper placement depends on THREADS even with `--runRNGseed 777`. Use THREADS=24 to reproduce the random arm exactly (see Verification) | — |
| L1 retention (descriptive) | Chromatin-retained in every context (gene-normalised family median +5.5 K562, +5.9 T47D, +5.7 MCF7, unique arm). Inside genes it is above its own host's clean introns: pooled `delta_vs_intron` +1.22 (K562), +0.93 (T47D), +1.03 (MCF7) for host-strand copies. In the rotation test the host_same excess is +0.93 (K562) and +0.78 (T47D), positive in both replicates and in every lineage (+0.7 to +1.35). Not a claim: the host_opp control is +0.24 / +0.39 (C1). Intergenic L1 is above matched windows (+1.22 / +0.60), but 12–13% of it could be mismapped mRNA (C3 rejected) | `results/gene_l1_*`, `results/intergenic_ref.tsv` |
| Alu retention (descriptive) | Sense intronic Alu RNA is *less* chromatin-retained than its host's clean introns: `delta_vs_intron` −2.73 (K562), −1.49 (T47D), −1.75 (MCF7); rotation-test excess −1.35 / −0.75. Age order AluY < AluS < AluJ in every channel and line, including the control. Not a claim: the control channel is −0.26 / −0.36 (C2) | `results/gene_alu_*`, `results/unique/chromatin_retention_context_summary.tsv` |
| Pooled context deltas after the baseline rebuild | The host-strand clean intron baseline sits at +5.4 (K562) and +6.1 (T47D). The anti-host baseline, previously +0.8, sits at +4.2 / +5.6 once repeats, exons of every biotype and opposite-strand genes are masked and repeat-touching fragments are excluded (`28`: 91% of chromatin and 88% of cytoplasm baseline fragments are clean). The old positive antisense deltas (+2.8 Alu, +4.4 L1) were the dirty baseline. Now antisense intronic Alu is −0.6 and L1 +1.0 | `results/unique/chromatin_retention_context_summary.tsv`, `results/anti_baseline_diag*.tsv` |
| Alu's own transcription (anti-host channels, exploratory) | Antisense Alu against the host (`anti_same`): 144–151 genes, excess −0.25 [−0.63, +0.10] (K562) and −0.62 [−1.31, +0.01] (T47D), no signal. Sense Alu inverted against the host (`anti_opp`): strongly cytoplasmic in K562 (−3.52; AluS −3.78), weaker in T47D (−0.83) | `results/*gene_alu_anti_*` |
| Intergenic copies vs matched windows | C3: Alu and SVA sense accepted (negative); L1 sense rejected on mismapping. Antisense: Alu −0.97 / −0.82, SVA −2.7 / −1.1, L1 +0.1 / +0.1 (not claims) | `results/*intergenic_ref.tsv` |
| Antisense beyond artefact | C4 accepted for L1, Alu and SVA at intergenic copies. Inside host introns (`intron_same`), Takara antisense is at the simulated bleed level (Alu −0.36 to +0.62, L1 −1.28 to −0.24 log2). So Takara intronic antisense is bleed, and the simulation slightly overpredicts it for L1. NEB intronic antisense is 2^4.2–2^4.9 above its (0.1%) bleed | `results/antisense_artefact.tsv` |
| Is cytoplasmic young-Alu RNA its own transcript? (exploratory) | In NEB chromatin, J5/J3 ≈ 0.5 in every context, including host-transcribed `intron_same` copies. That is an end-coverage property of the library, not of Alu. In cytoplasm, few AluS/AluY fragments span the 3′ junction into the downstream flank (JT/J3 0.08–0.5 in every context), consistent with RNA ending at the Alu 3′ end. Pol III vs Pol II undecided | `results/*boundary_test.tsv` |
| Host-gene functions (exploratory) | Matched-set null over all 47–50 Hallmark sets (stratified on chromosome, cytoplasmic expression, length and Alu/L1 depth). No set passes BH for Alu in K562 (minimum padj 0.17) or T47D (0.15). The earlier K562 TGF-β Alu hit is gone (diff −0.35, p 0.10). For L1, T47D TGF-β (−0.87, padj 0.009) and TNF-α/NF-κB (padj 0.03) pass; in K562 they do not (TNF-α padj 0.052, TGF-β p 0.024, padj 0.17) | `results/*gene_*_matched_sets.tsv` |
| Fractionation (QC) | MALAT1/NEAT1 are 84x (K562) to 470–630x (T47D, MCF7) depleted from cytoplasm. K562 cytoplasm has ~6x more of them (leak index 0.012 vs 0.002), and T47D/MCF7 chromatin has 2x more chrM mRNA (0.29–0.30 vs 0.14). Cross-line levels are confounded by fractionation | `results/fraction_qc*.tsv` |
| Read length | Mapped length is 198 nt in both fractions. At 50 nt, every rotation-test excess and per-gene median keeps its sign and moves by ≤ 0.28 (largest: T47D Alu median −0.93 → −0.65) | `results/*_len50_*` |
| Quantification arms | Random placement and one-random-alignment-of-≤100 (cap100) agree (log2FC r 0.999 sense, 0.990 antisense), so the EM arm's lower multimapper cap does not matter. cap100 vs EM: r 0.94 / 0.82, with 21 sense and 18 antisense subfamilies moving by > 1. Those are quantification-sensitive | `results/crosscheck_arms*.tsv`, `results/crosscheck_summary.tsv` |
| Is the cytoplasmic young-Alu RNA 7SL or BC200? | No. ≤ 0.02% of sense AluY reads align better to 7SL, and ≤ 0.28% to BC200, in every line. Unique AluY fragments in cytoplasm: K562 823–912, MCF7 334, T47D 122–125 per M mapped. A few hot loci do not explain it: without the 28 top copies they are 626–693, 212 and 70 | `results/7sl_check_*.tsv` |
| Per-gene point estimate across lines (exploratory) | Pooled TE/intron log2 ratio (`21`, no pseudocount), K562 / T47D / MCF7: Alu −2.41 / −1.73 / −1.73, L1 +1.14 / +0.67 / +0.92. 30–45% of genes have zero cytoplasmic TE fragments (infinite per-gene MLE), so the medians are not used | `results/line_comparison_gene_scores.tsv` |

### Verification of the final rerun

- **Logs.** Every step in `logs/run_all_final.log` ran to the end with no error. The only
  warnings are fgsea's (some pathways with unbalanced statistics get NA p-values).
- **Scramble.** `22` with one pre-rotation gives an excess of +0.03 [−0.02, +0.07] (K562 Alu),
  +0.06 [−0.01, +0.13] (K562 L1), −0.01 [−0.06, +0.05] (T47D Alu) and +0.03 [−0.06, +0.12]
  (T47D L1). All four CIs cover 0.
- **Strand gate.** All twelve libraries are `-s 2`. Bleed is 0.08–0.12% (NEB) and 4.3–8.6% (Takara).
- **Determinism.** K562_cyto_Takara_rep2 was realigned and recounted with THREADS=12, against 24 in the run.
  - STAR mapping statistics are identical.
  - The unique-arm counts are identical at every one of 2,224,106 copies in both orientations.
  - In the random arm, library totals agree to 0.003%, but per-subfamily totals (≥ 100 fragments) differ by a median of
    0.13–0.15% and at most 2.6%. Even with a fixed `--runRNGseed`, STAR's multimapper choice depends on the thread
    count, so this is above the 0.1% target that was set. To reproduce the random arm exactly, use the same THREADS (24).
    Claims rest on unique fragments, which are exact.
- **Changes against the previously committed tables**, on natural keys:
  - The TE count tables move by a few percent per subfamily. That is `-O --fraction`
    (fragments on overlapping TE records were dropped before), the Takara R1 trim and the
    new seed. Gene-normalised family medians move by ≤ 0.66 log2.
  - The pooled `delta_vs_intron` (K562) moves by 0.7 to 3.9 log2 in every intronic row. That is
    the clean baseline: repeats and every exon masked, fragments counted only if
    ≥ 90% inside the baseline, unique-only for the unique arm. The anti-host baseline moved
    from +0.8 to +4.2, which flips the antisense deltas.
  - The per-gene tables (`17`/`18`) lose 20–30% of genes (60–90% in the anti channels),
    because TE and intron counts are now mutually exclusive and come from compact
    fragments. Per-gene scores move by a median 0.7–1.0 log2. Scores are now
    `score_shrunk`, and GSEA ranks on it.
  - The `22` excesses change most in the control channels. host_opp goes from −0.67 / −0.96
    (L1 / Alu, K562) to +0.24 / −0.26, which is the effect of compact fragments and midpoint placement.
  - `24` changes up to 3.7 log2 (same cause, plus length-weighted window draws and the gap mask).
  - `26` now compares against a simulation instead of the analytic expectation (column
    `anti_expect` replaced by `anti_sim`).
  - `16` was rewritten (midpoints and spanning fragments instead of overlap density), so
    its columns are not comparable.

## Decisions that will bite if forgotten

**Retention calls come from the gene normalisation.** Cytoplasm carries ~20x fewer TE
fragments per mapped fragment than chromatin. TE-only size factors (`06`, `07`,
`norm == te` in `11`) erase that; `06`/`07` columns are therefore `log2_rel_TE` (a ranking
relative to TE composition), not retention. Gene median-of-ratios factors put clean host
introns at +5.4 (K562). No spike-ins, so "cytoplasmic" means relative to mRNA.

**Context before family.** Sense Alus in 3′UTRs leave with mRNA; intronic TEs stay with
pre-mRNA. Pooled retention largely restates exon vs intron. `11` fits each context
separately with fixed gene size factors.

**`delta_vs_intron` is an offset model.** `11` fits the TE counts with
`normalizationFactors = sf × baseline / geomean(baseline)`, so the TE log2FC *is* the
delta, with its own SE. One BH family per normalisation, across contexts and orientations.
On the old counts this gave the old row-model delta to within a median 0.003 log2.

**The clean intron baseline (`08`, shared with `17`).** Host-strand and anti-host intron
space minus every RepeatMasker repeat, the exons of every gene type on both strands
± `EXON_MARGIN` (300 bp), rDNA, and (anti-host) opposite-strand gene bodies padded by 2 kb.
`09` counts it with `--fracOverlap 0.9` (`BASE_FRAC`). With 1-bp overlap, half of the
chromatin and three quarters of the cytoplasmic baseline fragments touched a repeat (`28`).
The unique arm counts the baseline without `-M`. Intronic TE copies within the margin
of an exon are their own context, `exon_flank_{same,opp}`.

**Per-gene counts are mutually exclusive.** `17` counts TE and intron features in one
featureCounts run on a combined SAF, without `-O`, so a fragment is TE or intron, never both.

**Compact fragments for anything placed by position.** `22`, `24` and `16` use only
pairs with both mates MAPQ 255, proper, unspliced, and |TLEN| ≤ 1 kb, placed at the
midpoint. POS + TLEN/2 of a spliced mRNA pair lands in the intron, often inside a TE
footprint the fragment never touched. This alone produced the old −1.0 host_opp control.

**Overlapping TE records: `-O --fraction`.** A fragment over k TE features gives each
1/k. Without `-O`, 8–10% (Takara) and 3.6% (NEB) of TE fragments were dropped as
ambiguous, mostly from old fragmented subfamilies.

**Sense and antisense are counted in separate runs.** 3–4% of TE fragments count in both
orientations (one copy's sense overlaps another's antisense). Not corrected; read
per-orientation results with that in mind. The EM arm uses one TEcount run with antisense
copies renamed `<sub>_as`, so it does not double-count.

**Two quantification arms, compared like-for-like.** The EM arm aligns with up to 100
loci per read. `cap100` takes one random alignment per read from the same BAMs and counts
it like the primary arm. random vs cap100 isolates read loss; cap100 vs EM isolates
quantification.

**The counting unit is the subfamily, not the copy.** STAR keeps one random alignment per
multimapper, so per-copy counts in the random arm are a random partition of the subfamily
total. Copies are used per copy only with unique fragments.

**Count fragments.** featureCounts ≥ 2.0.2 needs `--countReadPairs` beside `-p`.

**Takara template-switch bases.** R2 starts with 3 TSO bases (`GGG` in ~50% of reads), and on
short inserts R1 reads through them before the adapter. Under `--alignEndsType EndToEnd`
they cannot be soft-clipped, so `01` cuts 3 nt off R2 and trims R1 with `NNN` + adapter.

**Orientation comes from two SAF/GTF files** (TE strand as annotated vs flipped), counted
with the same `-s`. Never flip `-s` to get antisense.

**Strandedness is checked per library** (`04`), from four housekeeping genes. The GEO `-s 2` note
is SuperSeries boilerplate. `run_all.sh` stops if any library is not `-s 2`.

**No GTF in STAR `genomeGenerate`.** Annotated junctions bias alignment away from the intronic
and intergenic reads being measured.

**Host-gene set tests use a matched-set null** (`19`): random sets of the same size drawn
from strata of chromosome × cytoplasmic expression × length × TE depth, trimmed mean,
B = 10,000. A per-gene control comparison ignores gene–gene correlation.

**Rank on shrunk scores.** `18` ranks GSEA on the normal-prior `lfcShrink` score
(`score_shrunk`), not the depth-driven Wald stat. apeglm is not installed.

## Open issues

- **The host_opp control is not 0** (+0.2 to +0.4 L1, −0.26 to −0.36 Alu), so the intronic
  claims fail their gate. Candidates: copies inverted against the host sit in different
  intron positions or kinds of host than the rotated footprints sample; strand bleed of
  sense TE RNA into the host strand (bleed is 4–9% in Takara); and footprint-specific
  mappability that compact unique fragments do not remove. Until one of these is measured,
  intronic TE-vs-intron numbers stay descriptive.
- NEB chromatin is 60% antisense vs 36% for Takara chromatin. Strand bleed is ruled out
  (0.1% vs 4–9%). At intergenic copies NEB antisense ≈ sense, which fits read-through
  transcription in both directions; inside introns the cause is still unexplained.
- `27` treats only annotated canonical transcripts as the mRNA source. Unannotated or
  non-canonical isoforms could add mismapped fragments.
- `23` finds 0 fragments for RN7SK (multi-copy, unique counting), so the 7SK marker is
  uninformative.
- Cytoplasmic young-Alu RNA: Pol III with upstream starts, or Pol II ending at an Alu
  polyadenylation signal? Next test: read 3′-end positions vs TTTT vs AATAAA, and
  poly(A)-tailed reads among the unmapped (the BAMs hold no unmapped reads; the trimmed
  FASTQs are in `work/fastq_trimmed`).
- Cytoplasmic AluY RNA (K562 > MCF7 > T47D) runs opposite to sense Alu retention and
  matches the fractionation leak order. Transcription, export, RNA stability and
  fractionation differences are not separated.
- T47D and MCF7 cytoplasm multimap far less than K562 cytoplasm (24% vs 41%). Not 7SL;
  rRNA content not measured.
- `export LC_ALL=C` before any `awk` over these TSVs.
