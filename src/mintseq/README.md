# m6A on TE nascent transcripts (MINT-Seq, K562, hg19)

Which L1/Alu/SVA subfamilies carry more m6A on their **nascent** transcripts than other
transcribed TE copies of the same orientation (the background is the other qualifying TE
copies, not the whole nascent transcriptome), per strand orientation. Independent of the
eCLIP tree: different assembly (hg19), different assay, different statistics. Nothing here reads `cache/te_index.pkl`.

## Why hg19 and not liftOver

The MINT-Seq bigWigs (GSE137752) are hg19. Lifting the hg38 TE annotation over was rejected:
liftOver chains are built from *unique* alignments, which is exactly what repeats lack, so the
dropout would be systematic and biased against the young subfamilies that turn out to carry the
signal. Instead the hg19 `rmsk` table is filtered natively by `filter_rmsk_hg19.sh` — same
selection rules as `rmsk_to_canonical_gtf.sh`, no projection step.

Result: 2,144,124 canonical copies (Alu 1,189,771 / L1 950,326 / SVA 4,027), within 0.4% of the
hg38 set, so the two annotations are comparable in aggregate.

## Data

Only the 4 MINT-Seq bigWigs were in `GSE137752_RAW.tar`. The matched **inputs** were downloaded
separately, and are not optional:

| | IP | input |
|---|---|---|
| rep1 | GSM4086534 MINT-Seq | GSM4086533 TT-Seq |
| rep2 | GSM4086536 MINT-Seq | GSM4086535 TT-Seq rep2 |

MINT-Seq is an m6A IP on nascent RNA; TT-Seq is the same nascent RNA without the IP. Raw IP signal
over a TE is (transcription x methylation), and intronic Alus sit in highly transcribed genes, so
IP alone ranks **expression**. Every number here is a per-copy IP/input ratio.

All 8 libraries are pre-scaled to sumData ~5e8, so library normalisation is nearly a no-op; it is
still applied per file because the .pos/.neg pair within a sample differ by ~4%.

## Pipeline

```bash
bash   src/mintseq/filter_rmsk_hg19.sh   # data/hg19_rmsk.gtf -> hg19_L1_Alu_SVA_canonical.bed
python src/mintseq/quantify_m6a.py       # -> results/mintseq/te_copy_signal.tsv.gz   (~8 min)
python src/mintseq/enrich_m6a.py         # -> results/mintseq/te_m6a_enrichment*.tsv
python src/mintseq/plot_m6a.py           # -> results/mintseq/te_m6a_enrichment.{png,pdf}
python src/mintseq/diagnostics_m6a.py    # confounder checks, prints only
python src/mintseq/diagnostics_length.py # age-vs-length deconfounding, prints only
```

Host-context split (see "Host context" below). GENCODE v19 is the last hg19 release, so no
liftOver is involved:

```bash
python src/mintseq/make_hg19_key.py      # -> data/mintseq/te_copy_key_hg19.tsv
python src/chrrna/08_partition_copies.py data/gencode.v19.annotation.gtf.gz \
    data/mintseq/te_copy_key_hg19.tsv data/mintseq/te_copy_class_hg19.tsv
python src/mintseq/enrich_m6a.py --keep intergenic       # -> te_m6a_enrichment_intergenic*.tsv
python src/mintseq/enrich_m6a.py --keep intronic_anti    # likewise _intronic_anti, _intronic_sense
```

`--keep` restricts both the tested category and its background to the class. The input-density
floor is still computed over all copies, so it is the same in every run.

**Reproduced 2026-12-02 from a fresh download** (GEO bigWigs and UCSC hg19 `rmsk`; checksums in
`data/SOURCES.tsv`): 2,144,124 canonical copies, and `te_copy_signal.tsv.gz` and
the default `te_m6a_enrichment{,_significant}.tsv` identical to the committed ones (the signal
table's gzip header timestamp differs, its content does not). `quantify_m6a.py` took 14 min there.

## Decisions that were expensive to make

**Strand convention was verified, not assumed.** `.pos`/`.neg` denote the *transcript* strand, not
the read strand — GAPDH(+) is 10x higher in `.pos`, ACTB(-) is 32x higher in `.neg`, in both
replicates. Under the dUTP convention this would have been inverted and the entire sense/antisense
split with it. This is the same class of silent error as the `f[5]` strand bug in `tecommon.read_bed`.

**SVA is classed differently in hg19.** 3733 of 4027 copies are `Other/Other`, only 294 are
`Retroposon/SVA`. The hg38 rule `repClass == "Retroposon"` is exact on hg38 (all 5974 there) but
keeps 7% on hg19. See the header comment in `filter_rmsk_hg19.sh` — the two scripts differ because
the two tables differ, so do not harmonise them.

**Only transcribed copies are tested.** A copy with no nascent RNA has nothing to methylate, and
its ratio is pseudocount noise rather than evidence of no methylation. The floor is 25% of the
median input density over covered copies; ~25% of copies pass. This is the analogue of the
`loci_in_cat >= 10` floor in the eCLIP tree.

**Rank test, not a count model.** bigWig values are CPM-scaled coverage, not raw counts, so
Poisson/binomial dispersion assumptions do not hold. Per-copy log2 ratios are compared with
Mann-Whitney against all other qualifying copies **in the same orientation**, BH-corrected.

**Length is normalised away before the ratio.** Both IP and input are divided by copy length, so
length cancels; L1s at ~6 kb and Alus at ~300 bp are on the same scale.

## The result survived three confounders

`delta_vs_bg` correlates with input density at rho = -0.43 (sense) — the classic noisy-denominator
artefact, and young L1s are low-coverage, which is the wrong direction to be comfortable with. It is
not the explanation:

- **Coverage.** Young L1 vs everything else, *within* input-density deciles: enriched in 10/10
  deciles, median delta +1.69, still p = 7e-13 in the highest-coverage decile.
- **Replicates.** Per-category median log2fc, rep1 vs rep2: Pearson r = +0.88 (sense), +0.80
  (antisense). Not one bad library.
- **Length.** delta correlates with copy length at rho = +0.78 (sense), and young L1s are the
  full-length ones, so age and length are confounded. Splitting them (`diagnostics_length.py`):
  young vs old L1 matched on *both* length band and density quintile is positive in 18/18 cells,
  median +1.48. Independently, within young L1, full-length (>=5.5 kb) beats truncated by +1.6 to
  +2.2 in every quintile — that is the known L1 5'UTR m6A cluster, which only full-length copies
  retain.

## Host context: the young-L1 result holds, the SVA-antisense one shrinks

For an intronic copy, one of its two strand channels is host pre-mRNA: the sense channel of an
`intronic_sense` copy, and the **antisense** channel of an `intronic_anti` copy. In that channel
the ratio measures host pre-mRNA methylation, not the TE's own transcript. Intronic copies lean
antisense to their host, so an "antisense is not depleted" result could be host pre-mRNA.
`intergenic` copies have no host on either strand.

Copies (all classes, before the input floor): intergenic 920,176, intronic_anti 597,542,
intronic_sense 419,708, ambiguous 59,237, exonic 34,016.

**The background separates two effects.** Background median log2 IP/input per class:

| class | sense channel | antisense channel |
|---|---|---|
| all copies | −0.33 | −1.76 |
| intergenic (no host) | −1.03 | −1.81 |
| intronic_sense (sense channel = host pre-mRNA) | **−0.02** | −1.79 |
| intronic_anti (antisense channel = host pre-mRNA) | −1.78 | **−1.72** |

- **Host pre-mRNA lifts the sense channel.** It is near zero where it is the host transcript,
  −1.03 without a host. On intergenic copies the sense/antisense gap is 0.78, against 1.43
  over all copies, so about half of the all-copies gap is host pre-mRNA.
- **Host pre-mRNA does not lift the antisense channel.** In intronic_anti copies that channel is
  a real, transcribed host pre-mRNA, and it still sits at −1.72, against −1.81 with no host. So
  antisense TE sequence is m6A-depleted even inside a genuine transcript. That argues against
  "the IP does not retain the mostly-spurious antisense signal" (see Traps) as the main reason
  for antisense depletion. Sequence composition fits better: m6A needs the A of its DRACH motif,
  and the antisense strands of Alu and L1 are A-poor and U-rich. No motif counts were made here,
  so treat that as the likely mechanism, not a measured one.

**Young L1 sense survives everywhere.** On intergenic copies L1PA2 sense is median log2 +2.18
(delta +3.21, q 1.7e-69), L1PA3 +1.95, L1HS +2.03, L1PA6 +2.04 — the same subfamilies and
magnitudes as the all-copies table. It also tops the intronic_anti table, where the sense channel
runs against the host and so cannot be host pre-mRNA. Together with the full-length vs truncated
split, this is the defended result of the stage.

**SVA antisense is still the least depleted antisense class, but it is depleted:**

| | SVA antisense median log2 (median of subfamilies) | per subfamily | background |
|---|---|---|---|
| all copies | −0.14 | A −0.07, B +0.00, C −0.08, D −0.21, E −1.05, F −1.37 | −1.76 |
| **intergenic** | **−0.57** | A −0.57, B −0.56, C −0.09, D −0.67, F −1.64 | −1.81 |
| intronic_anti (antisense = host) | −0.00 | A +0.19, B +0.11, C +0.10, D −0.10, E −0.43, F −1.28 | −1.72 |

On intergenic copies every SVA antisense subfamily except SVA_F is still well above the
antisense background (delta +1.1 to +1.7, q ≤ 3e-4; SVA_F +0.17, q 0.04). So the class-level
statement survives: SVA antisense is the least m6A-depleted antisense class. The absolute
statement "not depleted" does not. The all-copies −0.14 is a mixture of intergenic copies at
−0.57 and intronic_anti copies near 0. In the intronic_anti copies the antisense channel is host
pre-mRNA.

That host lift is specific to SVA. Inside host pre-mRNA, SVA antisense rises by about 0.57 over
intergenic; the antisense background rises by 0.09. So SVA antisense sequence is methylated like
an ordinary transcript when it is part of one, which Alu and L1 antisense sequence is not. Why is
untested. `src/imargi/README.md` cites this result as motivation; it is weaker motivation than it
first appeared.

## Traps

- **Antisense deltas are relative to a strongly depleted baseline.** The antisense background median
  log2fc is -1.76 (the IP does not retain the mostly-spurious antisense signal in the input), vs
  -0.33 sense. So SVA_B antisense at delta +1.76 has an *absolute* log2fc of ~0.005: it is
  "not depleted", not "actively enriched". Quote `median_log2fc` alongside `delta_vs_bg` for
  anything antisense, or the direction will be overstated. And on intergenic copies it is not
  even that: SVA_B antisense there is −0.56 (see "Host context"). The host-context split also
  questions the "mostly-spurious" reading: antisense channels that are real host pre-mRNA still
  sit at −1.72.
- **The all-copies table mixes host pre-mRNA into one channel of every intronic copy.** Quote
  `te_m6a_enrichment_intergenic.tsv` for any claim about a TE's own transcript.
- Mappability suppresses young subfamilies under unique alignment, same as the eCLIP tree. Here it
  works *against* the reported result rather than for it, so the L1 finding is conservative — but
  absence of a hit on a young subfamily is still not evidence of absence.
- 113,445 copies on alt/random contigs are dropped. hg19 `_hap` contigs are alternate copies of
  chr6/chr4/chr17 sequence, so counting them would double-weight those subfamilies.
- `export LC_ALL=C` before any `awk` over these TSVs, for the same comma-decimal reason as the
  eCLIP tree.
