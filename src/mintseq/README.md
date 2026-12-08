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
python src/mintseq/diagnostics_host_depth.py  # -> host_depth_{strata,summary}.tsv (~4 min; needs the class key below)
python src/mintseq/count_motifs.py        # data/ref_hg19/hg19.fa.gz -> data/mintseq/te_copy_motifs_hg19.tsv (~5 min)
python src/mintseq/drach_m6a.py           # -> drach_{composition,orientation_gap,dose}.tsv (~2 min; k-mer SVA check prints only)
python src/mintseq/sva_profile.py         # -> sva_profile.{tsv,png,pdf}, SVA consensus-position profile (~2 min)
```

Host-context split (see "Host context" below). GENCODE v19 is the last hg19 release, so no
liftOver is involved:

```bash
python src/mintseq/make_hg19_key.py      # -> data/mintseq/te_copy_key_hg19.tsv
python src/te_copies/partition_copies.py data/gencode.v19.annotation.gtf.gz \
    data/mintseq/te_copy_key_hg19.tsv data/mintseq/te_copy_class_hg19.tsv
python src/mintseq/enrich_m6a.py --keep intergenic       # -> te_m6a_enrichment_intergenic*.tsv
python src/mintseq/enrich_m6a.py --keep intronic_anti    # likewise _intronic_anti, _intronic_sense
python src/mintseq/enrich_m6a.py --block-mb 1 [--keep CLASS]   # -> *_blk1mb.tsv, block-bootstrap p/q (~3 min)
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

**Copies are close to independent; the long list of significant hits reflects n, not
pseudoreplication.** Neighbouring copies could share a host transcript and inflate Mann-Whitney's
evidence, so `--block-mb M` resamples chromosome × M Mb blocks (2000 replicates). It tests the
same quantity MW does, the AUC P(category > other), using z = (AUC − 0.5)/bootstrap SE. MW p/q
are kept as `p_mw`/`q_mw`. Results:

| table | tests | MW q<0.05 | 1 Mb block q<0.05 | lost / gained |
|---|---|---|---|---|
| all copies | 305 | 237 | 229 | 9 / 1 |
| intergenic | 280 | 179 | 170 | 12 / 3 |
| intronic_anti | 270 | 186 | 179 | 8 / 1 |
| intronic_sense | 248 | 124 | 114 | 10 / 0 |

- Variance inflation over a copy-level bootstrap of the same statistic (`--block-mb 0.0001`,
  i.e. ~1 copy per block, which agrees with MW on 304/305 tests) is a median of 1.14: Alu 1.04,
  SVA 1.01, L1 1.20. The largest is 3.2 (L1M2b sense, L1PA12 sense intergenic).
- Block size barely matters: at 0.5, 1 and 2 Mb, 229 of 230 all-copies hits are shared.
- Every lost hit was marginal (MW q 0.01–0.05), mostly old L1 (L1PA12, L1MA5, L1M3/L1ME3).
  Young L1 and SVA results are unchanged.
- So most of the 229 are real at block level, and 55 of them have |delta_vs_bg| < 0.25 (14 below
  0.1). The fix for "nearly everything is significant" is an effect-size threshold alongside q,
  not a different test. q-values below ~1e-10 are normal-tail extrapolations (L1PA2 sense
  4.7e-147); read them as "very large z", not as literal probabilities.
- **The block-mode `_significant` lists therefore also require Cliff's delta (2·AUC − 1) ≥ 0.147**,
  the conventional "negligible" boundary (Romano et al.), i.e. AUC ≥ 0.574 (`--min-cliff`; 0
  gives the q-only list). Enriched at q<0.05 → also non-negligible: all copies 113 → 58,
  intergenic 88 → 56, intronic_anti 69 → 38, intronic_sense 81 → 49. On all copies, what
  remains is L1 sense (43), SVA (9), L1 antisense (4: young L1PA/L1HS) and two Alu antisense
  (AluYc3, AluYf5). No Alu sense category survives. The floor is on the AUC, not
  `delta_vs_bg`, because the median fails in both directions here. Old intergenic L1 sense has
  delta ~1.0 but AUC 0.54: with about half the copies at zero IP, the median jumps. Antisense
  Alu has AUC ~0.56 but delta ~0.1: with ~14% detected, the median sits in the zero pile.
- Testing the median difference instead was tried and rejected. With a third of copies at zero
  IP, a category whose detection rate is near 50% has a median that jumps, and that produced
  hits MW doesn't see (L1MD sense intergenic: MW q 0.45, median-bootstrap q 0.003).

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

**The table above is not depth-matched, so do not read class differences off it.** A third of
tested copies have zero IP (32% sense, 36% antisense), and each gets log2(eps/(input+eps)), a
value fixed by input depth and the pseudocount. So a class median mostly reflects the class's
IP-zero fraction. The classes differ about 6x in input depth: median input 0.40 for intergenic
sense against 2.56 for intronic_sense sense. `diagnostics_host_depth.py` redoes the three
comparisons with depth held flat. Strata are family × 20 input-density quantile bins, with edges
shared by both groups. Per-stratum differences are combined with weights n1·n2/(n1+n2), and CIs
come from a 1 Mb block bootstrap (200 replicates). There are three statistics:

- `d_ros`: difference in log2(ΣIP/Σinput) per stratum. It is pseudocount-free and keeps the IP
  zeros. **Quote this one.**
- `d_det`: difference in the fraction of copies with any IP signal. Also pseudocount-free.
- `d_med`: difference in medians. In low-depth bins over half the copies have zero IP, so the
  median *is* the zero-IP value, and `d_med` jumps 1–2 units in whichever bin one group's
  detection crosses 50% first. It is kept only to connect to the table above.

| comparison | unstratified median gap | stratified `d_med` | stratified `d_ros` [95% CI] |
|---|---|---|---|
| A: sense channel, host (intronic_sense) − intergenic | +1.02 | +0.37 | **+0.12** [+0.09, +0.15] |
| — Alu / L1 | +1.54 / +0.24 | +0.35 / +0.43 | +0.18 / −0.05 [−0.09, −0.01] |
| B: antisense channel, host (intronic_anti) − intergenic | +0.09 | +0.03 | **+0.03** [+0.01, +0.06] |
| C: host pre-mRNA, antisense-TE stretch − sense-TE stretch | −1.79 | −1.79 | **−1.70** [−1.71, −1.69] |
| — Alu / L1 | −1.45 / −2.45 | −1.46 / −2.53 | −1.44 / −2.28 |

- **"Host pre-mRNA lifts the sense channel" was mostly input depth.** The ~1 log2 gap falls to
  +0.12 at matched depth, +0.18 for Alu and slightly negative for L1. The earlier line "about
  half of the all-copies sense/antisense gap is host pre-mRNA" rested on the unmatched medians;
  don't quote it. Per stratum, host copies are more often detected at low depth (+5–9 points)
  and have slightly *lower* ratios at high depth (−0.1 to −0.3). B shows the same shape, which
  looks like a generic depth pattern rather than host biology.
- **Host pre-mRNA does not lift the antisense channel. This survives, now at matched depth**
  (B ≈ 0). The exception is SVA, +0.77 [+0.10, +1.58], but that rests on only 144 copies in 3
  strata. It is consistent with the SVA host lift below, but fragile.
- **Antisense TE sequence is m6A-depleted inside a genuine transcript. This is the robust
  host-context result.** C compares two host pre-mRNA channels at matched depth, one through a
  sense TE and one through an antisense TE. The antisense-TE stretch has ~3.2x less IP per input
  (−1.70; Alu −1.44, L1 −2.28). It is stable across pseudocounts (d_med −1.48 to −2.36 for eps
  ×2 to ×0.1; `d_ros` doesn't use eps). That argues against "the IP does not retain the
  mostly-spurious antisense signal" (see Traps) as the main reason for antisense depletion.
  The two groups are different host genes; depth is matched, host identity is not. Motif
  composition was the obvious explanation, but it doesn't account for the Alu gap and accounts
  for only part of the L1 gap; see "DRACH motif content" below.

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
intergenic; the antisense background rises by 0.09. (Those are unmatched medians. At matched depth the background
rise is +0.03 and SVA's is +0.77 [+0.10, +1.58] on 144 copies, so the direction holds but the
SVA estimate is loose; see comparison B above.) So SVA antisense sequence is methylated like
an ordinary transcript when it is part of one, which Alu and L1 antisense sequence is not. Why is
untested. SVA's antisense strand contains sense-orientation Alu sequence, but its sense strand
contains antisense Alu and is methylated too, so that isn't the explanation (see "DRACH motif
content"). The positional profile puts the excess on both strands along the whole element,
highest in the 5' hexamer + Alu-like third (see "Where along SVA"). `src/imargi/README.md` cites this result as motivation; it is weaker motivation than it
first appeared.

## DRACH motif content does not explain the antisense depletion

`count_motifs.py` counts DRACH (D=A/G/U, R=A/G, H=A/C/U) and A on both strands of every copy
from the hg19 sequence; it has a brute-force check. `drach_m6a.py` relates those counts to the
ratio. The antisense strands are motif-poor, as expected:

| | DRACH/kb sense | DRACH/kb antisense | A fraction sense / antisense |
|---|---|---|---|
| Alu | 17.1 | 10.2 (0.60×) | 0.298 / 0.186 |
| L1 | 26.8 | 11.9 (0.44×) | 0.399 / 0.254 |
| SVA | 10.4 | 13.6 (**1.31×**) | 0.180 / 0.197 |

But motif density doesn't predict m6A where the gap is largest. The table shows the depth-matched
antisense − sense d_ros, with 1 Mb block CIs, before and after also matching on DRACH density:

| pair | depth only | + subfamily | + subfamily + DRACH (coverage) |
|---|---|---|---|
| host pre-mRNA, Alu | −1.44 | −1.45 | −1.42 (0.88) |
| host pre-mRNA, L1 | −2.33 | −2.21 | −1.70 (0.55) |
| own transcript (intergenic), Alu | −1.38 | −1.39 | −1.39 (0.80) |
| own transcript (intergenic), L1 | −2.34 | −2.27 | −1.57 (0.21) |

- **Alu: matching on motif density removes none of the gap.** At equal DRACH density, antisense
  Alu RNA still has ~2.7x less IP per input than sense Alu RNA. Within one orientation, top- vs
  bottom-tercile DRACH copies differ by +0.04 (sense) and −0.01 (antisense) at matched depth and
  subfamily. Motif count doesn't predict Alu m6A at all, so it can't explain a 1.4 log2 gap.
- **L1: motif density explains roughly a quarter of the gap** (−2.2 → −1.6/−1.7). The matched
  estimate rests on 20–55% of copies, because the two strands' DRACH densities overlap poorly.
  Within L1 sense, DRACH-rich copies carry more m6A even within subfamily (+0.6). But within a
  subfamily, motif density also tracks whether a copy kept its 5'UTR, the known m6A cluster. That
  is a truncation effect, not necessarily a dose effect.
- **SVA is too small to match** (too few strata contain both strands). Its composition runs the
  other way: the antisense strand is the motif-richer one.
- **SVA's antisense strand carries sense-orientation Alu sequence.** 1,648 SVA_A–D copies ≥ 1 kb
  were compared to strand-specific 12-mers from 3,000 AluY copies. 10.7% of a median SVA antisense
  strand's 12-mers match sense Alu (1.6% match antisense Alu), the mirror image of the sense
  strand, in 1,571/1,648 copies. That is SVA's Alu-like region, which is antisense to SVA.
- **Reading, for Alu.** Antisense Alu RNA is m6A-depleted at any motif density, and sense Alu
  sequence in host pre-mRNA sits near the transcript average. The depletion is not intrinsic to
  antisense-Alu *sequence*, though. Inside SVA sense RNA, the Alu-like segment (antisense-Alu
  derived) is the most m6A-enriched part of the element (see "Where along SVA"). That segment is
  partial and diverged, which is the caveat. The cause is open: motif count is ruled out for
  Alu. Untested candidates are strand-specific features such as the U-rich tract
  from the antisense poly(A), RNA structure, or reader/eraser binding. DRACH counts are a weak
  proxy for methylation in general, since only a small minority of DRACH sites are methylated.
- **This does not extend to an "Alu-strand" rule for SVA.** SVA's sense strand carries
  *antisense* Alu sequence, yet SVA_B/C/D sense are among the enriched categories (median ~+1,
  holding on intergenic copies). The Alu-like region is only ~10% of an SVA, so SVA m6A must come
  mostly from its non-Alu parts (hexamer, VNTR, SINE-R). There, the antisense-Alu segment doesn't
  block it. The sense-Alu content of SVA antisense is consistent with that strand escaping
  depletion but doesn't explain it: both SVA strands escape. Motif density fails for SVA too,
  since the more methylated sense strand has fewer DRACH/kb (10.4 vs 13.6).

## Where along SVA the signal sits

`sva_profile.py` maps every SVA copy onto the ~1386 bp RepeatMasker consensus (rmsk
repStart/repEnd/repLeft, linear within each copy's aligned span) and computes log2(ΣIP/Σinput) per
25 bp bin on each strand. The bins use copies that pass the input floor, with copy-bootstrap bands.
Domains were located from the copies' own sequence rather than assumed: hexamer = CCCTCT-dense
(1–75), Alu-like = 27–43% of 12-mers antisense-Alu (76–400), VNTR = GC up to 0.78 (401–925),
SINE-R = GC 0.45 (926–1325), then the poly(A). The table shows SVA_A–D per domain, log2 ratio of
sums:

| | background | hexamer | Alu-like | VNTR | SINE-R |
|---|---|---|---|---|---|
| sense, all (316 copies) | 0.85 | 2.70 | **2.80** | 1.54 | 2.02 |
| sense, intergenic (109) | 1.24 | 2.86 | **2.96** | 1.92 | 2.14 |
| antisense, all (831) | −1.29 | **1.08** | 0.84 | −0.45 | −0.29 |
| antisense, intergenic (204) | −1.12 | **0.91** | 0.94 | −0.19 | −0.27 |

The background is the ratio of sums over all qualifying TE copies of that strand and class.

- **Both strands are above their background along the whole element.** The SVA m6A excess is
  not one hotspot.
- **On both strands the 5' third (hexamer + Alu-like) is the most enriched**, about 1–1.5 log2
  above the VNTR/SINE-R. Since both strands peak in the same place, the position matters more
  than the strand. At ~400 bp, that region is wider than IP fragment resolution, but the 75 bp
  hexamer can't be separated from the start of the Alu-like region.
- **The Alu-like segment is highly methylated in sense SVA RNA, where it reads as antisense
  Alu.** So antisense-Alu sequence isn't m6A-refractory in itself (see the Alu reading above).
- **The VNTR is the low point on both strands, and the least mappable.** Input per base falls to
  0.4–0.5 there (unique alignments only), so the VNTR estimate rests on fewer and possibly
  atypical reads. Linear mapping also compresses expanded VNTRs into those bins.
- SVA_E–F follow the same shape on all copies (sense Alu-like 2.77, VNTR 1.49), but on
  intergenic copies they are too sparse to read (29/45 copies; one bin has zero IP).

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
