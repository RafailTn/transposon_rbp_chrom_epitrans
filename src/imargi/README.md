# iMARGI stage: does SVA/Alu antisense RNA contact DNA in trans?

Tests the hypothesis that Alu/SVA RNA participates in 3D genome organisation, using
RNA–DNA contact maps rather than the RNA-only assays in the other stages.

## Provenance rule: this stage rests on H1 alone

**Every number, null and conclusion below is measured on H1-hESC and nothing else.** An
earlier K562 iMARGI dataset was analysed and then deleted, and none of it is carried
forward as evidence — not as corroboration, not as a cross-check, not as a
"replicates in a second line" argument.

The reason is specific and not merely tidiness: **K562's copy-number variation was never
resolved.** The BCR-ABL amplicon was the visible part and was handled by naming
coordinates, but K562 is broadly aneuploid, the rest of its CNV landscape was never
characterised here, and the effect of that on an assay whose readout is *genomic distance
between two ligated ends* is unknown. Copy-number inflation and derivative-chromosome
topology both act directly on that readout. An unquantified bias cannot be used to
support a conclusion, so it is not used at all.

Where another stage is cited below it is flagged, because **`src/chrrna`, `src/mintseq`
and the eCLIP stage are all K562/HepG2**. Those citations are design rationale or
context, never evidence for the H1 result.

## Why this assay and not the others

`src/chrrna` established that Alu and SVA antisense RNA is chromatin-retained, and
`src/mintseq` that SVA antisense is the least m6A-depleted antisense repeat class. Both are
**necessary but very weak** evidence: pervasive nascent transcription is chromatin-retained
by definition and looks identical in those assays. (The MINT-Seq result is weaker than it
first read: split by host context, SVA antisense on *intergenic* copies is depleted,
median log2 IP/input −0.57; the "not depleted" figure came from intronic copies whose
antisense channel is host pre-mRNA. See `src/mintseq/README.md`.) Neither can show the
defining property of an architectural RNA — acting in *trans*, at loci other than where it
was transcribed. iMARGI measures exactly that.

(Those stages are K562. They motivate the question; they cannot confirm the answer, both
because they measure something else and because they are a different cell line.)

`src/hic` is a different question again: it asks where the TE **DNA copies** sit relative
to compartments and promoters. DNA position is not RNA function.

## Data

4DN `4DNESNOJ7HY7`, "iMARGI on H1 cells" — H1-hESC (Tier 1), no-treatment control,
Sheng Zhong lab, 4 bioreps, GRCh38, released.

| file | what | size |
|---|---|---|
| `4DNFIGDJIRV3` | **pairs, contact list-combined** | 8.84 GB |
| `4DNFIKWK6NSD` | mcool | 2.34 GB |

Take the **combined pairs**. The mcool bins both ends, and at any resolution a cooler
offers an SVA is sub-bin — binning discards which copy the RNA came from, which is the
entire measurement. `fetch_4dn.py`'s docstring recommends the mcool; that advice is
correct for `src/hic` and wrong here. (`fetch_4dn.py` also needs the `deps-3d` env, not
`deps` — it imports `requests`, which `deps` does not carry.)

Downloaded md5 verified against the portal: `f5d1f95a763065592987fc123981bd01`.
**285,576,525 pairs.**

**H1, not a cancer line, is the deliberate choice.** The per-copy screen below is a
per-locus test, and on a rearranged karyotype copies inside an amplified region are
copy-number inflated *and* physically cis on the derivative chromosome while the
reference scores their contacts as trans — which manufactures precisely the recurrence
that screen looks for. H1 has no such region (measured, not assumed — see the density
profile below).

## Pipeline provenance, read off the pairs header

```
bwa mem -t 4 -SP5M GRCh38_no_alt_analysis_set_GCA_000001405.15 (+chrEBV decoy)
pairtools parse --add-columns mapq,cigar --no-flip --min-mapq 1
               --max-inter-align-gap 20 --report-alignment-end 5 --walks-policy 5any
pairtools sort ; pairtools dedup --mark-dups ; imargi_restrict.py
pairtools select regex_match(pair_type,"[UuR][UuR]") and abs(dist2_rsite)<=3
               and <self-ligation filter> --chrom-subset <hg38 chrom.sizes>
```

`--chrom-subset` is why **100%** of pairs land on chr1–22/X/Y: there are no scaffold or
chrM rows to discard, so `extract_rna_ends.py` reporting "100.0% stored" is correct and
not a filter that failed to fire.

**`--min-mapq 1`, not a unique filter.** Only MAPQ 0 — genuinely tied alignments — is
dropped; rows with MAPQ 4–9 pass. Repeat-derived reads with a distinguishable best hit
survive, which is why SVA coverage is far better than a strict-unique pipeline would give.
The residual bias still runs against near-identical young copies, so absence at SVA_E/F is
not evidence of absence.

**Do not realign from FASTQ to "recover" multimappers.** The readout is a distance between
where the RNA was transcribed and where the DNA end landed, so it needs a unique RNA
origin. Random multimapper assignment (as STAR does in `src/chrrna`, where it is correct
for counting) would randomise that origin and destroy the measurement. Unique alignment is
a requirement here, not a limitation.

## The two conventions, both measured not assumed

`check_pairs.py` settles both in one streaming pass over all 285,576,525 pairs (~7 min).
4DN's pipeline notes say DNA/RNA column order was swapped when building the cool files, so
the `.pairs` and `.mcool` disagree and neither can be taken on faith.

**These are properties of a FILE, not of the assay** — a different deposit may have been
built by a different pipeline — so `check_pairs.py` must be re-run on any new pairs file
rather than trusting the report on disk. Both scripts re-derive the strand mapping and
assert it, so a silent drift is not possible.

**Side 1 is the RNA end.** Three of four discriminators voted, unanimously:

| discriminator | side1 | side2 |
|---|---|---|
| exon fraction | 26.16% | 10.43% |
| gene-body fraction | 91.02% | 76.58% |
| top-0.1% bin share | 6.73% | 0.42% |
| chrM share | 0% | 0% — **abstains** |

The file contains **zero chrM contacts**, so that discriminator has no signal. It abstains
rather than voting; a 0-vs-0 tie falling through to an `else` branch cast a spurious vote
for side 2 in the first version and halted the run.

**`strand1` is INVERTED relative to the transcript strand** — 4/4 housekeeping genes, by
factors of 170–820×:

| gene | strand | RNA '+' | RNA '-' |
|---|---|---|---|
| GAPDH | + | 363 | 62,082 |
| RPL13A | + | 227 | 185,625 |
| ACTB | − | 109,392 | 175 |
| EEF1A1 | − | 36,361 | 513 |

**A read whose strand matches a TE's annotated strand therefore came from the ANTISENSE
transcript.** Assuming the natural convention inverts every sense/antisense claim — and
this whole stage is a sense/antisense question. `check_pairs.py` accumulates only the raw
`same`/`opp` observable and applies the mapping at report time, so the labels can never
drift from the measurement.

## Coverage: the test is powered

50,697,140 of 285,576,525 contacts (17.75%) have their RNA end inside an indexed TE copy.
SVA copies carrying at least one RNA-end contact, from the census:

| orientation | class | contacts | copies |
|---|---|---|---|
| antisense | intronic_anti | 73,160 | 1,553 |
| sense | intronic_sense | 18,673 | 800 |
| sense | intergenic | 10,279 | 1,038 |
| **antisense** | **intergenic** | **8,051** | **1,047** |

1,047 of the 1,624 intergenic SVA copies (64%) carry antisense contacts. That is hundreds,
not the tens that a strict-unique pipeline would have left — the `--min-mapq 1` finding
explains the difference.

## Result: TE RNA reaches as far as an ordinary transcript of the same depth — no farther

**This section was rewritten on 2026-12-02**, after a rerun on the public 4DN pairs. The
first version reported the opposite: "TE-derived RNA is systematically more locally
tethered than its position predicts". That result came from the abundance mismatch
described in "The references" below, and it is **withdrawn**. What it was, and why it read
the way it did, is kept under "Superseded" at the end.

`extract_rna_ends.py` then `trans_test.py --shifts 1000`, on intergenic copies (337
categories on `distal`, 331 on `cisdistal`). The statistics are unchanged:
`distal` = (cis-distal + trans) / all, `cisdistal` = cis-distal / (cis-proximal + cis-distal),
with 1 Mb as the cis-distal threshold. What changed is what they are compared with.

### What the test compares against now

- **Shift null in intergenic space** (`--null-space intergenic`, the default). Copies are
  shifted rigidly inside concatenated intergenic sequence: the genome minus every GENCODE
  gene, which is how the `intergenic` class is defined. The first version shifted them
  genome-wide, so about half landed in gene bodies.
- **Matched on per-copy abundance.** Every copy, observed or shifted, is binned by its own
  contact count (0, then log2 bins 1, 2–3, 4–7, …; `--strata 14`). The null fraction is
  computed per stratum and combined with the observed category's own stratum weights
  (direct standardisation). That is `null_mean`. `null_mean_raw` is the unstratified ratio
  of sums, which is what the first version reported.
- **Pre-mRNA reference matched per source.** Protein-coding intron windows
  (`--ref-window 1000` bp, transcript strand) are binned the same way and weighted by the
  category's strata (`premrna_ref`). This replaces a lookup that matched a category's
  *total* contacts against per-gene deciles.
- `w_unmatched` and `w_unmatched_ref` are 0 in every row of every run: no observed stratum
  lacked a null or a reference.

### Each correction alone halves the null

| null | shifted into | per-copy strata | median null | median obs − null | below null | enriched (q < 0.05) | more local (q_lo < 0.05) |
|---|---|---|---|---|---|---|---|
| first version | genome | no | 0.668 | −0.349 | 334 / 337 | 0 | not tested |
| `--null-space genome` | genome | yes | 0.331 | −0.035 | 241 / 337 | 81 | 201 |
| default | intergenic | yes | **0.234** | **+0.069** | 54 / 337 | **240** | 1 |

(`distal`, MAPQ ≥ 1.) The median observed fraction is 0.318 in every row. Only the
reference moves. Intergenic space alone takes the null from 0.668 to 0.320 (`null_mean_raw`
of the default run). Strata alone take it to 0.331. Together they reach 0.234. The same
happens on `cisdistal`: 0.219 → 0.067 → 0.039, against an observed median of 0.057.

### Calibration: `--scramble`, and what it says about the margin

`--scramble` relocates the observed anchors once by a null draw, then runs the identical
test (`cisdistal`, 340 categories). It finds **0 enriched**. It also finds **2 "more local"
at q < 0.05** (L1M7 sense, L1PBa antisense), and the script prints its miscalibration
warning for anything non-zero. The lower tail is over-represented: p < 0.05 in 44 of 340,
against 6 in the upper tail; median z −0.35, sd 1.02.

So the null runs slightly **high**. Enrichment calls are conservative. "More local" calls
are not trustworthy at the margin, so the single such category in each real run (L1PA15
sense on `distal`, L1M2a antisense on `cisdistal`) is not read as a finding.

A second caveat sits in `null_fallback`: the weight share of (shift, stratum) cells where a
shift happened to contain no copies of that stratum and took the pooled fraction instead.
That shrinks `null_sd`, so z is overstated. The median is 0.007, which is negligible. A few
rows are high: L1M2a antisense 0.79, AluYa5 sense 0.55, AluYe5 sense 0.41. For those, read
obs − null rather than z. Family medians below are point estimates and are unaffected.

### The result, family by family

Medians over categories. Each cell is obs − matched null / obs − matched pre-mRNA:

| family | orient | n | `distal`, MAPQ ≥ 1 | `distal`, MAPQ ≥ 30 | `cisdistal` |
|---|---|---|---|---|---|
| SVA | antisense | 6 | +0.272 / +0.098 | +0.184 / **−0.006** | +0.074 / **+0.007** |
| SVA | sense | 6 | +0.136 / −0.075 | +0.094 / −0.092 | +0.021 / −0.045 |
| Alu | antisense | 38 | +0.150 / +0.081 | +0.108 / +0.021 | +0.021 / +0.001 |
| Alu | sense | 38 | +0.162 / +0.095 | +0.127 / +0.032 | +0.022 / +0.001 |
| L1 | antisense | 125 | +0.071 / −0.085 | +0.079 / −0.088 | +0.023 / −0.029 |
| L1 | sense | 124 | +0.039 / −0.118 | +0.045 / −0.117 | +0.011 / −0.037 |

Distal-enriched at q < 0.05: 240 / 337 (`distal`), 247 / 335 (MAPQ ≥ 30), 230 / 331
(`cisdistal`).

Read against the two references separately:

1. **Against intergenic background of the same depth, every family's RNA is more distal**,
   in both orientations, on both statistics, at both MAPQ thresholds.
2. **Against nascent pre-mRNA of the same depth, no family is meaningfully more distal.**
   Alu and SVA antisense reach parity once ambiguous alignments are removed (MAPQ ≥ 30:
   +0.021, +0.032, −0.006) and on the cis channel (+0.001, +0.001, +0.007). L1 sits below
   pre-mRNA throughout (−0.03 to −0.12).

The two together say that a TE-anchored RNA end behaves like a real transcript. Random
intergenic positions with a few contacts carry a larger share of local products, whatever
those are, and that is why a transcript of any kind clears them. "More distal than
background" is a property of being transcribed, not of being a TE.

### Is the excess mismapping? Split by subfamily age

| group | orient | n | MAPQ ≥ 1: vs null / vs pre-mRNA | MAPQ ≥ 30: vs null / vs pre-mRNA | contacts kept at MAPQ ≥ 30 |
|---|---|---|---|---|---|
| L1 old (L1MB–L1ME, L1M, HAL) | antisense | 87 | +0.069 / −0.062 | +0.077 / −0.062 | 97.3% |
| L1 old | sense | 86 | +0.048 / −0.088 | +0.057 / −0.089 | 97.1% |
| L1 young (L1HS, L1PA) | antisense | 18 | +0.068 / −0.177 | +0.064 / −0.183 | 77.6% |
| L1 young | sense | 18 | −0.012 / −0.273 | −0.007 / −0.277 | 79.5% |
| AluJ / FAM / FLAM | antisense | 5 | +0.060 / +0.015 | +0.039 / −0.002 | 90.2% |
| AluS | antisense | 17 | +0.154 / +0.089 | +0.117 / +0.033 | 75.4% |
| AluY | antisense | 15 | +0.149 / +0.065 | +0.101 / −0.011 | 58.0% |
| AluY | sense | 15 | +0.233 / +0.156 | +0.168 / +0.065 | 58.2% |
| SVA | antisense | 6 | +0.272 / +0.098 | +0.184 / −0.006 | 47.8% |

**The excess over background is not mismapping.** Old L1 keeps 97% of its contacts at
MAPQ 30, so ambiguous alignment cannot be what drives it, yet it sits +0.05 to +0.08 above
background at both thresholds.

**The excess over pre-mRNA is where ambiguous alignment shows.** Where it exists (Alu, SVA
antisense) it shrinks with MAPQ in proportion to how much depth the group loses: SVA
antisense +0.098 → −0.006, AluY antisense +0.065 → −0.011, AluS +0.09 → +0.03. The
youngest subfamilies (AluY, L1PA2/3, SVA_F, L1HS) also head the z ranking. That is the same
signature as AluYa5 below.

### SVA: the hypothesis is still not supported, now on a fair test

- Against background, SVA antisense is the most distal category in every run (+0.272 on
  `distal`). SVA_F and SVA_D antisense are among the highest z (+20.7, +19.6).
- Against pre-mRNA of equal depth it is +0.098 at MAPQ ≥ 1, **−0.006 at MAPQ ≥ 30**, and
  **+0.007 on `cisdistal`**. Per subfamily on the cis channel, SVA_A–F antisense range from
  −0.008 to +0.041.
- The MAPQ ≥ 1 excess lives in the trans channel and in ambiguous alignments. Young SVA_F
  antisense shows it most clearly: +0.242 (`distal`) → +0.109 (MAPQ ≥ 30) → +0.041 (cis).

SVA antisense RNA reaches as far as nascent pre-mRNA of the same depth, and no farther. The
verdict "not supported" stands. The first version's reason for it, that SVA sat below a
position-matched null, does not: that was the abundance mismatch.

### What this test cannot see

The statistic is a genome-wide **aggregate fraction** per subfamily. An architectural RNA
acting on a few hundred specific loci would barely move it. This rules out *broad* distal
action; it does not rule out focused targeting.

The 1 Mb cis-distal threshold is a convention, not a measurement.

## Why the cis-restricted statistic is the one to quote

`distal` pools cis-distal **and** trans. That answers "is this RNA non-local at all", but
it is not the test for the architectural hypothesis people actually mean. **Xist, Airn and
Kcnq1ot1 all act in cis** — they spread along the chromosome they were transcribed from and
do essentially nothing in trans. Trans-acting architectural RNA (Firre) is the rare
exception, not the model.

That is a numerical problem, not only a conceptual one. Over TE-anchored contacts this
library is **56.9% trans, 9.6% cis-distal, 33.5% cis-proximal**, so the pooled statistic
runs about six parts trans to one part cis-distal. A cis-spreading signal can move a long
way without shifting it, and the channel that dominates it is where ambient ligation lives.

`--statistic cisdistal` conditions on the RNA having stayed on its own chromosome,
cis-distal / (cis-proximal + cis-distal), and drops trans from the denominator. The
results above agree with that choice: on `cisdistal` every family sits within 0.05 of
depth-matched pre-mRNA, and the MAPQ ≥ 1 excesses seen on `distal` (SVA antisense +0.098,
Alu +0.08 to +0.10) are gone.

Cis-restriction roughly halves an already thin channel — SVA_D antisense keeps 1,242 cis
contacts of 2,652 total. Aggregate and feature-level tests are fine at that depth; a
per-source genome-wide bin scan is not.

## The AluYa5 hit was mismapping — the case rests on the observed collapse

The pairs carry **`mapq1` and `mapq2`** (columns 9–10; `pairtools parse --add-columns
mapq,cigar`). `extract_rna_ends.py` stores both, and `trans_test.py --min-mapq N` filters
on the RNA end's own MAPQ before the cumsum.

**Replicate splits cannot test this and it was a mistake to suggest they could.**
Mismapping is systematic, not stochastic: both bioreps sequence the same repeat families,
align to the same reference with the same aligner, and mismap identically. An artifact
reproduces across replicates perfectly. Replicates test *sampling* stability, a different
question.

MAPQ does test it, because the mechanism is specific. A mismapped RNA end puts the
**anchor** in the wrong place while its DNA end stays correctly mapped near the RNA's true
origin — so measured against the wrong anchor it looks far away. Mismapping manufactures a
distal signature, and `mapq1` is what discriminates.

AluYa5 sense was the top category of the first version (distal 0.784). Against the matched
references:

| category | `distal` | n | obs | matched null | matched pre-mRNA | obs − pre-mRNA |
|---|---|---|---|---|---|---|
| AluYa5 sense | MAPQ ≥ 1 | 2,378 | **0.784** | 0.624 | 0.624 | **+0.160** |
| AluYa5 sense | MAPQ ≥ 30 | 546 | **0.291** | 0.125 | 0.259 | **+0.032** |
| AluYe5 sense | MAPQ ≥ 1 | 1,719 | 0.629 | 0.480 | 0.511 | +0.118 |
| AluYe5 sense | MAPQ ≥ 30 | 699 | 0.358 | 0.207 | 0.302 | +0.056 |

Four observations make it mismapping:

**The observed fraction collapses, and the typical category's does not.** AluYa5 sense
falls 0.784 → 0.291, a drop of 0.49. The median category moves 0.318 → 0.291, a drop of
0.03.

**The depth cost tracks subfamily age**, which is the mismapping prediction and nothing
else. Pooled over all categories 86.2% of RNA ends survive MAPQ 30. AluYa5 sense keeps 23%:

| subfamily | kept at MAPQ≥30 |
|---|---|
| AluYa5 sense (youngest) | 23.0% |
| SVA_D antisense | 26.4% |
| L1PA2 sense | 26.8% |
| L1PA2 antisense | 29.2% |
| L1HS antisense | 39.2% |
| L1M3d antisense (old) | 99.5% |
| L1M2a1 sense (old) | 99.7% |
| L1M2a1 antisense (old) | 100.0% |

**Its excess over depth-matched pre-mRNA falls fivefold**, +0.160 → +0.032, to the level
of any other Alu at MAPQ ≥ 30 (Alu sense median +0.032).

**The within-intron test reproduces the collapse where depth does not collapse** — Alu
categories there keep 69–83% of their contacts and their `te_frac` still drops (AluSc5
sense 0.042 → 0.025 on 83% retention). See that section.

**Three statements from the first version do not carry over.** All three were about the
first version's null:

- "It inverts, to z = −9.53 at MAPQ ≥ 30." Against the matched null AluYa5 sense at
  MAPQ ≥ 30 is z = +14.3, like every Alu category.
- "The null is unmoved by MAPQ." The matched null moves 0.624 → 0.125, and it has to:
  filtering on MAPQ lowers per-copy counts, which moves copies into lower strata, which are
  less distal. A depth-matched reference must move with depth. The first version's null
  stayed put because it was not matched on depth.
- "Cis-restriction alone kills it (z = −0.76)." Against the matched null AluYa5 sense on
  `cisdistal` is z = +16.0 (obs 0.199, null 0.097, pre-mRNA 0.113). Its `null_fallback` is
  0.55, so that z is overstated, but the sign is not in doubt.

The case therefore rests on the observed collapse, the age-ordered depth cost, the fivefold
fall against pre-mRNA, and the within-intron reproduction. It is still demonstrable within
one library, so **no second cell line is invoked**: mismapping is a property of the
*reference* and of a subfamily's self-similarity, and the only other dataset here had
unresolved CNV (see the provenance rule). Do not re-litigate the AluYa5 hit on H1 evidence.

## Recovering the intronic copies: the within-intron control

`trans_test.py` runs on intergenic copies only, discarding 1.22 M intronic copies — 2× the
intergenic set, and in the SVA census the intronic channel carried ~107 k contacts against
intergenic's ~18 k. `within_intron_test.py` recovers them by changing the **control** rather
than the filter.

**The control is the same gene.** Each protein-coding gene's intron space splits into
TE-covered and TE-free bases. Both sit in the same transcript, compartment, expression
level and replication-timing domain, so host expression — which drives distal fraction
0.195 → 0.817 across deciles, by far the largest confound — cancels by construction instead
of needing to be matched.

This is why the genome-wide toroidal null **cannot** simply be pointed at intronic copies:
it moves anchors mostly outside the host gene, and gene bodies at high expression sit at
0.817 against a genome-wide null of ~0.66. Pooling classes against that null would
manufacture large positive z from gene-body membership alone.

**Only the host-opposite strand is counted.** For an intronic copy the channel running with
the host strand is pre-mRNA passing through, co-directionally, and swamping whatever the copy
itself produces. (`src/chrrna` quantified that asymmetry at 49× in K562; the argument here is
mechanical and does not depend on that figure, which is why no H1 equivalent is needed to
justify the design.) Since strand1 is inverted,
host-opposite means `strand1 == gene strand`, asserted on housekeeping genes. Which TE
orientation that is follows from the copy's class, so the label is derived, never chosen:

    intronic_sense copy (TE strand == gene strand)  ->  host-opposite is ANTISENSE
    intronic_anti  copy (TE strand != gene strand)  ->  host-opposite is SENSE

**The control subtracts every indexed TE copy**, not just the tested subfamily. Introns are
TE-dense; otherwise the "TE-free" control would largely be other L1/Alu/SVA and the
comparison would be TE-vs-TE.

Four within-gene references. The first two are the original ones, and they do different
jobs:

1. **`z_gene`** — the gene's own TE-free rate. Controls the host completely, but not *where
   in the gene* the copies sit.
2. **`z_shift`** — the gene's TE footprint shifted rigidly inside its own concatenated
   intron space, 200 offsets. Adds control for position within the gene (distance to TSS,
   intron rank). Same construction as `enrich_permutation.py`, eligible set narrowed from
   the chromosome to one gene's introns.

Both are ratios of sums, so neither is matched on per-copy depth. The default run now also
writes two depth-matched references, **`z_shift_std`** and **`z_free_std`** (see
"Depth-stratified" below). Those are the ones to quote for direction; the two above remain
valid for the MAPQ comparison, which rests on `te_frac`. Commands are under "Running it".


### Result (unstratified references): nothing survives either reference

These are the original two references. With depth matching (next sections) Alu turns
modestly *more distal* and L1 sits on its reference; neither reference called it.

| | MAPQ≥1 | MAPQ≥30 |
|---|---|---|
| rows | 314 | 306 |
| categories with q_gene < 0.05 | **10** | **0** |
| max z_gene | 16.37 | 3.53 (q = 0.063) |
| categories with q_shift < 0.05 | **0** | **0** |
| **passing BOTH** | **0** | **0** |

At MAPQ≥30 nothing is significant on *either* reference, not even nominally, and the
position control (`z_shift`) already rejected everything at MAPQ≥1 — the ten `q_gene`
survivors there are all explained by *where in the introns* the copies sit.

**This is the strongest of the mismapping demonstrations, because depth does not collapse.**
In the intergenic run AluYa5 lost 77% of its contacts, leaving room to argue power. Here
categories keep 69–83% and the effect vanishes anyway:

| subfamily | orient | n Q1→Q30 | kept | te_frac | z_gene |
|---|---|---|---|---|---|
| AluSc5 | sense | 4,019 → 3,344 | 83.2% | 0.042 → 0.025 | +6.38 → **+0.02** |
| AluSx1 | antisense | 72,068 → 59,694 | 82.8% | 0.034 → 0.026 | −3.53 → −12.14 |
| AluY | sense | 45,609 → 31,646 | 69.4% | 0.035 → 0.025 | +1.42 → **−8.74** |
| L1PA2 | sense | 2,556 → 985 | 38.5% | 0.074 → 0.031 | **+16.37 → +1.10** |
| L1PA6 (old) | sense | 16,168 → 11,507 | 71.2% | 0.017 → 0.016 | −13.32 → −10.50 |
| L1MA1 (old) | sense | 4,667 → 4,453 | 95.4% | 0.009 → 0.010 | −7.65 → −5.52 |

AluSc5 sense retains 83% of its contacts and lands exactly on its control rate. Old L1,
whose `te_frac` barely moves at all, stays put — the test is stable where mismapping is not
in play. That is a controlled comparison, not a power artifact. L1PA2 sense is the extreme
case: the single largest `z_gene` in the whole MAPQ≥1 table, and it evaporates. This use of
the table rests on `te_frac` itself dropping between thresholds, which does not involve the
control.

**Unstratified, the dominant signal is negative**, in every family and both orientations — TE
intron bases are *less* distal than TE-free bases of the same host gene (MAPQ≥30). The
depth-stratified rerun below shows this was the depth artefact:

| family | orient | n | median z_gene | median (te − ctl) |
|---|---|---|---|---|
| L1 | sense | 121 | −5.95 | −0.0130 |
| L1 | antisense | 113 | −4.12 | −0.0118 |
| SVA | antisense | 1 | −3.21 | −0.0283 |
| SVA | sense | 5 | −4.36 | −0.0215 |
| Alu | antisense | 33 | −3.98 | −0.0091 |
| Alu | sense | 33 | −4.04 | −0.0097 |

### Depth-stratified: the negative direction was the depth artefact

**Rerun 2026-12-02 with per-copy depth strata** (`--strata 14`, the default now; tables
`within_intron_cisdistal[_mapq30]_strat.tsv`). The two references above are ratios of sums:
`ctl_exp_frac` pools every TE-free host-opposite base of the gene, so one well-transcribed
antisense element dominates it, while TE copies are individually low-depth. That is the
structure that produced the withdrawn intergenic result. Two depth-matched references were
added:

- **`z_shift_std`**: the intron-space shift above (same draws), with each copy, observed or
  shifted, put in a stratum by its own host-opposite contact count.
- **`z_free_std`**: the depth-matched counterpart of `z_gene`. Each gene's copies are laid out
  in the gene's own TE-free intron bases (same lengths) and shifted rigidly there, then
  stratified the same way.

Pseudo-copies are always drawn inside the copy's own gene. Standardisation cells are
(host-expression bin × per-copy depth stratum), pooled across genes; the bin is the log2
density of the gene's TE-free host-opposite contacts per kb. Standardising strictly per gene
was tried first and failed `--scramble`: most (gene, shift, stratum) cells were empty
(median fallback 0.58), which flattened the shift-to-shift spread and inflated z both ways.

**Calibration (`--scramble`, 329 categories).** `z_free_std`: 0 more distal, 2 more local at
q < 0.05. `z_shift_std`: 3 and 4. Median fallback 4%. Median scramble z is slightly negative
(−0.2 to −0.7), so the references run slightly high. Like the intergenic null, that makes
"more distal" calls conservative and "more local" calls unreliable at the margin. For
comparison, the unstratified `z_gene` gives 48 / 124 under the same scramble. It was never
calibrated by this check, and it isn't now.

| MAPQ ≥ 30, by group | n | median `te_frac` | TE − depth-matched TE-free | median `z_free_std` | more distal / more local (q < 0.05) | `z_gene` more local |
|---|---|---|---|---|---|---|
| AluJ / other | 10 | 0.020 | +0.0036 | +5.2 | 6 / 0 | 9 |
| AluS | 34 | 0.025 | +0.0088 | +7.4 | 29 / 0 | 29 |
| AluY | 22 | 0.021 | +0.0082 | +1.4 | 6 / 0 | 11 |
| L1 old | 160 | 0.016 | −0.0009 | −0.3 | 7 / 0 | 125 |
| L1 mid (L1PB, L1MA) | 39 | 0.014 | −0.0017 | −0.4 | 1 / 0 | 32 |
| L1 young (L1HS, L1PA) | 35 | 0.016 | +0.0005 | +0.1 | 10 / 0 | 26 |
| SVA | 6 | 0.010 | −0.0008 | −0.1 | 0 / 0 | 5 |

Over all 306 categories, `z_gene` calls 237 "more local"; the depth-matched references call
**0** (`z_free_std` 59 more distal, `z_shift_std` 55). At MAPQ ≥ 1 it is the same: 238
"more local" on `z_gene`, 0 and 2 on the stratified references.

**Stratifying is what moves it.** The length-matched TE-free reference *without* strata
(`free_raw_mean`) sits at about 0.04–0.05, like `ctl_exp_frac`. With strata it falls to about
0.010–0.015. The median difference, 0.022, is the whole negative signal. A source's own depth
drives its cis-distal fraction inside a gene as well as between genes.

So the within-gene result now agrees with the matched intergenic one:
- **L1 RNA is as distal as TE-free sequence of the same gene and the same depth.** That holds
  for old, mid and young L1 alike.
- **Alu is modestly more distal**, and the excess shrinks with MAPQ: AluS +0.0144 → +0.0088,
  AluY +0.0186 → +0.0082 from MAPQ 1 to 30.
- **No family is more locally tethered than its host.**

The mismapping use of this table above (AluSc5, L1PA2 collapsing at MAPQ 30) rests on
`te_frac` itself and is unaffected.

## Sampling stability: the biorep split is NOT yet run here

The deposit has 4 bioreps and the machinery is in place — extract each biorep's pairs to
its own directory and pass `--arr`/`--pairs`/`--con` plus a distinct `--tag`. **It has not
been done on this dataset**, so nothing below is defended against sampling noise by
replication; the defence is depth (8 k–24 k contacts per tested category) and the shift
null. If you run it, compare `stat_frac` across shared categories.

Note what a replicate split would **not** show. Replicate agreement cannot test mismapping
— that is systematic, not stochastic, and reproduces perfectly across replicates aligned to
the same reference. MAPQ, cis-restriction and the within-gene control are what test it, all
three within this one dataset. Replicates test sampling stability, a different question.

## The karyotype is normal, and that is measured, not assumed

This matters because the per-copy screen below is a per-locus test, and an amplified region
manufactures exactly the recurrence it looks for. DNA-end density, 1 Mb bins, MAPQ≥30 on
both ends, as a multiple of the median non-empty bin (13,526 DNA ends over 2,950 bins):

| | value |
|---|---|
| max bin | **2.91×** (chr19:10–11 Mb) |
| 99th / 99.5th / 99.9th percentile | 2.22× / 2.36× / 2.55× |

No multi-Mb plateau, no abrupt drop-off — none of the amplicon signature. So
**`--exclude` is empty** and `--mask-mult 3.5` masks zero bins and drops zero source cells,
which is the correct outcome rather than a misconfiguration.

Do **not** retune `--mask-mult` down to this line's own 99th percentile (2.22×): the top
bins here are ordinary gene-dense regions (chr19, chr3:47–49 Mb), and masking them removes
real biology.

**If this stage is ever pointed at a rearranged line, name the coordinates — do not trust a
density threshold to find them.** The two failure modes squeeze from both sides: a cutoff
loose enough to spare gene-dense bins can sit *above* an amplicon's actual density and mask
nothing, while a cutoff tight enough to catch it starts eating the most transcribed regions
in the genome. Karyotype is a property of the cell line, not of the data, so it has to be
asserted from outside rather than inferred from a quantile. Masking must also be applied to
the **source** side, not just to targets: a copy inside an amplified region is the thing
generating the spurious recurrence, so excluding it as a target while still testing it as a
source does not help.

**And note what that costs in trust, not just in bins.** Copy-number inflation and
derivative-chromosome topology act directly on the readout of this assay — a genomic
distance between two ligated ends — so on a line whose CNV is not fully characterised, the
uncertainty is not confined to the masked regions. That is why this stage does not carry any
K562-derived result forward (see the provenance rule); a coordinate mask handles the part
you can see.

## Per-copy screen: clean of the karyotype, but not of the host

`per_copy_targets.py` asks the one question the aggregate tests cannot: does a *single* copy
hit a recurrent target set, as an architectural lncRNA gene would? Statistic is the
Herfindahl concentration of its DNA ends at 1 Mb, against a null preserving the copy's
cis/trans split and full distance profile and randomising only destination.

`per_copy_targets.tsv` — 123,547 cells, **162 at q_emp < 0.05 (0.13%)**, hits scattered
(most-loaded 10 Mb window holds 4 of the top 100; only 5 of the top 100 lie within 10 kb of
another). Against the *global* reach-matched null 123,062 of 123,547 cells "hit", which is
the script's own documented reason for preferring the matched-depth peer reference.

**Those 162 are not architectural-RNA candidates, because this screen has no host control.**
142 of them (88%) are intronic and only 2 intergenic — and both spatial clusters in the top
100 sit in the most highly expressed loci available to this cell type: **JARID2** introns
(chr6:15.51–15.52 Mb, a PRC2 subunit essential in hESC) and **PVT1** (chr8:128.02 Mb, the
MYC-adjacent super-enhancer lncRNA). `within_intron_test.py` exists precisely because host
expression drives distal fraction 0.195 → 0.817; the Herfindahl index is exposed to the same
confound, and the peer reference matches **depth, not host gene**. Any follow-up needs the
within-gene control ported across, not a random-copy null.

`per_copy_targets_sva.tsv` adds SVA (`--families Alu,L1,SVA`, not in the default `Alu,L1`):
**1 of 191 SVA cells** clears q_emp < 0.05 — SVA_F sense, chr6:76,743,673, 182 contacts,
z_emp 6.46 — and it too is intronic, hosted in an unnamed lncRNA (ENSG00000302959). Note
`z_emp` is computed over all rows pooled into half-log2 depth strata **regardless of
family**, so adding SVA shifts every Alu/L1 peer mean: the two tables are not row-comparable,
and the default-families one is the reference table.

## Running it

```bash
python src/hic/fetch_4dn.py get 4DNFIGDJIRV3 --out data/hic   # needs deps-3d (requests)
python src/imargi/check_pairs.py            # -> results/imargi/pairs_checks.txt
python src/imargi/extract_rna_ends.py       # -> data/imargi/
python src/imargi/extract_contacts.py       # -> data/imargi_contacts/
python src/imargi/trans_test.py --statistic distal --tag _distal       # ~8 min each, one core
python src/imargi/trans_test.py --statistic distal --min-mapq 30
python src/imargi/trans_test.py --statistic cisdistal
python src/imargi/trans_test.py --statistic cisdistal --scramble      # calibration
python src/imargi/within_intron_test.py --shifts 200 --min-ctl 100                 # ~7 min
python src/imargi/within_intron_test.py --shifts 200 --min-ctl 100 --min-mapq 30
python src/imargi/within_intron_test.py --shifts 200 --min-ctl 100 --scramble      # calibration
python src/imargi/per_copy_targets.py
```

Outputs are `trans_test_<class>[_mapqN]_<ig|gw>[_scramble]<tag>_<statistic>.tsv`, with
matching `tallies_*.npz` (stratified obs / null / reference tallies) and `percopy_*.npz`
(per-copy observed triples). The four runs above wrote
`trans_test_intergenic_ig_distal_distal.tsv` (the doubled `_distal` is tag + statistic),
`trans_test_intergenic_mapq30_ig_distal.tsv`, `trans_test_intergenic_ig_cisdistal.tsv` and
`trans_test_intergenic_ig_scramble_cisdistal.tsv`.

The tallies are keyed on class, MAPQ, null space, scramble and tag, but **not** on
statistic. They are statistic-independent by design (strata are cut on all-dclass counts),
which makes re-reducing free, but it means the MAPQ ≥ 1 `distal` and `cisdistal` runs race
on the same `.npz` unless one has a `--tag`. That is why the first command carries one.

The first version's tables (`trans_test_intergenic.tsv`, `_mapq30.tsv`, `_cisdistal.tsv`)
were made with genome-wide shifts, no strata, and GENCODE v47.
`--null-space genome --gencode data/gencode.v47.primary_assembly.annotation.gtf.gz --tag _repro`
reproduces them: `null_mean_raw` matches the old `null_mean` to within 0.0007 (median
3e-6), and `n_contacts` and `stat_frac` match in the median, with a maximum difference of
0.010. The residue is a few copies whose host class differs between the original
`te_copy_class.tsv` and a rebuild (one SVA_A copy moves between classes in
`pairs_checks.txt`).

`within_intron_test.py` writes `within_intron_<stat>[_mapqN]_strat[_scramble]<tag>.tsv` (legacy
columns plus the stratified references). `--strata 0` writes the original
`within_intron_<stat>[_mapqN]<tag>.tsv` through the same code with identical draws; with
`--gencode data/gencode.v47.primary_assembly.annotation.gtf.gz` it reproduces the committed
tables. `z_gene` and `n_contacts` match in the median; `z_shift` differs by Monte Carlo noise,
because a few copies changed class, which desynchronises the RNG stream.

Every script defaults to this dataset, so each runs bare. `--arr`, `--pairs`, `--con`
and `--tag` exist for biorep splits; `--pairs` is read for its `#chromsize` header only,
which the toroidal shift depends on, so it must match whatever `--arr` was built from.

**There is no `--out`, so a run always overwrites its table.** Do not "smoke-test" with a
reduced `--shifts` against the default paths — it silently replaces a 1000-shift null with
a 25-shift one, leaving the observed columns right and the inference wrong.

## The references, and why both

### An abundance effect large enough to swamp everything

The pre-mRNA distal fraction rises monotonically with contact count, from **0.195 in the
lowest per-gene decile to 0.817 in the highest** — a 4× range (on the cis-restricted
statistic, 0.074 → 0.421, a 6× range). Highly transcribed genes are the distal-heavy ones,
not the noise-dominated low-abundance ones. Any comparison of distal fractions not matched
on per-source depth measures expression level and nothing else.

**The first version matched on it the wrong way, twice.** The pre-mRNA lookup chose a
per-*gene* decile from a category's *total* contacts summed over all its copies, so a
category of 30,000 copies at about 3 contacts each was compared with the most heavily
transcribed genes: 95 of 337 `distal` rows were matched to the top decile, although
categories average only 2.6–11 contacts per copy (10th–90th percentile). The shift null had
the same flaw in another form. Shifted genome-wide, about half the copies landed in gene
bodies, and a contact-weighted ratio of sums is dominated by the few positions with many
contacts, so it sat at about 0.67 for every category.

Both references are now matched **per source**. Each copy, each shifted position and each
pre-mRNA window is binned by its own contact count, and the category is compared stratum by
stratum.

### Why two references

They answer different questions:

- **The matched shift null** asks: is this RNA more distal than RNA from intergenic
  positions of the same depth? Yes, for every family.
- **The matched pre-mRNA** asks: is it more distal than a real nascent transcript of the
  same depth? No, beyond ambiguous alignments.

An architectural RNA has to clear the second. Read on the shift null alone, every TE family
would look like a positive.

## Superseded: the first version's result (kept for the reasoning)

The first version ran the same statistics against the genome-wide, unstratified null and
the decile-matched pre-mRNA baseline. It found every category at or below its null — 334 of
337 on `distal` (maximum z +2.99, AluYa5 sense), 330 of 331 on `cisdistal` (maximum z
+0.03) — and concluded that "TE-derived RNA is systematically more locally tethered than
its position predicts", most extremely L1 sense:

| family | orient | `distal`: obs − pre-mRNA / obs − null | `cisdistal`: obs − pre-mRNA / obs − null |
|---|---|---|---|
| SVA | antisense | −0.023 / −0.155 | −0.091 / −0.108 |
| SVA | sense | −0.275 / −0.366 | −0.159 / −0.167 |
| Alu | antisense | −0.313 / −0.279 | −0.256 / −0.150 |
| Alu | sense | −0.288 / −0.268 | −0.262 / −0.155 |
| L1 | antisense | −0.401 / −0.343 | −0.314 / −0.154 |
| L1 | sense | −0.472 / −0.418 | −0.344 / −0.175 |

**Why it read that way.** The observed fractions (median 0.317) sit in the range of the
lowest pre-mRNA deciles (0.195–0.35), while the null sat at 0.668 for every category.
Low per-copy depth alone predicts "below the null" everywhere, which is exactly what the
table shows. The ordering inside it (L1 sense lowest, SVA antisense highest) is the one
part that survives into the matched result.

The same section also used the pre-mRNA-vs-null gap to argue that "SVA copies sit in
places where RNA is generally distal". That reasoning stands in principle: position
matching is what separates "the RNA acts at a distance" from "the copy sits somewhere RNA
is generally distal". It was applied to a null that was not matched on depth.

An internal descriptive check from before any test still holds, and agrees with the
matched result's ordering: **L1 sense is the most cis-proximal category (45.1%)** of any
measured, which is what host pre-mRNA passengers predict, and **SVA antisense is the least
(25.6%)**. Both come from this dataset. (`src/chrrna` reported a compatible L1-sense result
in K562; noted, not counted.)
