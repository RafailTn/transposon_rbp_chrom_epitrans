#!/usr/bin/env python
"""Do TE-derived RNAs contact DNA at distance more than their position predicts?

THE QUESTION. An architectural RNA acts somewhere other than where it was
transcribed. Chromatin retention (src/chrrna) and m6A competence (src/mintseq)
are necessary but very weak evidence, because pervasive nascent transcription has
both properties. This asks the discriminating question directly: of the contacts
made by RNA emanating from a TE subfamily, what fraction reach distal cis or
trans, and is that more than expected?

"More than expected" needs two separate references, because they control
different things and neither is sufficient alone:

1. THE SHIFT NULL controls for POSITION. TE copies are not randomly placed --
   Alu is isochore-biased into gene-dense open sequence, L1 the reverse -- and
   contact geometry varies enormously across the genome. A rigid toroidal shift
   of each subfamily's copies, one offset per chromosome, preserves copy spacing
   and asks: if these copies sat elsewhere, would RNA from those positions look
   equally distal? Same construction as enrich_permutation.py and
   te_tss_contacts.py.

2. THE PRE-mRNA BASELINE controls for the SCALE of the answer. Nascent
   pre-mRNA is the canonical locally-tethered RNA: transcribed, chromatin-bound,
   and doing nothing architectural. It defines what "acts locally" looks like in
   this library. Introns of protein-coding genes, sense strand.

THE CONFOUND THAT MATTERS MOST. A high trans fraction is also what NOISE looks
like -- ambient and random ligations are trans-dominated, so any low-abundance
source drifts toward trans for purely technical reasons. Comparing SVA antisense
(8 k contacts) against pre-mRNA (millions) unstratified would be measuring
abundance, not biology. The baseline is therefore reported per contact-count
decile, and each TE category is compared against the decile it belongs to.

STATISTIC -- AND WHY THE DEFAULT IS NOT THE TEST FOR SPREADING. --statistic
distal pools cis-distal AND trans into one fraction. That was the first thing
run here and it answers "is this RNA non-local at all", but it is the wrong
question for the architectural hypothesis people actually mean. Xist, Airn and
Kcnq1ot1 all act in CIS: they spread along the chromosome they were transcribed
from and do essentially nothing in trans. Trans-acting architectural RNA is the
rare exception, not the model.

That matters numerically, not just conceptually. Over TE-anchored contacts this
library is 56.9% trans, 9.6% cis-distal, 33.5% cis-proximal, so the pooled
statistic is roughly six parts trans to one part cis-distal: a cis-spreading
signal can move a long way
without shifting it, and the channel doing the shifting is the one where ambient
ligation lives. --statistic cisdistal conditions on the RNA having stayed on its
own chromosome -- cis-distal / (cis-proximal + cis-distal) -- which targets the
spreading hypothesis and drops the noise-dominated compartment from the
denominator entirely.

The shifts do not depend on the statistic, so the raw dclass tallies are dumped
to tallies_<class>.npz and any reduction can be re-derived without rerunning.

INTERGENIC COPIES ONLY, by default. A TE inside a gene inherits the host's
contact profile wholesale; see 08_partition_copies.py.

STRAND. check_pairs.py measured that strand1 is INVERTED relative to transcript
strand on this library. That is re-derived here from the stored raw strand and
asserted, never assumed -- getting it backwards swaps sense and antisense, which
is the entire question.

ABUNDANCE MATCHING -- WHY THE FIRST VERSION'S REFERENCES WERE WRONG. The
distal fraction of a source rises steeply with how many contacts it makes
(pre-mRNA genes: 0.195 in the lowest decile to 0.817 in the highest). The first
version matched on the wrong unit in both references:

  * the pre-mRNA decile was looked up with a category's TOTAL contacts (summed
    over hundreds of copies) against PER-GENE totals. A typical intergenic copy
    makes ~5 contacts, yet 95 of 337 categories were scored against the top
    gene decile -- an expectation set by the most transcribed genes in the cell;
  * the shift null moved intergenic copies anywhere on the chromosome, so about
    half landed in gene bodies, and its ratio-of-sums was dominated by the few
    shifted copies landing in highly transcribed genes. null_mean came out ~0.67
    for EVERY category while the observed fractions (0.19-0.43) sat exactly in
    the low-abundance pre-mRNA range.

Low per-copy abundance alone therefore predicted "below null" everywhere, which
is what was reported as "TE RNA is more locally tethered than its position
predicts". This version fixes both:

  * --null-space intergenic (default): copies are shifted inside the
    concatenated INTERGENIC space of their chromosome (genome minus every
    GENCODE gene record, any biotype, both strands -- the same definition that
    made them `intergenic`), one rigid offset per (chromosome, shift). Same
    construction as Eligible.shift in src/enrich_permutation.py.
    --null-space genome reproduces the first version's draws exactly (same RNG
    sequence), so its null_mean_raw column equals the old null_mean.
  * Every copy, observed or shifted, is put in an ABUNDANCE STRATUM by its own
    contact count in that orientation channel (log2 bins: 0, 1, 2-3, 4-7, ...;
    all dclasses, so strata do not depend on --statistic and the tallies stay
    statistic-independent). The null is DIRECTLY STANDARDISED: per shift, the
    null fraction in each stratum is weighted by the observed category's
    denominator in that stratum. Observed and null are then compared at the same
    per-copy abundance. Strata where the null has no mass are reported as
    w_unmatched and left out of both sides (stat_frac_matched).
  * The pre-mRNA reference is matched per SOURCE, not per category: protein-
    coding introns (sense channel) are tiled into --ref-window bp windows, each
    window is a source stratified exactly like a copy, and premrna_ref is the
    same direct standardisation over those windows. It is a SCALE reference,
    not a null: on a synthetic fixture where TE copies were pure intergenic
    background (no TE effect at all), obs - premrna_ref still came out ~ -0.1,
    because a pre-mRNA window with few contacts still sits inside a
    transcribed gene. Inference comes from the matched shift null (z, q, q_lo).

CALIBRATION. --scramble relocates the observed anchors once, by a draw from the
same null, before anything is counted. The observed arm is then itself a null
draw and the truth is exactly zero, so a correctly specified test gives no
q < 0.05 in either direction. Run it after any change to the null.

Usage: trans_test.py [--shifts N] [--class CLASS] [--min-contacts N]
                     [--statistic S] [--min-mapq N] [--null-space {intergenic,genome}]
                     [--strata N] [--ref-window BP] [--scramble] [--gencode GTF]
"""
import argparse
import gzip
import json
import os
import subprocess
import sys
from collections import defaultdict

import numpy as np

PROJ = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
ARR = os.path.join(PROJ, "data", "imargi")
PAIRS = os.path.join(PROJ, "data", "hic", "4DNFIGDJIRV3.pairs.gz")
KEY = os.path.join(PROJ, "data", "chrrna", "te_copy_key.tsv")
CLS = os.path.join(PROJ, "data", "chrrna", "te_copy_class.tsv")
# Project-relative, and the SAME release 08_partition_copies.py classed the
# copies against (src/chrrna/README.md), so "intergenic" and the intron baseline
# come from one annotation. Override with --gencode. The committed tables up to
# the abundance-matching rework were built from
# ~/Downloads/hg38/gencode.v47.primary_assembly.annotation.gtf.gz; pass that
# path to reproduce them exactly.
GENCODE = os.path.join(PROJ, "data", "gencode.v48.annotation.gtf.gz")
OUT = os.path.join(PROJ, "results", "imargi")

# Measured by check_pairs.py on this file: strand1 is inverted, so an RNA end
# whose alignment strand MATCHES a TE's annotated strand came from the antisense
# transcript. Asserted below against housekeeping genes.
STRAND1_INVERTED = True
STAT = "distal"                 # set from --statistic in main()
HOUSEKEEPING = [("GAPDH", "chr12", 6534517, 6538371, "+"),
                ("RPL13A", "chr19", 49487608, 49492308, "+"),
                ("ACTB", "chr7", 5527151, 5530601, "-"),
                ("EEF1A1", "chr6", 73515750, 73523797, "-")]


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--shifts", type=int, default=1000)
    p.add_argument("--class", dest="klass", default="intergenic")
    p.add_argument("--min-contacts", type=int, default=200)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--arr", default=ARR,
                   help="directory of per-chromosome RNA-end .npz. Point at a "
                        "per-replicate extraction to split the data.")
    p.add_argument("--pairs", default=PAIRS,
                   help="pairs file the --arr extraction came from. Read for its "
                        "#chromsize header ONLY, which the toroidal shift needs; "
                        "must be the same file, or the null shifts against "
                        "lengths the arrays do not share.")
    p.add_argument("--tag", default="",
                   help="suffix for output filenames, so runs on different "
                        "--arr do not overwrite each other.")
    p.add_argument("--min-mapq", type=int, default=0,
                   help="drop RNA ends whose own MAPQ is below this. The 4DN "
                        "pipeline kept MAPQ>=1, so mismapped repeat reads are "
                        "present by design; raising this is the test for "
                        "whether a distal signal is really mismapping. Costs "
                        "depth on exactly the young subfamilies it protects.")
    p.add_argument("--gencode", default=GENCODE,
                   help="GENCODE GTF: gene records define the intergenic shift "
                        "space, protein-coding introns the pre-mRNA reference")
    p.add_argument("--null-space", choices=("intergenic", "genome"),
                   default="intergenic",
                   help="where copies are shifted. intergenic (default) keeps "
                        "them in the class they were selected from; genome is "
                        "the first version's null, kept to show the difference")
    p.add_argument("--strata", type=int, default=14,
                   help="abundance strata: 0 contacts, then log2 bins 1, 2-3, "
                        "4-7, ...; the last bin is open-ended. 1 disables "
                        "stratification (the first version's ratio of sums)")
    p.add_argument("--ref-window", type=int, default=1000,
                   help="bp per pre-mRNA intron window for the per-source "
                        "reference")
    p.add_argument("--scramble", action="store_true",
                   help="calibration: relocate the observed anchors once by a "
                        "null draw before counting; no q < 0.05 should result")
    p.add_argument("--statistic", choices=("distal", "cisdistal", "trans"),
                   default="distal",
                   help="which reduction of the dclass triple to test. "
                        "distal = (cis-distal+trans)/all, the pooled default. "
                        "cisdistal = cis-distal/(cis-prox+cis-distal) -- the "
                        "CIS-RESTRICTED statistic, which is the right one for "
                        "a Xist-like spreading hypothesis: it asks how far the "
                        "RNA reached GIVEN that it stayed on its own "
                        "chromosome, and drops the trans channel entirely. "
                        "trans = trans/all. See STATISTIC in the module "
                        "docstring for why the default is not the right test "
                        "for cis spreading.")
    return p.parse_args()


def reduce_stat(t, stat=None):
    """(..., 3) tally over dclass -> (numerator, denominator) for `stat`.

    `stat` defaults to the module-level STAT set from --statistic. It is an
    explicit argument so within_intron_test.py can import this rather than
    reimplement it -- the reduction must agree across every script here, for
    the same reason the searchsorted overlap idiom must.

    dclass is 0 cis-proximal (<=1 Mb), 1 cis-distal, 2 trans. Every statistic
    here is one ratio of sums over that axis, and NOTHING upstream of this
    function depends on which -- obs, null and the pre-mRNA baseline all carry
    the full triple. That is deliberate: the pooled default turned out to be
    the wrong question (see docstring), and re-deriving a different one must
    not cost another hour-long run.
    """
    stat = STAT if stat is None else stat
    if stat == "distal":
        return t[..., 1] + t[..., 2], t.sum(-1)
    if stat == "trans":
        return t[..., 2], t.sum(-1)
    # cisdistal: the trans channel is excluded from the denominator, not just
    # the numerator. Trans is 61% of this library and is where ambient
    # ligation lives, so conditioning on cis both targets the hypothesis and
    # removes the dominant noise compartment.
    return t[..., 1], t[..., 0] + t[..., 1]


def chromsizes(pairs=PAIRS):
    """From the pairs header -- same file the arrays came from, so they cannot
    disagree about chromosome length, which the toroidal shift depends on."""
    out = subprocess.run("zcat %s | head -400 | grep '^#chromsize'" % pairs,
                         shell=True, capture_output=True, text=True).stdout
    d = {}
    for ln in out.splitlines():
        f = ln.split()
        if len(f) >= 3:
            d[f[1]] = int(f[2])
    if not d:
        sys.exit("no #chromsize lines in the pairs header")
    return d


def merge(iv):
    if not iv:
        return []
    iv.sort()
    o = [list(iv[0])]
    for a, b in iv[1:]:
        if a <= o[-1][1] + 1:
            o[-1][1] = max(o[-1][1], b)
        else:
            o.append([a, b])
    return o


def read_gencode_introns(path=GENCODE):
    """Per-gene intron intervals for protein-coding genes: gene span minus that
    gene's own merged exons. Per gene, not globally merged, so the baseline keeps
    per-source contact counts and can be stratified by abundance."""
    span, ex = {}, defaultdict(list)
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            f = line.split("\t", 9)
            if len(f) < 9 or f[2] not in ("gene", "exon"):
                continue
            if 'gene_type "protein_coding"' not in f[8]:
                continue
            a = f[8]
            i = a.find('gene_id "')
            if i < 0:
                continue
            gid = a[i + 9:a.find('"', i + 9)]
            if f[2] == "gene":
                span[gid] = (f[0], int(f[3]), int(f[4]), f[6])
            else:
                ex[gid].append((int(f[3]), int(f[4])))
    out = defaultdict(list)          # chrom -> (start, end, plus)
    for gid, (c, s, e, st) in span.items():
        introns, prev = [], s
        for a, b in merge(ex.get(gid, [])):
            if a > prev:
                introns.append((prev, a - 1))
            prev = max(prev, b + 1)
        if prev <= e:
            introns.append((prev, e))
        if introns:
            out[c].append((introns, st == "+"))
    return out


def read_anchors(klass):
    keep = {}
    with open(CLS) as fh:
        next(fh)
        for line in fh:
            g, c = line.rstrip("\n").split("\t")
            keep[g] = c
    per = defaultdict(lambda: ([], [], [], []))
    with open(KEY) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 7 or keep.get(f[0]) != klass:
                continue
            a = per[f[3]]
            a[0].append(int(f[4])); a[1].append(int(f[5]))
            a[2].append(f[6] == "+"); a[3].append("%s|%s" % (f[2], f[1]))
    return per


class Chrom:
    """Prefix sums over (read_strand, dclass), so counting contacts inside any
    interval is two array lookups instead of a scan. This is what makes 1000
    shifts affordable."""

    def __init__(self, path, min_mapq=0):
        z = np.load(path)
        pos = z["pos"].astype(np.int64)
        strand, dclass = z["strand"], z["dclass"]
        if min_mapq:
            if "mapq" not in z:
                sys.exit("--min-mapq needs mapq in the arrays; re-run "
                         "extract_rna_ends.py (it now stores mapq/mapq_dna)")
            # Filter on the RNA end's MAPQ. A mismapped RNA end puts the anchor
            # in the wrong place while its DNA end stays correct, which reads as
            # a distal contact -- see extract_rna_ends.py. Dropping rows before
            # the cumsum keeps `pos` sorted, which counts() depends on.
            keep = z["mapq"] >= min_mapq
            pos, strand, dclass = pos[keep], strand[keep], dclass[keep]
        self.pos = pos
        code = strand.astype(np.int64) * 3 + dclass.astype(np.int64)
        # int32: counts per chromosome max out around 2e7, and int64 here would
        # cost ~1 GB on chr1 for no benefit.
        self.cum = np.zeros((6, self.pos.size + 1), np.int32)
        for c in range(6):
            np.cumsum(code == c, dtype=np.int32, out=self.cum[c, 1:])

    def counts(self, start, end):
        """-> (6, n_intervals) contact counts, one column per interval."""
        lo = np.searchsorted(self.pos, start, side="left")
        hi = np.searchsorted(self.pos, end, side="right")
        return self.cum[:, hi] - self.cum[:, lo]


def orient_rows(plus):
    """Row indices into the 6 codes giving (same-strand, opp-strand) triples.

    code = read_strand*3 + dclass, read_strand 1 == '+'. For a '+' anchor the
    same-strand reads are codes 3..5; for a '-' anchor they are 0..2.
    """
    same = np.where(plus, 3, 0)
    opp = np.where(plus, 0, 3)
    return same, opp


def tally(cnt, plus, groups, ngroup):
    """cnt (6,n) -> per-group (ngroup, 2, 3): [same|opp] x dclass."""
    same, opp = orient_rows(plus)
    out = np.zeros((ngroup, 2, 3), np.int64)
    idx = np.arange(cnt.shape[1])
    for d in range(3):
        s = cnt[same + d, idx]
        o = cnt[opp + d, idx]
        out[:, 0, d] = np.bincount(groups, weights=s, minlength=ngroup).astype(np.int64)
        out[:, 1, d] = np.bincount(groups, weights=o, minlength=ngroup).astype(np.int64)
    return out


def read_gene_spans(path=GENCODE):
    """chrom -> merged 1-based inclusive spans of EVERY gene record, any biotype,
    either strand. This is the genic space 08_partition_copies.py tests copies
    against, so its complement is exactly where an `intergenic` copy can sit."""
    raw = defaultdict(list)
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            f = line.split("\t", 5)
            if len(f) > 4 and f[2] == "gene":
                raw[f[0]].append((int(f[3]), int(f[4])))
    if not raw:
        sys.exit("no gene records in %s" % path)
    return {c: merge(v) for c, v in raw.items()}


def intergenic_segments(spans, L):
    """[1, L] minus merged gene spans -> (starts, ends), 1-based inclusive."""
    s, prev = [], 1
    e = []
    for a, b in spans:
        if a > prev:
            s.append(prev)
            e.append(min(a - 1, L))
        prev = max(prev, b + 1)
        if prev > L:
            break
    if prev <= L:
        s.append(prev)
        e.append(L)
    return np.array(s, np.int64), np.array(e, np.int64)


class FlatSpace:
    """Disjoint 1-based segments of one chromosome, concatenated into a flat
    coordinate [0, total). The single-chromosome form of Eligible in
    src/enrich_permutation.py: a rigid shift is one offset added mod total to
    every copy's flat start, so the spacing between copies -- measured inside
    the eligible space -- is preserved and only the phase is random."""

    def __init__(self, seg_s, seg_e):
        self.s = np.asarray(seg_s, np.int64)
        self.l = np.asarray(seg_e, np.int64) - self.s + 1
        self.cum = np.cumsum(self.l)
        self.off = self.cum - self.l
        self.total = int(self.cum[-1]) if self.cum.size else 0

    def inside(self, pos):
        if self.total == 0:
            return np.zeros(pos.size, bool)
        j = np.searchsorted(self.s, pos, side="right") - 1
        jc = np.clip(j, 0, self.s.size - 1)
        return (j >= 0) & (pos < self.s[jc] + self.l[jc])

    def to_flat(self, pos):
        """Genomic -> flat, ONLY for positions inside a segment (raises
        otherwise, rather than silently snapping a gap position onto the
        preceding segment, which is the bug Eligible.to_flat once had)."""
        ok = self.inside(pos)
        if not ok.all():
            raise ValueError("%d positions outside the flat space" % (~ok).sum())
        j = np.searchsorted(self.s, pos, side="right") - 1
        return self.off[j] + (pos - self.s[j])

    def to_genomic(self, flat):
        k = np.searchsorted(self.cum, flat, side="right")
        return self.s[k] + (flat - self.off[k])


def stratum(n, S):
    """Abundance stratum of a source from its contact count: 0 for none, then
    log2 bins (1, 2-3, 4-7, ...), the last bin open-ended."""
    n = np.asarray(n)
    s = np.zeros(n.shape, np.int64)
    pos = n > 0
    if pos.any():
        s[pos] = np.minimum(np.floor(np.log2(n[pos])).astype(np.int64) + 1, S - 1)
    return s


def tally_strat(cnt, plus, groups, ngroup, S):
    """cnt (6,n) -> per-group (ngroup, 2, S, 3): [same|opp] x stratum x dclass,
    plus the per-copy triples (n, 2, 3). Summing axis 2 gives tally()."""
    same, opp = orient_rows(plus)
    idx = np.arange(cnt.shape[1])
    out = np.zeros((ngroup, 2, S, 3), np.int64)
    per = np.zeros((cnt.shape[1], 2, 3), np.int64)
    for oi, base in enumerate((same, opp)):
        t = np.stack([cnt[base + d, idx] for d in range(3)], axis=1).astype(np.int64)
        per[:, oi] = t
        g = groups * S + stratum(t.sum(1), S)
        for d in range(3):
            out[:, oi, :, d] = np.bincount(
                g, weights=t[:, d], minlength=ngroup * S).reshape(ngroup, S)
    return out, per


def premrna_windows(introns_c, W):
    """Protein-coding introns of one chromosome -> fixed W-bp windows
    (starts, ends, plus), 1-based inclusive; a remainder shorter than W at the
    end of an intron is dropped so every source has the same footprint."""
    a, b, pl = [], [], []
    for iv, plus in introns_c:
        for x, y in iv:
            a.append(x); b.append(y); pl.append(plus)
    if not a:
        z = np.empty(0, np.int64)
        return z, z, np.empty(0, bool)
    a = np.array(a, np.int64); b = np.array(b, np.int64); pl = np.array(pl, bool)
    nw = (b - a + 1) // W
    k = nw > 0
    a, nw, pl = a[k], nw[k], pl[k]
    rep = np.repeat(np.arange(a.size), nw)
    within = np.arange(int(nw.sum())) - np.repeat(np.cumsum(nw) - nw, nw)
    ws = a[rep] + within * W
    return ws, ws + W - 1, pl[rep]


def standardise(o, null=None, ref=None):
    """Direct standardisation of one category.

    o:    (S, 3) observed stratum x dclass tally.
    null: (K, S, 3) shifted tallies, or None.
    ref:  (S, 3) pre-mRNA window tally, or None.

    Weights are the observed statistic-denominator per stratum, restricted to
    strata where the reference has mass; obs and reference fractions are then
    weighted the same way, so they are compared at equal per-copy abundance.
    """
    onum, oden = reduce_stat(o)
    out = {"frac_all": onum.sum() / oden.sum() if oden.sum() else float("nan")}
    tot = oden.sum()
    if null is not None:
        nnum, nden = reduce_stat(null)                    # (K, S)
        pnum, pden = nnum.sum(0), nden.sum(0)
        M = (oden > 0) & (pden > 0)
        out["w_unmatched"] = float(oden[~M].sum() / tot) if tot else float("nan")
        if M.any():
            w = oden[M] / oden[M].sum()
            fpool = pnum[M] / pden[M]
            nd = nden[:, M]
            with np.errstate(divide="ignore", invalid="ignore"):
                fk = np.where(nd > 0, nnum[:, M] / np.where(nd > 0, nd, 1), fpool[None, :])
            out["null_k"] = fk @ w
            out["fallback"] = float(((nd == 0) * w[None, :]).sum() / nd.shape[0])
            out["frac_matched"] = float(onum[M].sum() / oden[M].sum())
        # Unstratified null exactly as the first version computed it: the mean
        # over shifts of each shift's own ratio of sums (not one pooled ratio).
        tnum, tden = nnum.sum(1), nden.sum(1)
        okk = tden > 0
        out["null_raw"] = float((tnum[okk] / tden[okk]).mean()) if okk.any() else float("nan")
    if ref is not None:
        rnum, rden = reduce_stat(ref)
        M2 = (oden > 0) & (rden > 0)
        out["w_unmatched_ref"] = float(oden[~M2].sum() / tot) if tot else float("nan")
        out["ref"] = (float((oden[M2] / oden[M2].sum()) @ (rnum[M2] / rden[M2]))
                      if M2.any() else float("nan"))
    return out


def bh_q(ps):
    """BH over the finite entries of a list; returns a list aligned to ps."""
    q = [float("nan")] * len(ps)
    idx = sorted((p, i) for i, p in enumerate(ps) if p == p)
    m, prev = len(idx), 1.0
    for rank in range(m - 1, -1, -1):
        p, i = idx[rank]
        prev = min(prev, p * m / (rank + 1))
        q[i] = prev
    return q



def main():
    global STAT
    from math import erfc, sqrt
    a = parse_args()
    STAT = a.statistic
    S = max(1, a.strata)
    os.makedirs(OUT, exist_ok=True)
    sizes = chromsizes(a.pairs)
    anchors = read_anchors(a.klass)
    if not anchors:
        sys.exit("no copies in class %s" % a.klass)
    introns = read_gencode_introns(a.gencode)
    spans = read_gene_spans(a.gencode) if a.null_space == "intergenic" else None
    if a.null_space == "intergenic" and a.klass != "intergenic":
        print("WARNING: --null-space intergenic with --class %s shifts %s copies "
              "into intergenic space; the null is then class-MISmatched" % (a.klass, a.klass))

    subs = sorted({s for v in anchors.values() for s in v[3]})
    sidx = {s: i for i, s in enumerate(subs)}
    ns = len(subs)
    print("class=%s  %d subfamilies  %d shifts  null-space=%s  strata=%d%s"
          % (a.klass, ns, a.shifts, a.null_space, S,
             "  SCRAMBLED (calibration run)" if a.scramble else ""), flush=True)

    obs = np.zeros((ns, 2, S, 3), np.int64)
    null = np.zeros((a.shifts, ns, 2, S, 3), np.int64)
    ref = np.zeros((S, 3), np.int64)
    ref_n = np.zeros(S, np.int64)                # windows per stratum (sense channel)
    ncopy = defaultdict(set)
    hk = defaultdict(lambda: [0, 0])
    pc_chrom, pc_st, pc_en, pc_sub, pc_plus, pc_t = [], [], [], [], [], []
    n_dropped = n_kept = 0
    roundtrip_checked = False
    rng = np.random.default_rng(a.seed)

    chroms = sorted(f[:-4] for f in os.listdir(a.arr) if f.endswith(".npz"))
    for c in chroms:
        if c not in sizes:
            continue
        ch = Chrom(os.path.join(a.arr, "%s.npz" % c), a.min_mapq)
        L = sizes[c]

        # --- strand assertion, on housekeeping genes ---
        for g, gc, gs, ge, gstr in HOUSEKEEPING:
            if gc != c:
                continue
            cnt = ch.counts(np.array([gs]), np.array([ge]))[:, 0]
            hk[g][0] = int(cnt[3:].sum())      # read '+'
            hk[g][1] = int(cnt[:3].sum())      # read '-'

        # --- pre-mRNA reference: intron WINDOWS (per-source), sense channel ---
        ws, we, wpl = premrna_windows(introns.get(c, []), a.ref_window)
        if ws.size:
            cnt = ch.counts(ws, we)
            # Sense transcript = strand1 opposite (library inverted).
            row = np.where(wpl, 0, 3) if STRAND1_INVERTED else np.where(wpl, 3, 0)
            ix = np.arange(ws.size)
            t = np.stack([cnt[row + d, ix] for d in range(3)], axis=1).astype(np.int64)
            k = stratum(t.sum(1), S)
            for d in range(3):
                ref[:, d] += np.bincount(k, weights=t[:, d], minlength=S).astype(np.int64)
            ref_n += np.bincount(k, minlength=S)

        st, en, plus, sub = anchors[c]
        st = np.array(st, np.int64); en = np.array(en, np.int64)
        plus = np.array(plus, bool)
        grp = np.array([sidx[s] for s in sub], np.int64)
        ln = en - st

        space = None
        if a.null_space == "intergenic":
            space = FlatSpace(*intergenic_segments(spans.get(c, np.empty((0, 2))), L))
            ok = space.inside(st)
            n_dropped += int((~ok).sum())
            # A copy the null cannot place must not count toward the observed
            # total either -- same rule as enrich_permutation.py.
            st, en, plus, grp, ln = st[ok], en[ok], plus[ok], grp[ok], ln[ok]
            sub = [s_ for s_, k_ in zip(sub, ok) if k_]
            fst = space.to_flat(st) if st.size else st
            if st.size and not roundtrip_checked:
                rt = space.to_genomic(fst)
                print("  flat round-trip on %s: %s" % (
                    c, "PASS" if np.array_equal(rt, st) else "FAIL"), flush=True)
                if not np.array_equal(rt, st):
                    sys.exit("flat<->genomic round-trip failed")
                roundtrip_checked = True
        n_kept += st.size

        def draw():
            """One rigid relocation of this chromosome's anchors."""
            if a.null_space == "genome":
                off = rng.integers(0, L)
                s2 = (st - 1 + off) % L + 1
            else:
                if space.total == 0 or st.size == 0:
                    return st, en
                off = rng.integers(0, space.total)
                s2 = space.to_genomic((fst + off) % space.total)
            return s2, np.minimum(s2 + ln, L)      # clip the few that run off the end

        if a.scramble:
            st, en = draw()

        for s_, i_ in zip(sub, range(len(sub))):
            ncopy[s_].add((c, int(st[i_])))

        o, per = tally_strat(ch.counts(st, en), plus, grp, ns, S)
        obs += o
        pc_chrom += [c] * st.size
        pc_st.append(st); pc_en.append(en); pc_sub.append(grp); pc_plus.append(plus)
        pc_t.append(per.astype(np.int32))

        for k in range(a.shifts):
            s2, e2 = draw()
            null[k] += tally_strat(ch.counts(s2, e2), plus, grp, ns, S)[0]
        del ch
        print("  %s done" % c, flush=True)

    if a.null_space == "intergenic":
        print("anchors: %d kept, %d dropped (start outside this GENCODE's intergenic "
              "space -- a different release than the one that classed them?)"
              % (n_kept, n_dropped))

    # --- strand assertion ---
    GSTR = dict(GAPDH="+", RPL13A="+", ACTB="-", EEF1A1="-")
    # Genes with no coverage cannot vote; counting them would fail every
    # '-'-strand gene by default (0 > 0 is False).
    covered = {g: v for g, v in hk.items() if sum(v) > 0}
    bad = [g for g, (gp, gm) in covered.items()
           if (gp > gm) == (GSTR[g] == "+")]
    if len(covered) < 2:
        sys.exit("strand assertion impossible: %d housekeeping genes covered"
                 % len(covered))
    if bad:
        sys.exit("strand assertion FAILED for %s -- the convention differs from "
                 "what check_pairs.py measured; do not trust sense/antisense" % bad)
    print("strand assertion ok (strand1 inverted; %d/%d housekeeping genes agree)"
          % (len(covered), len(GSTR)))

    LBL = ("antisense", "sense") if STRAND1_INVERTED else ("sense", "antisense")
    space_tag = {"intergenic": "ig", "genome": "gw"}[a.null_space]
    stem = "%s%s_%s%s%s" % (a.klass, "_mapq%d" % a.min_mapq if a.min_mapq else "",
                            space_tag, "_scramble" if a.scramble else "", a.tag)

    # Tallies are statistic-independent (strata are cut on all-dclass counts),
    # so any other reduction is a seconds-long re-read rather than a rerun.
    tally_path = os.path.join(OUT, "tallies_%s.npz" % stem)
    np.savez_compressed(
        tally_path, obs=obs, null=null, ref=ref, ref_n=ref_n,
        subs=np.array(subs), labels=np.array(LBL),
        ncopy=np.array([len(ncopy[s]) for s in subs]),
        shifts=a.shifts, seed=a.seed, strata=S, null_space=a.null_space,
        ref_window=a.ref_window)
    pc_path = os.path.join(OUT, "percopy_%s.npz" % stem)
    np.savez_compressed(
        pc_path, chrom=np.array(pc_chrom),
        start=np.concatenate(pc_st) if pc_st else np.empty(0, np.int64),
        end=np.concatenate(pc_en) if pc_en else np.empty(0, np.int64),
        sub=np.concatenate(pc_sub) if pc_sub else np.empty(0, np.int64),
        plus=np.concatenate(pc_plus) if pc_plus else np.empty(0, bool),
        triples=np.concatenate(pc_t) if pc_t else np.empty((0, 2, 3), np.int32),
        subs=np.array(subs), labels=np.array(LBL))
    print("wrote %s (stratified obs/null/ref tallies)\nwrote %s (per-copy observed "
          "[channel x dclass] triples)" % (tally_path, pc_path), flush=True)

    rows = []
    for s, i in sidx.items():
        fam, name = s.split("|")
        for oi in (0, 1):
            o = obs[i, oi]                               # (S, 3)
            onum, oden = reduce_stat(o)
            n = int(oden.sum())
            if n < a.min_contacts:
                continue
            r = standardise(o, null[:, i, oi], ref)
            if "null_k" not in r:
                continue
            nf = r["null_k"]
            f = r["frac_matched"]
            mu, sd = float(nf.mean()), float(nf.std(ddof=1))
            z = (f - mu) / sd if sd > 0 else float("nan")
            rows.append(dict(
                subfamily=name, family=fam, orientation=LBL[oi],
                n_copies=len(ncopy[s]), n_contacts=n, n_all=int(o.sum()),
                contacts_per_copy=n / max(len(ncopy[s]), 1), statistic=STAT,
                stat_frac=r["frac_all"], stat_frac_matched=f,
                null_mean_raw=r["null_raw"], null_mean=mu, null_sd=sd, z=z,
                p_emp=(1 + int((nf >= f).sum())) / (len(nf) + 1),
                p_emp_lo=(1 + int((nf <= f).sum())) / (len(nf) + 1),
                p_z=0.5 * erfc(z / sqrt(2)) if z == z else float("nan"),
                p_z_lo=0.5 * erfc(-z / sqrt(2)) if z == z else float("nan"),
                premrna_ref=r["ref"], w_unmatched=r["w_unmatched"],
                null_fallback=r["fallback"],
                w_unmatched_ref=r["w_unmatched_ref"]))
    for key, qk in (("p_z", "q"), ("p_z_lo", "q_lo")):
        for r, qq in zip(rows, bh_q([r[key] for r in rows])):
            r[qk] = qq

    rows.sort(key=lambda r: -r["z"] if r["z"] == r["z"] else 1e9)
    cols = ["subfamily", "family", "orientation", "n_copies", "n_contacts",
            "n_all", "contacts_per_copy", "statistic", "stat_frac",
            "stat_frac_matched", "null_mean_raw", "null_mean", "null_sd", "z",
            "p_emp", "p_z", "q", "p_emp_lo", "p_z_lo", "q_lo", "premrna_ref",
            "w_unmatched", "null_fallback", "w_unmatched_ref"]
    # n_contacts is the STATISTIC's denominator, n_all every contact on the
    # copies; they differ for --statistic cisdistal, where trans is excluded.
    # null_mean_raw is the unstratified ratio of sums (the first version's
    # null_mean when --null-space genome). z / q test UPWARD departure
    # (distal-enriched); q_lo tests the "more local than expected" direction.
    path = os.path.join(OUT, "trans_test_%s_%s.tsv" % (stem, STAT))
    with open(path, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(
                ("%.6g" % r[c]) if isinstance(r[c], float) else str(r.get(c, ""))
                for c in cols) + "\n")

    rnum, rden = reduce_stat(ref)
    print("\npre-mRNA reference by per-window abundance stratum (%d bp windows, "
          "sense channel), %s fraction:" % (a.ref_window, STAT))
    for k in range(S):
        if ref_n[k]:
            lo = 0 if k == 0 else 2 ** (k - 1)
            hi = "inf" if k == S - 1 else ("0" if k == 0 else str(2 ** k - 1))
            print("  contacts [%6d, %5s]  %9d windows  %s=%s"
                  % (lo, hi, ref_n[k], STAT,
                     "%.3f" % (rnum[k] / rden[k]) if rden[k] else "n/a"))
    print("\nwrote %s  (%d rows)" % (path, len(rows)))

    def med(v):
        v = [x for x in v if x == x]
        return float(np.median(v)) if v else float("nan")
    print("\nfamily medians:   (obs - matched null)   (obs - matched pre-mRNA)   "
          "unmatched weight")
    for fam in ("SVA", "Alu", "L1"):
        for o_ in ("antisense", "sense"):
            g = [r for r in rows if r["family"] == fam and r["orientation"] == o_]
            if g:
                print("  %-4s %-9s n=%3d   %+8.3f   %+8.3f   %.3f" % (
                    fam, o_, len(g),
                    med([r["stat_frac_matched"] - r["null_mean"] for r in g]),
                    med([r["stat_frac"] - r["premrna_ref"] for r in g]),
                    med([r["w_unmatched"] for r in g])))
    nup = sum(1 for r in rows if r.get("q", 1) < 0.05)
    nlo = sum(1 for r in rows if r.get("q_lo", 1) < 0.05)
    print("\nq < 0.05: %d distal-enriched, %d more-local-than-null (of %d)"
          % (nup, nlo, len(rows)))
    if a.scramble and (nup or nlo):
        print("  !! --scramble should give ZERO in both directions -- the null is "
              "miscalibrated; do not interpret the real run")
    print("\ntop by z (%s more than abundance-matched position predicts):" % STAT)
    print("  %-10s %-10s %-5s %8s %9s %6s %8s %8s %8s %9s %9s"
          % ("subfam", "orient", "fam", "copies", "contacts", "c/copy",
             STAT[:8], "null_mu", "premrna", "z", "q"))
    for r in rows[:15]:
        print("  %-10s %-10s %-5s %8d %9d %6.1f %8.3f %8.3f %8.3f %9.2f %9.2g"
              % (r["subfamily"], r["orientation"], r["family"], r["n_copies"],
                 r["n_contacts"], r["contacts_per_copy"], r["stat_frac_matched"],
                 r["null_mean"], r["premrna_ref"], r["z"], r.get("q", float("nan"))))


if __name__ == "__main__":
    main()
