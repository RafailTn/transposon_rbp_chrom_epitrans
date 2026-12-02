#!/usr/bin/env python
"""Is intronic TE RNA more distal-acting than the rest of its own host gene?

WHY THIS EXISTS. trans_test.py runs on intergenic copies only, because a TE
inside a gene inherits the host's contact profile wholesale. That throws away
the 1.22 M intronic copies -- 2x the intergenic set, and in the SVA census the
intronic channel carried 116 k contacts against intergenic's 8 k. This recovers
them WITHOUT the confound, by changing the control rather than the filter.

THE CONTROL IS THE SAME GENE. For every protein-coding gene, its intron space
splits into TE-covered bases and TE-free bases. Both sit in the same transcript,
the same compartment, at the same expression level, in the same replication
timing domain. Comparing them is paired by construction, so host expression --
which drives distal fraction from 0.195 to 0.817 across deciles and is by far
the largest confound here -- cancels instead of needing to be matched.

That is why the toroidal shift null of trans_test.py CANNOT simply be pointed at
intronic copies. It moves anchors to random genomic positions, mostly outside the
host gene, so gene-body membership is not preserved. Gene bodies at high
expression sit at 0.817 against a genome-wide null of ~0.66: pooling classes
against that null would manufacture large positive z from membership alone.

THE CHANNEL. For an intronic copy the read channel running WITH the host strand
is host pre-mRNA passing through, co-directionally, swamping whatever the copy
itself produces. Only the HOST-OPPOSITE strand is interpretable, so only it is
counted, in both the TE and control regions. (src/chrrna quantified that
asymmetry at 49x, but in K562 and on a different assay -- the argument here is
mechanical and does not rest on that figure.) Since strand1 is inverted on this
library (check_pairs.py), host-opposite transcript means strand1 == the gene's
strand; that is asserted below on housekeeping genes, not assumed.

Which TE orientation that corresponds to follows from the copy's class:

    intronic_sense copy (TE strand == gene strand)  -> host-opposite is ANTISENSE
    intronic_anti  copy (TE strand != gene strand)  -> host-opposite is SENSE

so every copy contributes to exactly one (subfamily, orientation) cell and the
label is derived, never chosen.

THE CONTROL EXCLUDES ALL TEs, not just the subfamily under test. Introns are
TE-dense; a control that only removed the tested subfamily would be largely other
L1/Alu/SVA copies and the comparison would be TE-vs-TE. Copies of every indexed
subfamily are subtracted.

TWO REFERENCES, both within-gene:

1. THE GENE'S OWN TE-FREE RATE. Per gene i, expected TE-region numerator is
   n_i * p_i with p_i the control fraction in that same gene. Summed over genes
   this is a stratified (Mantel-Haenszel-style) statistic; z uses the binomial
   variance sum. Controls the host completely, but not WHERE in the gene the
   copies sit.

2. A SHIFT NULL INSIDE THE GENE'S OWN INTRON SPACE. The gene's introns are
   concatenated into a flat coordinate, the gene's TE footprint is shifted
   rigidly by one random offset modulo that length, and the count recomputed.
   Same construction as enrich_permutation.py, with the eligible set narrowed
   from the chromosome to one gene's introns. This adds control for position
   within the gene -- distance to TSS, intron rank -- which reference 1 lacks.

Contacts are placed in flat intron coordinates ONCE per gene, so a shift is two
searchsorted calls on that gene's own array; recomputing genomic overlaps per
shift would be hopeless.

DEPTH STRATA (--strata, default 14). Both references above are ratios of sums:
the control rate p_i pools every TE-free host-opposite base of the gene, and the
shift null pools the whole shifted footprint. A well-transcribed antisense
element anywhere in the gene's introns therefore dominates the reference, while
TE copies are individually low-depth -- and distal fraction rises steeply with a
source's own depth (trans_test.py: 0.195 -> 0.817 across expression deciles).
That is the structure that made the first trans_test.py null call every TE
category "more local". So, as there, every copy is put in a stratum by its own
host-opposite contact count (all dclasses; log2 bins 0, 1, 2-3, 4-7, ...), and
two depth-matched references are added:

3. z_shift_std -- reference 2, stratified. Same offsets as reference 2 (so its
   draws, and z_shift, are unchanged); each shifted copy is stratified by its
   own shifted count.
4. z_free_std -- the depth-matched counterpart of reference 1. The gene's copies
   are laid out in the gene's own TE-FREE intron bases (every indexed copy
   masked, as for p_i; same lengths, same order, copies that sit in one masked
   gap placed end to end) and shifted rigidly there, one offset per gene per
   shift from a separate RNG stream. free_raw_mean is the same draw without
   strata, so the effect of stratifying is visible on its own.

Reference pseudo-copies are always drawn inside the copy's own gene. The
standardisation cell is (host-expression bin x per-copy depth stratum): the
gene's bin is the log2 density of its TE-free host-opposite contacts per kb
(GENE_BINS one-unit bins), so a cell pools copies across genes of similar
expression, never across very different hosts. Per shift, the reference
fraction in each cell is weighted by the category's observed
statistic-denominator in that cell (direct standardisation, tt.standardise).
Standardising per gene was tried first and failed --scramble: most (gene,
shift, stratum) cells were empty (median fallback 0.58), the pooled fallback
flattened the shift-to-shift spread, and z inflated in both directions.
Cells the reference never reaches are left out of both sides (w_unmatched_*);
a shift with nothing in a reached cell takes the pooled fraction (fallback_*).
q_*_lo are the lower-tail (more local) q-values.

--strata 0 writes the original table (within_intron_<stat>[_mapqN]<tag>.tsv,
legacy columns only, identical draws). Otherwise the output is
within_intron_<stat>[_mapqN]_strat[_scramble]<tag>.tsv, which carries the legacy
columns too.

--scramble is the calibration: each gene's observed footprint is relocated once
(intron space for the shift references, TE-free space for the TE-free one,
from a third RNG stream) before it is counted, so observed and reference are
draws from the same distribution. Neither z_shift_std nor z_free_std may then
give q < 0.05 in either direction; run it after any change to either reference.

Usage: within_intron_test.py [--shifts N] [--statistic S] [--min-mapq N]
                             [--strata S] [--scramble] [--gencode GTF] [--tag T]
"""
import argparse
import os
import sys
from collections import defaultdict
from math import erfc, sqrt

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import trans_test as tt                                            # noqa: E402
from trans_test import (ARR, CLS, GENCODE, HOUSEKEEPING, KEY, OUT,  # noqa: E402
                        STRAND1_INVERTED, merge, read_gencode_introns,
                        reduce_stat, stratum)

PROJ = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

# Classes whose host context is a single protein-coding gene. exonic_* is mature
# mRNA containing the element, ambiguous has no single host to control for, and
# no_annotation was deliberately excluded upstream rather than folded in.
KEEP_CLASSES = ("intronic_sense", "intronic_anti")
GENE_BINS = 16          # host-expression bins for the standardised references


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--shifts", type=int, default=200)
    p.add_argument("--statistic", choices=("distal", "cisdistal", "trans"),
                   default="cisdistal",
                   help="default cisdistal: this is a spreading question, and "
                        "pooling trans in makes it a trans question -- see the "
                        "STATISTIC note in trans_test.py")
    p.add_argument("--min-mapq", type=int, default=0)
    p.add_argument("--min-contacts", type=int, default=200,
                   help="minimum TE-region contacts (statistic denominator) "
                        "for a subfamily x orientation to be reported")
    p.add_argument("--min-ctl", type=int, default=20,
                   help="minimum control contacts for a gene to contribute. "
                        "p_i from a handful of reads is noise, and it enters "
                        "the expectation directly.")
    p.add_argument("--arr", default=ARR)
    p.add_argument("--gencode", default=GENCODE,
                   help="GENCODE GTF (default: the release the copy classes were "
                        "built from). The committed within_intron_*.tsv used "
                        "gencode.v47.primary_assembly; pass it to reproduce them.")
    p.add_argument("--tag", default="")
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--strata", type=int, default=14,
                   help="per-copy depth strata for the standardised references "
                        "(0 contacts, then log2 bins; last open-ended). 0 or 1 "
                        "writes the original unstratified table only")
    p.add_argument("--scramble", action="store_true",
                   help="calibration: relocate each gene's observed footprint "
                        "once by a random offset -- in intron space for the "
                        "shift references, in TE-free space for the TE-free "
                        "one -- before counting it. Neither standardised "
                        "reference should then give q < 0.05 in either "
                        "direction (z_gene is not calibrated by this)")
    return p.parse_args()


def read_gene_introns_with_span(gencode=GENCODE):
    """gid -> (chrom, gene_start, gene_end, plus, [merged intron intervals]).

    read_gencode_introns() drops gene identity (it returns per-chromosome
    intervals for the pre-mRNA baseline), and identity is the whole point here,
    so the GTF is walked again keeping it.
    """
    import gzip
    span, ex = {}, defaultdict(list)
    with gzip.open(gencode, "rt") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            f = line.split("\t", 9)
            if len(f) < 9 or f[2] not in ("gene", "exon"):
                continue
            if 'gene_type "protein_coding"' not in f[8]:
                continue
            i = f[8].find('gene_id "')
            if i < 0:
                continue
            gid = f[8][i + 9:f[8].find('"', i + 9)]
            if f[2] == "gene":
                span[gid] = (f[0], int(f[3]), int(f[4]), f[6] == "+")
            else:
                ex[gid].append((int(f[3]), int(f[4])))
    out = {}
    for gid, (c, s, e, plus) in span.items():
        introns, prev = [], s
        for a, b in merge(ex.get(gid, [])):
            if a > prev:
                introns.append((prev, a - 1))
            prev = max(prev, b + 1)
        if prev <= e:
            introns.append((prev, e))
        if introns:
            out[gid] = (c, s, e, plus, introns)
    return out


def read_copies():
    """Intronic TE copies and, separately, ALL copies (for control masking)."""
    cls = {}
    with open(CLS) as fh:
        next(fh)
        for ln in fh:
            g, c = ln.rstrip("\n").split("\t")
            cls[g] = c
    per_chrom_all = defaultdict(list)          # chrom -> (start, end)
    per_chrom_te = defaultdict(list)           # chrom -> (start, end, sub, plus, klass)
    with open(KEY) as fh:
        next(fh)
        for ln in fh:
            g, sub, fam, c, s, e, st = ln.rstrip("\n").split("\t")
            s, e = int(s), int(e)
            per_chrom_all[c].append((s, e))
            k = cls.get(g)
            if k in KEEP_CLASSES:
                per_chrom_te[c].append((s, e, "%s|%s" % (fam, sub), st == "+", k))
    return per_chrom_all, per_chrom_te


def flat_map(introns):
    """Merged 1-based inclusive introns -> (starts, ends, cumulative offsets, L).

    Flat coordinate of a genomic position p inside intron j is
    off[j] + (p - starts[j]). Half-open in flat space, [0, L).
    """
    st = np.array([a for a, _ in introns], np.int64)
    en = np.array([b for _, b in introns], np.int64)
    ln = en - st + 1
    off = np.concatenate([[0], np.cumsum(ln)])
    return st, en, off, int(off[-1])


def to_flat(pos, st, en, off):
    """Genomic -> flat, for positions known to lie inside the intron set."""
    j = np.searchsorted(st, pos, side="right") - 1
    ok = (j >= 0) & (pos <= en[np.clip(j, 0, en.size - 1)])
    return off[np.clip(j, 0, st.size - 1)] + (pos - st[np.clip(j, 0, st.size - 1)]), ok


def segs_to_flat(s, e, st, en, off):
    """Clip genomic intervals to the intron set -> flat half-open segments.

    Returns (flat_start, flat_end, src) where src indexes back into s/e: an
    interval straddling an exon yields several flat segments, so the mapping is
    one-to-many and the caller needs to know which input each came from.
    """
    if s.size == 0:
        z = np.empty(0, np.int64)
        return z, z, z
    a = np.maximum(s[:, None], st[None, :])
    b = np.minimum(e[:, None], en[None, :])
    ii, jj = np.nonzero(a <= b)
    if ii.size == 0:
        z = np.empty(0, np.int64)
        return z, z, z
    fa = off[jj] + (a[ii, jj] - st[jj])
    fb = off[jj] + (b[ii, jj] - st[jj]) + 1
    return fa, fb, ii


def complement(segs, L):
    """[0,L) minus a set of half-open flat segments, merged first."""
    if segs[0].size == 0:
        return np.array([0], np.int64), np.array([L], np.int64)
    o = np.argsort(segs[0])
    s, e = segs[0][o], segs[1][o]
    ms, me = [s[0]], [e[0]]
    for a, b in zip(s[1:], e[1:]):
        if a <= me[-1]:
            me[-1] = max(me[-1], b)
        else:
            ms.append(a)
            me.append(b)
    ms, me = np.array(ms, np.int64), np.array(me, np.int64)
    cs = np.concatenate([[0], me])
    ce = np.concatenate([ms, [L]])
    m = cs < ce
    return cs[m], ce[m]


class FlatGene:
    """Prefix sums over dclass for one gene's host-opposite contacts, in flat
    intron coordinates. Counting any flat interval is then two searchsorted."""

    def __init__(self, fpos, dclass, L):
        o = np.argsort(fpos, kind="stable")
        self.pos = fpos[o]
        d = dclass[o]
        self.L = L
        self.cum = np.zeros((3, self.pos.size + 1), np.int32)
        for c in range(3):
            np.cumsum(d == c, dtype=np.int32, out=self.cum[c, 1:])

    def count_each(self, a, b):
        """(3, n) per-interval totals over half-open flat [a,b)."""
        lo = np.searchsorted(self.pos, a, side="left")
        hi = np.searchsorted(self.pos, b, side="left")
        return self.cum[:, hi] - self.cum[:, lo]

    def count(self, a, b):
        """(3,) totals summed over all intervals."""
        return self.count_each(a, b).sum(1)

    def count_wrap_each(self, a, ln):
        """(3, n) per-interval, for intervals that may run past L and wrap.

        Per-interval rather than summed so every shift can be counted in ONE
        searchsorted pass: the caller stacks (n_shifts x n_segments) starts,
        counts them all at once and reshapes. Looping shifts in Python instead
        made 200 shifts cost hours.
        """
        b = a + ln
        w = b > self.L
        c = self.count_each(a, np.where(w, self.L, b))
        if w.any():
            tail = self.count_each(np.zeros(int(w.sum()), np.int64),
                                   b[w] - self.L)
            c = c.copy()
            c[:, w] += tail
        return c


def per_copy(cnt, inv, nc):
    """Segment counts -> copy counts. cnt is (3, nseg) or (3, K, nseg); a copy
    straddling an exon has several flat segments, which must be summed before
    the copy is stratified. inv maps segment -> copy (0..nc-1)."""
    if nc == inv.size:                       # one segment per copy, in order
        return cnt.astype(np.int64)
    if cnt.ndim == 2:
        return np.stack([np.bincount(inv, weights=cnt[d], minlength=nc)
                         for d in range(3)]).astype(np.int64)
    K = cnt.shape[1]
    idx = (np.arange(K)[:, None] * nc + inv[None, :]).ravel()
    return np.stack([np.bincount(idx, weights=cnt[d].ravel(), minlength=K * nc)
                     .reshape(K, nc) for d in range(3)]).astype(np.int64)


def strat_tally(pc, S, off=0, ncell=None):
    """Per-copy counts (3, nc) or (3, K, nc) -> (ncell, 3) or (K, ncell, 3)
    tallies, each copy in cell off + (stratum of its own all-dclass count)."""
    ncell = S if ncell is None else ncell
    st = off + stratum(pc.sum(0), S)
    if pc.ndim == 2:
        return np.stack([np.bincount(st, weights=pc[d], minlength=ncell)
                         for d in range(3)], axis=-1).astype(np.int64)
    K = pc.shape[1]
    idx = (np.arange(K)[:, None] * ncell + st).ravel()
    return np.stack([np.bincount(idx, weights=pc[d].ravel(), minlength=K * ncell)
                     .reshape(K, ncell) for d in range(3)], axis=-1).astype(np.int64)


def gene_bin(ctl_total, Lf):
    """Host-expression bin of a gene: log2 of its TE-free host-opposite contacts
    per kb, in GENE_BINS one-unit bins (<1/128 per kb ... >=128 per kb)."""
    dens = ctl_total * 1000.0 / max(Lf, 1)
    if dens <= 0:
        return 0
    return int(min(max(np.floor(np.log2(dens)) + GENE_BINS // 2, 0), GENE_BINS - 1))


def free_layout(fs, ln, cs, ce, foff):
    """Start of each copy segment in the gene's concatenated TE-FREE space.

    A masked copy has no TE-free coordinate of its own; it takes the free
    coordinate where its masked gap sits (the end of the preceding free
    segment). Segments sharing a gap are then placed end to end in their
    genomic order, so one copy split by an insertion does not collapse onto
    itself and get counted twice.
    """
    j = np.searchsorted(cs, fs, side="right") - 1
    jj = np.clip(j, 0, cs.size - 1)
    g = np.where(j < 0, 0, foff[jj] + np.clip(fs - cs[jj], 0, ce[jj] - cs[jj]))
    o = np.argsort(fs, kind="stable")
    gs, ls = g[o], ln[o]
    cl = np.concatenate([[0], np.cumsum(ls)[:-1]])
    newrun = np.concatenate([[True], gs[1:] != gs[:-1]])
    runstart = np.maximum.accumulate(np.where(newrun, np.arange(gs.size), 0))
    out = np.empty_like(g)
    out[o] = gs + (cl - cl[runstart])
    return out


def main():
    a = parse_args()
    os.makedirs(OUT, exist_ok=True)
    rng = np.random.default_rng(a.seed)
    S = a.strata if a.strata > 1 else 0
    tt.STAT = a.statistic       # tt.standardise reduces with the module-level STAT
    # Separate stream for the TE-free reference, so reference 2's draws (and the
    # --strata 0 table) are exactly what they were before strata existed.
    rng_free = np.random.default_rng([a.seed, 1])
    rng_scr = np.random.default_rng([a.seed, 2])          # --scramble only
    if a.scramble and not S:
        sys.exit("--scramble calibrates the standardised references; needs --strata > 1")

    genes = read_gene_introns_with_span(a.gencode)
    all_copies, te_copies = read_copies()
    print("%d protein-coding genes with introns" % len(genes), flush=True)

    by_chrom = defaultdict(list)
    for gid, (c, s, e, plus, introns) in genes.items():
        by_chrom[c].append((gid, s, e, plus, introns))

    subs = sorted({t[2] for v in te_copies.values() for t in v})
    sidx = {s: i for i, s in enumerate(subs)}
    ns = len(subs)
    print("%d subfamilies among intronic copies, %d shifts"
          % (ns, a.shifts), flush=True)

    # obs/null/ctl indexed [subfamily, orientation, dclass];
    # orientation 0 = sense, 1 = antisense (TE-relative, derived from class).
    obs = np.zeros((ns, 2, 3), np.int64)
    null = np.zeros((a.shifts, ns, 2, 3), np.int64)
    # Per (subfamily, orientation): accumulate the stratified expectation.
    exp_n = np.zeros((ns, 2))
    exp_v = np.zeros((ns, 2))
    ngene = defaultdict(set)
    ncopy = defaultdict(int)
    hk = defaultdict(lambda: [0, 0])
    # Standardised references: tallies over cells = (host-expression bin x
    # per-copy depth stratum), pooled across genes. obs_c is separate per
    # reference only because --scramble relocates the observed side into each
    # reference's own space.
    NC = GENE_BINS * S
    if S:
        obs_c = {r: np.zeros((ns, 2, NC, 3), np.int64) for r in ("shift", "free")}
        ref_c = {r: np.zeros((a.shifts, ns, 2, NC, 3), np.int64) for r in ("shift", "free")}
        free_raw = np.zeros((a.shifts, ns, 2, 3), np.int64)

    chroms = sorted(f[:-4] for f in os.listdir(a.arr) if f.endswith(".npz"))
    for c in chroms:
        if c not in by_chrom:
            continue
        z = np.load(os.path.join(a.arr, "%s.npz" % c))
        pos, strand, dcl = z["pos"], z["strand"], z["dclass"]
        if a.min_mapq:
            if "mapq" not in z:
                sys.exit("--min-mapq needs mapq; re-run extract_rna_ends.py")
            k = z["mapq"] >= a.min_mapq
            pos, strand, dcl = pos[k], strand[k], dcl[k]
        pos = pos.astype(np.int64)

        for g, gc, gs, ge, gstr in HOUSEKEEPING:
            if gc != c:
                continue
            lo = np.searchsorted(pos, gs, "left")
            hi = np.searchsorted(pos, ge, "right")
            hk[g][0] = int((strand[lo:hi] == 1).sum())
            hk[g][1] = int((strand[lo:hi] == 0).sum())

        tes = te_copies.get(c, [])
        tstart = np.array([t[0] for t in tes], np.int64)
        torder = np.argsort(tstart)
        tstart = tstart[torder]
        tend = np.array([t[1] for t in tes], np.int64)[torder]
        tsub = [tes[i][2] for i in torder]
        tplus = np.array([t[3] for t in tes], bool)[torder]
        tcls = [tes[i][4] for i in torder]

        acp = all_copies.get(c, [])
        astart = np.array(sorted(x[0] for x in acp), np.int64)
        aend = np.array([x[1] for x in sorted(acp)], np.int64)

        for gid, gs2, ge2, plus, introns in by_chrom[c]:
            ist, ien, ioff, L = flat_map(introns)
            if L < 1000:
                continue
            # Host-opposite channel: strand1 == gene strand (library inverted).
            want = 1 if plus else 0
            lo = np.searchsorted(pos, ist[0], "left")
            hi = np.searchsorted(pos, ien[-1], "right")
            if hi - lo < a.min_ctl:
                continue
            p_, s_, d_ = pos[lo:hi], strand[lo:hi], dcl[lo:hi]
            sel = s_ == want
            if sel.sum() < a.min_ctl:
                continue
            fp, ok = to_flat(p_[sel], ist, ien, ioff)
            if ok.sum() < a.min_ctl:
                continue
            fg = FlatGene(fp[ok], d_[sel][ok], L)

            # TE copies of this gene, and ALL copies for the control mask.
            i0 = np.searchsorted(tstart, ist[0], "left")
            i1 = np.searchsorted(tstart, ien[-1], "right")
            j0 = np.searchsorted(astart, ist[0], "left")
            j1 = np.searchsorted(astart, ien[-1], "right")
            if i1 <= i0:
                continue
            mfa, mfb, _ = segs_to_flat(astart[j0:j1], aend[j0:j1],
                                       ist, ien, ioff[:-1])
            cs, ce = complement((mfa, mfb), L)
            ctl = fg.count(cs, ce)
            cn, cd = reduce_stat(ctl.astype(np.int64), a.statistic)
            if cd < a.min_ctl:
                continue
            p_i = cn / cd

            if S:
                # The gene's TE-free bases as their own flat space, holding
                # exactly the control contacts p_i was computed from.
                foff = np.concatenate([[0], np.cumsum(ce - cs)])
                Lf = int(foff[-1])
                fpk, dk = fp[ok], d_[sel][ok]
                jf = np.searchsorted(cs, fpk, side="right") - 1
                jjf = np.clip(jf, 0, cs.size - 1)
                inside = (jf >= 0) & (fpk < ce[jjf])
                fgf = FlatGene(foff[jjf[inside]] + fpk[inside] - cs[jjf[inside]],
                               dk[inside], Lf)
                if not (fgf.cum[:, -1] == ctl).all():
                    sys.exit("TE-free space of %s holds %s contacts, control "
                             "counted %s" % (gid, fgf.cum[:, -1], ctl))
                goff = gene_bin(int(ctl.sum()), Lf) * S

            # All this gene's TE copies mapped to flat coords in one shot, then
            # grouped by (subfamily, derived orientation) via the src index.
            gfa, gfb, gsrc = segs_to_flat(tstart[i0:i1], tend[i0:i1],
                                          ist, ien, ioff[:-1])
            if gfa.size == 0:
                continue
            grp = defaultdict(list)
            for n_, k in enumerate(gsrc):
                oi = 1 if tcls[i0 + k] == "intronic_sense" else 0
                grp[(tsub[i0 + k], oi)].append(n_)
            for k in np.unique(gsrc):
                oi = 1 if tcls[i0 + k] == "intronic_sense" else 0
                ncopy[(tsub[i0 + k], oi)] += 1

            for (sub, oi), rowsn in grp.items():
                si = sidx[sub]
                sel_ = np.array(rowsn, np.int64)
                fs, fe = gfa[sel_], gfb[sel_]
                if a.scramble:
                    tseg = fg.count_wrap_each(
                        (fs + rng_scr.integers(0, L)) % L, fe - fs)
                else:
                    tseg = fg.count_each(fs, fe)
                t = tseg.sum(1).astype(np.int64)
                obs[si, oi] += t
                tn, td = reduce_stat(t, a.statistic)
                if td:
                    ngene[(sub, oi)].add(gid)
                    exp_n[si, oi] += td * p_i
                    # Two variance terms, and dropping the second inflates z
                    # badly. The first is the binomial spread of the TE-region
                    # count given p_i. The second is the uncertainty in p_i
                    # ITSELF: it is estimated from that gene's control contacts,
                    # and at cd_i ~ 20 with p ~ 0.04 its standard error is about
                    # as large as p. Treating an estimated rate as known turns
                    # control noise into apparent signal.
                    exp_v[si, oi] += (td * p_i * (1 - p_i)
                                      + td * td * p_i * (1 - p_i) / cd)
                # One offset per gene per shift: preserves the spacing of this
                # gene's copies, same rigid construction as the genome-wide null.
                ln = fe - fs
                offs = rng.integers(0, L, size=a.shifts)
                nsx = ((fs[None, :] + offs[:, None]) % L).ravel()
                cw = fg.count_wrap_each(nsx, np.tile(ln, a.shifts))
                cw3 = cw.reshape(3, a.shifts, ln.size)
                null[:, si, oi] += cw3.sum(2).T
                if not S:
                    continue

                # Per-copy depth strata; cell = (this gene's expression bin, stratum).
                _, inv = np.unique(gsrc[sel_], return_inverse=True)
                nc = int(inv.max()) + 1
                o_s = strat_tally(per_copy(tseg, inv, nc), S, goff, NC)
                obs_c["shift"][si, oi] += o_s
                ref_c["shift"][:, si, oi] += strat_tally(per_copy(cw3, inv, nc),
                                                         S, goff, NC)
                # TE-free reference: same lengths, laid out and shifted in the
                # gene's own TE-free bases.
                lnf = np.minimum(ln, Lf)
                f0 = free_layout(fs, lnf, cs, ce, foff)
                o_f = o_s
                if a.scramble:
                    o_f = strat_tally(per_copy(fgf.count_wrap_each(
                        (f0 + rng_scr.integers(0, Lf)) % Lf, lnf), inv, nc),
                        S, goff, NC)
                offs2 = rng_free.integers(0, Lf, size=a.shifts)
                nsx2 = ((f0[None, :] + offs2[:, None]) % Lf).ravel()
                cw2 = fgf.count_wrap_each(nsx2, np.tile(lnf, a.shifts)
                                          ).reshape(3, a.shifts, ln.size)
                free_raw[:, si, oi] += cw2.sum(2).T
                obs_c["free"][si, oi] += o_f
                ref_c["free"][:, si, oi] += strat_tally(per_copy(cw2, inv, nc),
                                                        S, goff, NC)
        print("  %s done" % c, flush=True)

    GSTR = dict(GAPDH="+", RPL13A="+", ACTB="-", EEF1A1="-")
    covered = {g: v for g, v in hk.items() if sum(v) > 0}
    bad = [g for g, (gp, gm) in covered.items() if (gp > gm) == (GSTR[g] == "+")]
    if len(covered) < 2:
        sys.exit("strand assertion impossible: %d genes covered" % len(covered))
    if bad:
        sys.exit("strand assertion FAILED for %s -- host-opposite channel would "
                 "be the host channel; every number here would invert" % bad)
    print("strand assertion ok (strand1 inverted; %d/%d housekeeping genes)"
          % (len(covered), len(GSTR)))

    rows = []
    for sub, si in sidx.items():
        fam, name = sub.split("|")
        for oi in (0, 1):
            o = obs[si, oi]
            on, od = reduce_stat(o, a.statistic)
            if od < a.min_contacts:
                continue
            f = on / od
            e, v = exp_n[si, oi], exp_v[si, oi]
            z_gene = (on - e) / sqrt(v) if v > 0 else float("nan")
            nl = null[:, si, oi, :]
            nn, nd = reduce_stat(nl, a.statistic)
            ok = nd > 0
            nf = nn[ok] / nd[ok]
            mu = float(nf.mean()) if ok.any() else float("nan")
            sd = float(nf.std(ddof=1)) if ok.sum() > 1 else float("nan")
            z_shift = (f - mu) / sd if sd and sd == sd and sd > 0 else float("nan")
            rows.append(dict(
                subfamily=name, family=fam,
                orientation=("sense", "antisense")[oi],
                n_genes=len(ngene[(sub, oi)]), n_copies=ncopy[(sub, oi)],
                n_contacts=int(od), te_frac=f,
                ctl_exp_frac=(e / od) if od else float("nan"), z_gene=z_gene,
                shift_mean=mu, shift_sd=sd, z_shift=z_shift))
            if not S:
                continue
            r = rows[-1]
            fn, fd = reduce_stat(free_raw[:, si, oi, :], a.statistic)
            r["free_raw_mean"] = (float((fn[fd > 0] / fd[fd > 0]).mean())
                                  if (fd > 0).any() else float("nan"))
            for ref in ("shift", "free"):
                res = tt.standardise(obs_c[ref][si, oi], null=ref_c[ref][:, si, oi])
                nan = float("nan")
                nk = res.get("null_k")
                m_ = float(nk.mean()) if nk is not None else nan
                s_ = float(nk.std(ddof=1)) if nk is not None else nan
                fm = res.get("frac_matched", nan)
                r["te_frac_m_" + ref] = fm
                r[ref + "_std_mean"] = m_
                r[ref + "_std_sd"] = s_
                r["z_%s_std" % ref] = (fm - m_) / s_ if s_ > 0 else nan
                r["w_unmatched_" + ref] = res.get("w_unmatched", nan)
                r["fallback_" + ref] = res.get("fallback", nan)

    for key in ("z_gene", "z_shift"):
        pk = "p_" + key.split("_")[1]
        for r in rows:
            zz = r[key]
            r[pk] = 0.5 * erfc(zz / sqrt(2)) if zz == zz else float("nan")
        ps = sorted((r[pk], i) for i, r in enumerate(rows) if r[pk] == r[pk])
        m, prev = len(ps), 1.0
        for rank in range(m - 1, -1, -1):
            p, i = ps[rank]
            prev = min(prev, p * m / (rank + 1))
            rows[i]["q_" + key.split("_")[1]] = prev

    def bh_into(pkey, qkey):
        ps = sorted((r[pkey], i) for i, r in enumerate(rows) if r[pkey] == r[pkey])
        m, prev = len(ps), 1.0
        for rank in range(m - 1, -1, -1):
            p, i = ps[rank]
            prev = min(prev, p * m / (rank + 1))
            rows[i][qkey] = prev

    if S:
        # Both tails for every reference: the open question is the NEGATIVE one.
        for zk, stem in (("z_gene", "gene"), ("z_shift", "shift"),
                         ("z_shift_std", "shift_std"), ("z_free_std", "free_std")):
            for r in rows:
                zz = r[zk]
                ok_ = zz == zz
                r["p_" + stem + "_up"] = 0.5 * erfc(zz / sqrt(2)) if ok_ else float("nan")
                r["p_" + stem + "_lo"] = 0.5 * erfc(-zz / sqrt(2)) if ok_ else float("nan")
            if stem in ("shift_std", "free_std"):
                bh_into("p_" + stem + "_up", "q_" + stem)
            bh_into("p_" + stem + "_lo", "q_" + stem + "_lo")

    rows.sort(key=lambda r: -r["z_gene"] if r["z_gene"] == r["z_gene"] else 1e9)
    cols = ["subfamily", "family", "orientation", "n_genes", "n_copies",
            "n_contacts", "te_frac", "ctl_exp_frac", "z_gene", "p_gene",
            "q_gene", "shift_mean", "shift_sd", "z_shift", "p_shift", "q_shift"]
    if S:
        cols += ["q_gene_lo", "q_shift_lo",
                 "te_frac_m_shift", "shift_std_mean", "shift_std_sd", "z_shift_std",
                 "q_shift_std", "q_shift_std_lo", "w_unmatched_shift", "fallback_shift",
                 "free_raw_mean", "te_frac_m_free", "free_std_mean", "free_std_sd",
                 "z_free_std", "q_free_std", "q_free_std_lo", "w_unmatched_free",
                 "fallback_free"]
    suffix = (a.statistic + ("_mapq%d" % a.min_mapq if a.min_mapq else "")
              + ("_strat" if S else "") + ("_scramble" if a.scramble else "")
              + a.tag)
    path = os.path.join(OUT, "within_intron_%s.tsv" % suffix)
    with open(path, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(("%.6g" % r[c]) if isinstance(r[c], float)
                               else str(r.get(c, "")) for c in cols) + "\n")
    print("\nwrote %s  (%d rows)" % (path, len(rows)))

    print("\ntop by z_gene (TE intron bases vs TE-free bases of the SAME gene):")
    print("  %-10s %-10s %-4s %7s %8s %9s %8s %8s %8s %9s %8s"
          % ("subfam", "orient", "fam", "genes", "copies", "contacts",
             "te_frac", "ctl_exp", "z_gene", "q_gene", "z_shift"))
    for r in rows[:20]:
        print("  %-10s %-10s %-4s %7d %8d %9d %8.3f %8.3f %8.2f %9.2g %8.2f"
              % (r["subfamily"], r["orientation"], r["family"], r["n_genes"],
                 r["n_copies"], r["n_contacts"], r["te_frac"], r["ctl_exp_frac"],
                 r["z_gene"], r["q_gene"], r["z_shift"]))

    if not S:
        return
    print("\nfamily medians -- z and (TE - reference) for each reference "
          "(gene / shift: unstratified; shift_std / free_std: per-copy depth "
          "strata x host-expression bin):")
    print("  %-4s %-10s %4s %8s %8s %10s %9s | %8s %8s %10s %9s"
          % ("fam", "orient", "n", "z_gene", "z_shift", "z_shift_std", "z_free_std",
             "d_gene", "d_shift", "d_shift_std", "d_free_std"))
    for fam in ("Alu", "L1", "SVA"):
        for o in ("sense", "antisense"):
            g = [r for r in rows if r["family"] == fam and r["orientation"] == o]
            if not g:
                continue
            md = lambda f: float(np.nanmedian([f(r) for r in g]))
            print("  %-4s %-10s %4d %8.2f %8.2f %10.2f %9.2f | %+8.4f %+8.4f %+10.4f %+9.4f"
                  % (fam, o, len(g), md(lambda r: r["z_gene"]), md(lambda r: r["z_shift"]),
                     md(lambda r: r["z_shift_std"]), md(lambda r: r["z_free_std"]),
                     md(lambda r: r["te_frac"] - r["ctl_exp_frac"]),
                     md(lambda r: r["te_frac"] - r["shift_mean"]),
                     md(lambda r: r["te_frac_m_shift"] - r["shift_std_mean"]),
                     md(lambda r: r["te_frac_m_free"] - r["free_std_mean"])))
    for stem in ("gene", "shift", "shift_std", "free_std"):
        up = sum(1 for r in rows if r.get("q_" + stem, 1) < 0.05)
        lo = sum(1 for r in rows if r.get("q_" + stem + "_lo", 1) < 0.05)
        print("  %-10s q < 0.05: %3d more distal, %3d more local (of %d)"
              % (stem, up, lo, len(rows)))
    print("  max w_unmatched shift %.3g free %.3g; median fallback shift %.3g free %.3g"
          % (float(np.nanmax([r["w_unmatched_shift"] for r in rows])),
             float(np.nanmax([r["w_unmatched_free"] for r in rows])),
             float(np.nanmedian([r["fallback_shift"] for r in rows])),
             float(np.nanmedian([r["fallback_free"] for r in rows]))))


if __name__ == "__main__":
    main()
