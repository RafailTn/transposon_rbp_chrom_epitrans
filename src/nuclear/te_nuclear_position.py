#!/usr/bin/env python
"""Where do L1 / Alu / SVA DNA copies sit relative to nuclear compartments?

H1-hESC TSA-seq, three axes, each the mean of two replicates:

    speckle    SON        4DNFI625PP2A + 4DNFIFKMOD1L
    lamina     Lamin B1   4DNFINXMR3OD + 4DNFILYDJU8T
    nucleolus  MKI67IP    4DNFIFNIK4HD + 4DNFIGU18ZPJ
               POL1RE     4DNFICLC27JC + 4DNFICYLNXF2   (kept separate: two
                          antibodies against the same compartment are a
                          reproducibility check, r~0.87, and are not averaged
                          into one column so a disagreement stays visible)

THIS IS A DNA-POSITION QUESTION. It asks where the copies are, not what their
RNA does. Nothing here bears on the sense/antisense hypothesis the RNA stages
test -- TSA-seq has no strand.

RESOLUTION, AND WHAT IT FORBIDS. The tracks are binned at 20 kb. An Alu is
~300 bp, SVA ~1-3 kb, a full L1 ~6 kb, so every copy is far sub-bin and inherits
the value of its neighbourhood. There is therefore NO per-copy nuclear position
here: two copies in one bin are indistinguishable by construction. The unit that
means anything is the subfamily aggregate, and the claim it supports is "the
neighbourhoods where these copies sit are compartment X-proximal", never "this
copy is at compartment X".

THE RESULT IS PREDETERMINED UNLESS GC IS CONTROLLED. Alu is concentrated in
GC-rich sequence, L1 in AT-rich, and the compartments themselves lie along that
same axis -- speckle-proximal chromatin is GC-rich, lamina-proximal is AT-rich.
So the raw ranking recovers 1980s compositional genomics with a 2021 assay. Both
columns are reported:

    <axis>_mean   raw mean over the subfamily's copies
    <axis>_resid  mean of (copy value - mean of all usable bins in the same GC
                  decile), i.e. the part NOT explained by base composition

Read the residual for anything load-bearing. The raw column is kept because it
is the descriptive answer to "where are they", and because seeing the two
disagree is the point.

lam_minus_nuc is reported for the same reason in a sharper form. The lamina and
the nucleolar periphery are BOTH heterochromatic destinations, so GC and gene
density predict that L1-rich DNA goes to "heterochromatin" but do not predict
WHICH. Their difference cancels the shared compartment-independent component and
is the one contrast here that is not a restatement of composition.

MASKING. cache/bin_covariates_20000.npz supplies gap (n_frac) and satellite
(sat_frac) fractions; bins over 10% of either are dropped, plus any bin where an
axis is exactly 0 (no reads -> the value is absent, not low). Unmasked, measured
nucleolar signal runs ~1.4 log2 units high across centromeres, which would land
on exactly the satellite-adjacent L1 copies and read as a finding.

COPY-WEIGHTED MEAN, BIN-CLUSTERED ERROR BAR. Alu averages 8.1 copies per
occupied 20 kb bin and L1 6.9, and every copy in a bin carries the same value,
so the two obvious aggregations answer different questions and one of them is
useless here:

  - Deduplicating to bins asks "what is a bin that contains >=1 copy like?".
    For Alu that is 97% of all usable bins and for L1 94%, so the answer is
    "like the genome" by construction. Tried it: Alu's speckle mean moved from
    +0.180 to -0.120 against a -0.126 background, i.e. the signal vanished --
    not because it was fake but because presence/absence throws away copy
    NUMBER, which is the whole compositional signal for a ubiquitous family.
  - Copy-weighting asks "what is the mean environment of a randomly chosen
    copy?". That is the question, and it is the point estimate reported.

The clustering problem is therefore about the ERROR BAR, not the estimate:
n_copies overstates precision by ~sqrt(copies per bin). So every SE here is
cluster-robust with the bin as the cluster, and n_eff is Kish's effective sample
size (sum w)^2 / sum w^2 over per-bin copy counts. Quote n_eff, not n_copies.
For SVA the distinction barely matters (1.2 copies/bin); for Alu it is a factor
of ~3.

GC IS NOT A SUFFICIENT CONTROL, AND top_chrom_frac IS WHY. L1M3a came out with
the highest speckle residual AND the lowest lamina residual of any subfamily
while sitting at GC 0.384, i.e. below average. The explanation is that 26% of its
copies are on chr19, the most gene-dense and speckle-proximal chromosome in the
genome, whose compartment behaviour is not captured by its bin-level GC. So
chromosome concentration is reported per subfamily, and a subfamily with a high
top_chrom_frac is describing a chromosome, not a repeat family.

BIN CLUSTERS ARE NOT ENOUGH: THE SIGNAL IS AUTOCORRELATED OVER MEGABASES. The
bin-clustered SE above treats neighbouring 20 kb bins as independent, but
TSA-seq, GC and replication timing all vary over Mb-scale compartment domains,
so adjacent bins share most of their value and the bin-level SE overstates
precision by a large factor (it is what produced "+-0.001" and "~50 SE").
--block-mb B (default 2) clusters on B-Mb genomic blocks instead -- still the
Huber-White form, with a G/(G-1) small-sample factor -- so the error bar reflects
how many independent compartment-scale regions a subfamily actually samples.
n_blocks is reported next to n_eff. --block-mb 0 reproduces the bin-clustered
SEs exactly. The bin-level SE is kept as *_se_bin for comparison.

CHROMOSOME IDENTITY (--by-chrom). Neither GC nor RT absorbs it (L1M3a / chr19,
README). With --by-chrom the expected value is the stratum mean WITHIN the bin's
own chromosome (cells under --min-cell fall back to the genome-wide cell), so a
residual cannot come from which chromosomes a subfamily sits on.

NEGATIVE CONTROLS (on by default when data/hg38_rmsk.gtf.gz exists). All three
families come out mildly lamina-depleted by the same amount after GC x RT. A
shared offset like that is the signature of a BIN-level property -- repeat
density, mappability shrinking the log2 ratio -- not of anything L1/Alu/SVA
specific. Other repeat classes (LTR/ERV, DNA transposons, L2, MIR) are scored
the same way from the full rmsk table, as rows with level control_class /
control_family. If they carry the same offset, it is not a family result.

Output: results/nuclear/te_nuclear_position_<covariate>[_bychrom][_blk<B>mb][_ctl].tsv
(the bare _<covariate> name only with --block-mb 0, no --by-chrom, --no-controls).

Usage: te_nuclear_position.py [--min-bins N] [--bin N] [--covariate C]
                              [--block-mb B] [--by-chrom] [--no-controls]
"""
import argparse
import os
import sys
from collections import defaultdict

import numpy as np
import pyBigWig

PROJ = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
TSA = os.path.join(PROJ, "data", "tsa")
KEY = os.path.join(PROJ, "data", "te_copies", "te_copy_key.tsv")
CLS = os.path.join(PROJ, "data", "te_copies", "te_copy_class.tsv")
CACHE = os.path.join(PROJ, "cache")
RMSK = os.path.join(PROJ, "data", "hg38_rmsk.gtf.gz")
# Negative-control repeats: "Class" scores every family in the class plus the
# class as a whole; "Class/Family" scores that family alone.
CONTROLS = ("LTR", "DNA", "LINE/L2", "SINE/MIR")
OUT = os.path.join(PROJ, "results", "nuclear")

AXES = [("speckle", ["4DNFI625PP2A", "4DNFIFKMOD1L"]),
        ("lamina", ["4DNFINXMR3OD", "4DNFILYDJU8T"]),
        ("nucleolus_MKI67IP", ["4DNFIFNIK4HD", "4DNFIGU18ZPJ"]),
        ("nucleolus_POL1RE", ["4DNFICLC27JC", "4DNFICYLNXF2"])]


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--bin", type=int, default=20000)
    p.add_argument("--min-bins", type=int, default=50,
                   help="subfamilies occupying fewer usable BINS are dropped from "
                        "the per-subfamily table. Bins are the sample size here, "
                        "not copies -- see the docstring on pseudo-replication.")
    p.add_argument("--covariate", choices=("gc", "rt", "both"), default="both",
                   help="what to condition the residual on. gc = GC fraction "
                        "(strongest single predictor: R2 0.70 speckle / 0.43 "
                        "lamina). rt = replication timing from 16-fraction "
                        "Repli-seq (0.52 / 0.41 -- WEAKER alone, measured not "
                        "assumed). both = 2D grid, and it wins on both axes "
                        "(0.77 / 0.53) because RT carries information GC does "
                        "not, notably chromosome-scale structure. Default both.")
    p.add_argument("--joint-strata", type=int, default=15,
                   help="per-axis strata for --covariate both (15 -> 225 cells)")
    p.add_argument("--min-cell", type=int, default=20,
                   help="cells below this many bins fall back to the 1D GC "
                        "stratum mean rather than estimating from noise")
    p.add_argument("--min-s-total", type=float, default=1.0,
                   help="minimum summed S-phase signal for a bin's RT to be "
                        "trusted; RT is a ratio and is noise below this")
    p.add_argument("--block-mb", type=float, default=2.0,
                   help="cluster the SE on genomic blocks of this many Mb "
                        "(default 2); 0 = one 20 kb bin per cluster, the old, "
                        "far too optimistic SE")
    p.add_argument("--by-chrom", action="store_true",
                   help="expected value from the stratum mean within the bin's "
                        "own chromosome")
    p.add_argument("--no-controls", action="store_true",
                   help="skip the LTR/DNA/L2/MIR negative-control rows")
    p.add_argument("--rmsk", default=RMSK,
                   help="full UCSC rmsk table for the control repeats")
    p.add_argument("--gc-strata", type=int, default=50, dest="deciles",
                   help="number of equal-count GC strata for the residual. "
                        "Default 50, not 10: quantile strata are wildly unequal "
                        "in WIDTH (the top decile spans 0.194 GC units against "
                        "~0.013 in the middle) precisely where Alu concentrates "
                        "and the signal is steepest, so 10 leaves residual "
                        "within-stratum GC. Estimates converge by ~50 and are "
                        "stable to 500; see README.")
    return p.parse_args()


def load_bins(binsize):
    p = os.path.join(CACHE, "bin_covariates_%d.npz" % binsize)
    if not os.path.exists(p):
        sys.exit("missing %s -- run src/nuclear/bin_covariates.py first" % p)
    z = np.load(p)
    if int(z["binsize"]) != binsize:
        sys.exit("binsize mismatch")
    chroms = [str(x) for x in z["chroms"]]
    return (chroms, dict(zip(chroms, z["offsets"])), dict(zip(chroms, z["nbins"])),
            z["gc_frac"], z["n_frac"], z["sat_frac"])


def load_axis(accs, chroms, off, nb, binsize, total):
    """Mean of the replicate bigWigs, on the common 20 kb grid.

    bw.stats(..., nBins=n) is used rather than values(): the track is already
    piecewise-constant at 20 kb, so a binned mean reproduces it exactly while
    reading a fraction of the data.
    """
    acc = np.zeros(total, np.float64)
    seen = np.zeros(total, np.int32)
    for a in accs:
        path = os.path.join(TSA, "%s.bw" % a)
        if not os.path.exists(path):
            sys.exit("missing %s" % path)
        bw = pyBigWig.open(path)
        for c in chroms:
            n = int(nb[c])
            L = bw.chroms().get(c)
            if L is None:
                continue
            m = min(n, L // binsize)
            if m <= 0:
                continue
            v = np.array(bw.stats(c, 0, m * binsize, type="mean", nBins=m),
                         dtype=np.float64)
            s = int(off[c])
            good = np.isfinite(v)
            acc[s:s + m][good] += v[good]
            seen[s:s + m][good] += 1
        bw.close()
    out = np.full(total, np.nan)
    ok = seen == len(accs)          # require BOTH replicates to cover the bin
    out[ok] = acc[ok] / len(accs)
    return out


def main():
    a = parse_args()
    os.makedirs(OUT, exist_ok=True)
    chroms, off, nb, gc, nfrac, sfrac = load_bins(a.bin)
    total = int(sum(nb[c] for c in chroms))

    print("loading %d TSA-seq tracks over %d bins ..." % (
        sum(len(v) for _, v in AXES), total), flush=True)
    sig = {}
    for name, accs in AXES:
        sig[name] = load_axis(name and accs, chroms, off, nb, a.bin, total)
        v = sig[name]
        print("  %-18s %d bins with signal  mean %+.3f" % (
            name, np.isfinite(v).sum(), np.nanmean(v)), flush=True)

    # ---- replication timing, if it is being conditioned on ------------------
    rt = s_tot = None
    if a.covariate in ("rt", "both"):
        rp = os.path.join(CACHE, "repliseq_rt_%d.npz" % a.bin)
        if not os.path.exists(rp):
            sys.exit("missing %s -- run src/nuclear/repliseq_timing.py first" % rp)
        rz = np.load(rp)
        rt = rz["rt"].astype(np.float64)
        s_tot = rz["s_total"].astype(np.float64)
        print("\nRT loaded: %s, corr(RT,GC) = %+.3f"
              % (str(rz["direction"]), float(rz["corr_rt_gc"])))

    # ---- mask ----------------------------------------------------------------
    mask = (nfrac >= 0.10) | (sfrac >= 0.10) | ~np.isfinite(gc)
    for name in sig:
        mask |= ~np.isfinite(sig[name])
        mask |= sig[name] == 0.0
    if rt is not None:
        mask |= ~np.isfinite(rt) | (s_tot < a.min_s_total)
    usable = ~mask
    print("\nusable bins: %d of %d (%.1f%%)" % (usable.sum(), total,
                                                100.0 * usable.mean()))

    # ---- stratification -----------------------------------------------------
    def qstrat(cov, n):
        e = np.nanpercentile(cov[usable], np.linspace(0, 100, n + 1))
        e[0] -= 1e-9
        e[-1] += 1e-9
        s = np.full(total, -1, np.int32)
        s[usable] = np.clip(np.searchsorted(e, cov[usable], side="right") - 1,
                            0, n - 1)
        return s, e

    gstrat, gedges = qstrat(gc, a.deciles)
    if a.covariate == "gc":
        strat, ncell = gstrat, a.deciles
        print("conditioning on GC: %d strata, widths %.4f-%.4f"
              % (a.deciles, np.diff(gedges).min(), np.diff(gedges).max()))
    elif a.covariate == "rt":
        strat, redges = qstrat(rt, a.deciles)
        ncell = a.deciles
        print("conditioning on RT: %d strata, edges %.2f..%.2f"
              % (a.deciles, redges[0], redges[-1]))
    else:
        n = a.joint_strata
        sg, _ = qstrat(gc, n)
        sr, _ = qstrat(rt, n)
        strat = np.full(total, -1, np.int32)
        strat[usable] = sg[usable] * n + sr[usable]
        ncell = n * n
        cnt = np.bincount(strat[usable], minlength=ncell)
        thin = cnt < a.min_cell
        print("conditioning on GC x RT: %dx%d = %d cells; %d occupied, "
              "%d below --min-cell %d (those fall back to the GC stratum mean)"
              % (n, n, ncell, (cnt > 0).sum(), (thin & (cnt > 0)).sum(), a.min_cell))

    # Per-cell mean signal. Cells too thin to estimate fall back to the 1D GC
    # stratum mean, so a sparse corner of the GC x RT grid contributes its
    # marginal expectation rather than one bin's noise.
    smean = {}
    gmean = {}
    for name in sig:
        gm = np.array([sig[name][usable & (gstrat == d)].mean()
                       if (usable & (gstrat == d)).any() else np.nan
                       for d in range(a.deciles)])
        gmean[name] = gm
        m = np.full(ncell, np.nan)
        idx = strat[usable]
        v = sig[name][usable]
        sums = np.bincount(idx, weights=v, minlength=ncell)
        cnts = np.bincount(idx, minlength=ncell)
        good = cnts >= (a.min_cell if a.covariate == "both" else 1)
        m[good] = sums[good] / cnts[good]
        smean[name] = m

    # One expected-value array per axis, so the fallback is resolved once rather
    # than per subfamily. Where the joint cell was too thin, the bin takes its
    # marginal GC-stratum expectation.
    expect = {}
    for name in sig:
        e = np.full(total, np.nan)
        e[usable] = smean[name][strat[usable]]
        thin_bins = usable & ~np.isfinite(e)
        e[thin_bins] = gmean[name][gstrat[thin_bins]]
        expect[name] = e
        if thin_bins.any():
            pass
    # Bin -> chromosome rank; offsets are ascending by construction.
    ordered = sorted(chroms, key=lambda c: int(off[c]))
    obounds = np.array([int(off[c]) for c in ordered])
    chrom_of = np.searchsorted(obounds, np.arange(total), side="right") - 1

    if a.by_chrom:
        # Stratum mean within each chromosome; thin (chrom, cell) combinations
        # keep the genome-wide expectation computed above.
        idx2 = chrom_of[usable] * ncell + strat[usable]
        n2 = len(ordered) * ncell
        cnt2 = np.bincount(idx2, minlength=n2)
        good2 = cnt2 >= a.min_cell
        covered = good2[idx2].mean()
        print("--by-chrom: %d (chrom, cell) combinations occupied, %d with >= %d bins; "
              "%.1f%% of usable bins get a within-chromosome expectation, the rest "
              "keep the genome-wide one" % ((cnt2 > 0).sum(), good2.sum(), a.min_cell,
                                            100.0 * covered))
        if covered < 0.8:
            print("  !! under 80% covered: with --covariate both consider fewer "
                  "--joint-strata (e.g. 8) so chromosome x cell stays estimable")
        for name in sig:
            sums = np.bincount(idx2, weights=sig[name][usable], minlength=n2)
            m2 = np.where(good2, sums / np.maximum(cnt2, 1), np.nan)
            e = expect[name].copy()
            v = m2[idx2]
            ok2 = np.isfinite(v)
            eu = e[usable]
            eu[ok2] = v[ok2]
            e[usable] = eu
            expect[name] = e

    # Genomic blocks for the cluster-robust SE: (chromosome, floor(pos / B)).
    if a.block_mb > 0:
        bpb = max(1, int(round(a.block_mb * 1e6 / a.bin)))     # bins per block
        local = np.arange(total) - obounds[chrom_of]
        block_of = chrom_of.astype(np.int64) * (10 ** 6) + local // bpb
    else:
        block_of = np.arange(total)
    dec = np.nanpercentile(gc[usable], np.linspace(0, 100, 11))
    di = np.clip(np.searchsorted(dec, gc[usable], side="right") - 1, 0, 9)
    for nm in ("speckle", "lamina"):
        print("  %-8s by GC decile: %s" % (nm, np.round(
            [sig[nm][usable][di == d].mean() for d in range(10)], 2)))

    # ---- TE copies ----------------------------------------------------------
    print("\nreading TE copies ...", flush=True)
    kcls = {}
    for ln in open(CLS).readlines()[1:]:
        g, c = ln.rstrip("\n").split("\t")
        kcls[g] = c
    fam, sub, cls, binidx = [], [], [], []
    with open(KEY) as fh:
        fh.readline()
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            c = f[3]
            if c not in off:
                continue
            # midpoint decides the bin. te_copy_key is GTF 1-based inclusive, so
            # convert to 0-based before dividing; at 20 kb the off-by-one cannot
            # change a bin except exactly on a boundary, but be exact anyway.
            mid = ((int(f[4]) - 1) + int(f[5])) // 2
            b = mid // a.bin
            if b >= int(nb[c]):
                continue
            binidx.append(int(off[c]) + b)
            sub.append(f[1])
            fam.append(f[2])
            cls.append(kcls.get(f[0], "?"))
    binidx = np.array(binidx, np.int64)
    fam = np.array(fam)
    sub = np.array(sub)
    cls = np.array(cls)
    keep = usable[binidx]
    print("  %d copies, %d in usable bins (%.1f%%)"
          % (binidx.size, keep.sum(), 100.0 * keep.mean()))
    for f in ("Alu", "L1", "SVA"):
        k = fam == f
        nb_f = np.unique(binidx[k & keep]).size
        print("    %-4s %8d copies -> %8d usable (%.1f%% of this family) "
              "in %7d distinct bins (%.1f copies/bin)"
              % (f, k.sum(), (k & keep).sum(),
                 100.0 * (k & keep).sum() / max(k.sum(), 1), nb_f,
                 (k & keep).sum() / max(nb_f, 1)))

    binidx, fam, sub, cls = binidx[keep], fam[keep], sub[keep], cls[keep]

    names = [n for n, _ in AXES]

    def wstat(v, w, g=None):
        """Copy-weighted mean with a cluster-robust (Huber-White) SE.

        v and w are per-BIN: v the bin's value, w how many of this subfamily's
        copies fall in it. With g=None every bin is its own cluster:
        Var(m) = sum w^2 (v-m)^2 / (sum w)^2 -- the original, bin-clustered SE.
        With g (a cluster id per bin, e.g. its 2 Mb block) the weighted
        residuals are summed within each cluster first, times G/(G-1), so bins
        that share a compartment domain are not counted as independent.
        Returns (mean, se, n_clusters).
        """
        W = w.sum()
        m = float((w * v).sum() / W)
        if v.size < 2:
            return m, float("nan"), v.size
        if g is None:
            return m, float(np.sqrt((w ** 2 * (v - m) ** 2).sum()) / W), v.size
        _, inv = np.unique(g, return_inverse=True)
        cs = np.bincount(inv, weights=w * (v - m))
        G = cs.size
        if G < 2:
            return m, float("nan"), G
        return m, float(np.sqrt((cs ** 2).sum() * G / (G - 1)) / W), G

    def rows(labels, tag, bidx=None, famarr=None):
        bidx = binidx if bidx is None else bidx
        famarr = fam if famarr is None else famarr
        out = []
        for lab in sorted(set(labels)):
            k = labels == lab
            ub, w = np.unique(bidx[k], return_counts=True)
            w = w.astype(np.float64)
            n_bins = ub.size
            n_cop = int(k.sum())
            n_eff = float(w.sum() ** 2 / (w ** 2).sum())
            ci = np.searchsorted(obounds, ub, side="right") - 1
            _, cc = np.unique(ci, return_counts=True)
            r = {"level": tag, "name": lab, "n_copies": n_cop, "n_bins": n_bins,
                 "n_eff": n_eff, "copies_per_bin": n_cop / float(n_bins),
                 "top_chrom_frac": float(cc.max()) / n_bins,
                 "gc_mean": float((w * gc[ub]).sum() / w.sum())}
            if tag in ("subfamily", "control_family"):
                fs = set(famarr[k])
                r["family"] = fs.pop() if len(fs) == 1 else "|".join(sorted(fs))
            else:
                r["family"] = lab
            g = block_of[ub] if a.block_mb > 0 else None
            for nm in names:
                v = sig[nm][ub]
                m, se, nblk = wstat(v, w, g)
                mr, ser, _ = wstat(v - expect[nm][ub], w, g)
                r["%s_mean" % nm] = m
                r["%s_se" % nm] = se
                r["%s_resid" % nm] = mr
                r["%s_resid_se" % nm] = ser
                r["%s_resid_se_bin" % nm] = wstat(v - expect[nm][ub], w)[1]
            r["n_blocks"] = nblk
            lm = sig["lamina"][ub] - sig["nucleolus_MKI67IP"][ub]
            lmr = ((sig["lamina"][ub] - expect["lamina"][ub])
                   - (sig["nucleolus_MKI67IP"][ub]
                      - expect["nucleolus_MKI67IP"][ub]))
            r["lam_minus_nuc"], r["lam_minus_nuc_se"], _ = wstat(lm, w, g)
            r["lam_minus_nuc_resid"], r["lam_minus_nuc_resid_se"], _ = wstat(lmr, w, g)
            out.append(r)
        return out

    allrows = rows(fam, "family")
    subrows = [r for r in rows(sub, "subfamily") if r["n_bins"] >= a.min_bins]

    # ---- negative-control repeat classes ------------------------------------
    ctlrows = []
    if not a.no_controls:
        if not os.path.exists(a.rmsk):
            print("\n(no %s -- negative-control rows skipped)" % a.rmsk)
        else:
            import gzip
            want_cls = {c for c in CONTROLS if "/" not in c}
            want_fam = {c for c in CONTROLS if "/" in c}
            cb, cc, cf = [], [], []
            opener = gzip.open if a.rmsk.endswith(".gz") else open
            with opener(a.rmsk, "rt") as fh:
                for ln in fh:
                    if ln[0] == "#":
                        continue
                    f = ln.split("\t", 13)
                    rc, rf = f[11], f[12]
                    cf_name = "%s/%s" % (rc, rf)
                    if rc not in want_cls and cf_name not in want_fam:
                        continue
                    if "?" in rc or "?" in rf:           # uncertain annotations
                        continue
                    c = f[5]
                    if c not in off:
                        continue
                    b = ((int(f[6]) + int(f[7])) // 2) // a.bin   # 0-based midpoint
                    if b >= int(nb[c]):
                        continue
                    cb.append(int(off[c]) + b); cc.append(rc); cf.append(cf_name)
            cb = np.array(cb, np.int64); cc = np.array(cc); cf = np.array(cf)
            ck = usable[cb]
            cb, cc, cf = cb[ck], cc[ck], cf[ck]
            print("\nnegative controls: %d copies in usable bins (%s)"
                  % (cb.size, ", ".join(CONTROLS)))
            in_cls = np.isin(cc, list(want_cls))
            ctlrows = rows(cc[in_cls], "control_class", cb[in_cls], cc[in_cls])
            ctlrows += [r for r in rows(cf, "control_family", cb, cc)
                        if r["n_bins"] >= a.min_bins]
    # genome background, for reference
    nb_u = int(usable.sum())
    bg = {"level": "background", "name": "all_usable_bins", "family": "-",
          "n_copies": nb_u, "n_bins": nb_u, "n_eff": float(nb_u),
          "copies_per_bin": 1.0, "top_chrom_frac": float("nan"),
          "gc_mean": float(gc[usable].mean()),
          "lam_minus_nuc": float((sig["lamina"][usable]
                                  - sig["nucleolus_MKI67IP"][usable]).mean()),
          "lam_minus_nuc_resid": 0.0, "lam_minus_nuc_se": float("nan"),
          "lam_minus_nuc_resid_se": float("nan")}
    bg["n_blocks"] = int(np.unique(block_of[usable]).size)
    for nm in names:
        bg["%s_mean" % nm] = float(sig[nm][usable].mean())
        bg["%s_resid" % nm] = 0.0
        bg["%s_se" % nm] = float("nan")
        bg["%s_resid_se" % nm] = float("nan")
        bg["%s_resid_se_bin" % nm] = float("nan")

    legacy = a.block_mb <= 0 and not a.by_chrom and a.no_controls
    cols = (["level", "name", "family", "n_copies", "n_bins", "n_eff"]
            + ([] if legacy else ["n_blocks"])
            + ["copies_per_bin", "top_chrom_frac", "gc_mean"]
            + ["%s_%s" % (n, s) for n in names
               for s in (("mean", "se", "resid", "resid_se") if legacy else
                         ("mean", "se", "resid", "resid_se", "resid_se_bin"))]
            + ["lam_minus_nuc", "lam_minus_nuc_se",
               "lam_minus_nuc_resid", "lam_minus_nuc_resid_se"])
    suffix = a.covariate
    if a.by_chrom:
        suffix += "_bychrom"
    if a.block_mb > 0:
        suffix += "_blk%gmb" % a.block_mb
    if not a.no_controls and ctlrows:
        suffix += "_ctl"
    path = os.path.join(OUT, "te_nuclear_position_%s.tsv" % suffix)
    with open(path, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in ([bg] + allrows + sorted(subrows, key=lambda x: (x["family"], x["name"]))
                  + ctlrows):
            fh.write("\t".join(
                ("%.5g" % r[c]) if isinstance(r[c], float) else str(r.get(c, ""))
                for c in cols) + "\n")

    # ---- report -------------------------------------------------------------
    print("\n=== family level: raw_mean / GC-residual (log2 TSA-seq) ===")
    print("%-6s %9s %8s %8s %6s  %s" % ("fam", "copies", "bins", "n_eff", "GC",
                                        "  ".join("%-15s" % n[:15] for n in names)))
    for r in [bg] + allrows:
        print("%-6s %9d %8d %8.0f %6.3f  %s" % (
            r["name"][:6], r["n_copies"], r["n_bins"], r["n_eff"], r["gc_mean"],
            "  ".join("%+6.3f/%+6.3f" % (r["%s_mean" % n], r["%s_resid" % n])
                      for n in names)))
    print("\n=== residual with cluster-robust SE (%s = cluster) ==="
          % ("%g Mb block" % a.block_mb if a.block_mb > 0 else "bin"))
    for r in allrows + [r for r in ctlrows if r["level"] == "control_class"]:
        print("  %-5s %s" % (r["name"][:5], "  ".join(
            "%-9s %+6.3f+-%.3f" % (n[:9], r["%s_resid" % n], r["%s_resid_se" % n])
            for n in ("speckle", "lamina", "nucleolus_MKI67IP"))))
    if a.block_mb > 0:
        print("  (bin-clustered SE for comparison: %s)" % ", ".join(
            "%s lamina %.4f" % (r["name"], r["lamina_resid_se_bin"]) for r in allrows))
    if ctlrows:
        print("\n=== negative controls vs TE families, lamina residual ===")
        for r in allrows + ctlrows:
            if r["level"] in ("family", "control_class", "control_family"):
                print("  %-15s %-14s %+7.3f +- %.3f   (%d copies, %d blocks)"
                      % (r["level"], r["name"][:14], r["lamina_resid"],
                         r["lamina_resid_se"], r["n_copies"], r["n_blocks"]))

    print("\n=== lamina - nucleolus, the contrast GC does not predict ===")
    for r in [bg] + allrows:
        print("  %-6s raw %+.3f   GC-residual %+.3f  (SE %.4f)"
              % (r["name"][:6], r["lam_minus_nuc"], r["lam_minus_nuc_resid"],
                 r["lam_minus_nuc_se"]))

    print("\n=== nucleolar antibody agreement (should track each other) ===")
    for r in allrows:
        print("  %-4s MKI67IP %+.3f   POL1RE %+.3f   diff %+.3f"
              % (r["name"][:4], r["nucleolus_MKI67IP_mean"],
                 r["nucleolus_POL1RE_mean"],
                 r["nucleolus_MKI67IP_mean"] - r["nucleolus_POL1RE_mean"]))

    def show(title, keyf, sekey):
        top = sorted(subrows, key=lambda r: -r[keyf])[:8]
        bot = sorted(subrows, key=lambda r: r[keyf])[:8]
        print("\n--- %s: highest / lowest subfamilies (>=%d bins) ---"
              % (title, a.min_bins))
        print("     %8s %8s %5s %6s %6s  %s" % ("value", "SE", "bins", "GC",
                                                "topchr", "subfamily"))
        for grp in (top, ["..."], bot):
            for r in grp:
                if r == "...":
                    print("     ...")
                    continue
                flag = " <-- chrom-driven" if r["top_chrom_frac"] > 0.15 else ""
                print("     %+8.3f %8.3f %5d %6.3f %6.2f  %-12s %-4s%s"
                      % (r[keyf], r[sekey], r["n_bins"], r["gc_mean"],
                         r["top_chrom_frac"], r["name"][:12], r["family"], flag))

    for axis in ("speckle", "lamina"):
        show("%s GC-residual" % axis, "%s_resid" % axis, "%s_resid_se" % axis)
    show("lamina-minus-nucleolus GC-residual", "lam_minus_nuc_resid",
         "lam_minus_nuc_resid_se")

    conc = [r for r in subrows if r["top_chrom_frac"] > 0.15]
    if conc:
        print("\n%d of %d subfamilies have >15%% of their bins on one chromosome; "
              "those rows describe a chromosome, not a family." % (len(conc), len(subrows)))

    print("\nwrote %s  (%d rows: 1 background, %d family, %d subfamily, %d control)"
          % (path, 1 + len(allrows) + len(subrows) + len(ctlrows), len(allrows),
             len(subrows), len(ctlrows)))


if __name__ == "__main__":
    main()
