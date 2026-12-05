#!/usr/bin/env python
"""Is antisense TE signal a library artefact of sense signal?

WHY. Two library artefacts make antisense reads in proportion to sense
abundance at the same copy: strand bleed-through (a fixed share of every
transcript's fragments lands on the wrong strand) and template switching during
cDNA synthesis (more common in the Takara SMARTer chemistry). Either way the
artefact predicts, per copy,
    antisense ~= r * sense,   r = f / (1 - f)
with f the library's bleed fraction (04: antisense_frac on housekeeping genes).
Genuine antisense transcription has no reason to track the copy's own sense
reads. K562 NEB and Takara libraries differ in antisense share (about 60% vs
36% of TE fragments), which is what made this worth testing.

WHAT. Unique fragments per copy (05: work/counts_unique), per library, split by
family and genomic context (08). Context matters: an intron_opp copy's
antisense reads ARE host pre-mRNA, so the artefact question is cleanest for
intergenic copies (no host on either strand) and intron_same copies (antisense
= against the host).

intron_same copies whose antisense strand lies in another gene's body (any
biotype, padded by ANTI_PAD, from 08's builder) are dropped: their antisense
reads may be that gene's.

THE ARTEFACT NULL IS SIMULATED. The first version compared with analytic
predictions -- anti_zero_s = 0 and a flat anti/sense ratio across sense
quartiles -- which are wrong for counts: a copy with true rate mu has
sense ~ Pois(mu) and, under pure artefact, anti ~ Pois(r mu) independently, so
copies observed at sense 0 still carry artefact antisense, and quartiles cut on
OBSERVED sense regress to the mean (the lowest quartile shows a HIGH ratio).
Here, per (library, family, context), mu gets a gamma prior fitted to the sense
counts by moments; each copy's posterior mu | sense is Gamma(k + s, theta /
(1 + theta)); antisense is drawn as Pois(r mu) NSIM times, and every statistic
is computed on the simulated antisense with the SAME observed-sense quartiles.
A unit test (--selftest) checks that data generated under the artefact gives
excess ~0 on every statistic.

Columns per (library, family, context):
  bleed_f      library bleed fraction f (04); r = f / (1 - f)
  sense, anti  summed unique fragments (featureCounts fractions kept as floats)
  anti_sim     mean simulated antisense under pure artefact
  log2_excess  log2(anti / anti_sim): ~0 = consistent with pure artefact
  anti_zero_s, anti_zero_s_sim   share of antisense on copies with sense 0
  ratio_q1..q4, ratio_q1..q4_sim anti/sense in observed-sense quartiles
  rho, rho_sim Spearman of sense and antisense over copies with any fragment

Writes results/antisense_artefact.tsv (all libraries, all cell lines).

Usage: 26_antisense_artefact.py [counts_unique_dir] [strandedness.tsv]
"""
import os
import sys
from collections import defaultdict

import importlib.util

import numpy as np

import paths  # noqa: E402

ROOT = paths.ROOT
CNT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(paths.WORK, "counts_unique")
STRAND = sys.argv[2] if len(sys.argv) > 2 else os.path.join(ROOT, "results", "strandedness.tsv")
OUT = os.environ.get("OUT") or os.path.join(ROOT, "results", "antisense_artefact.tsv")
CONTEXTS = ("intergenic", "intron_same", "intron_opp", "all")
NSIM = int(os.environ.get("NSIM", "50"))
SEED = 1


def read_fc(path):
    ids, n = [], []
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or line.startswith("Geneid"):
                continue
            f = line.rstrip("\n").split("\t")
            ids.append(f[0])
            n.append(float(f[-1]))
    return ids, np.array(n, np.float64)


def ranks(x):
    order = np.argsort(x, kind="mergesort")
    r = np.empty(x.size)
    r[order] = np.arange(x.size)
    xs = x[order]                                     # average ties
    b = np.r_[0, np.flatnonzero(np.diff(xs)) + 1, x.size]
    for a, c in zip(b[:-1], b[1:]):
        r[order[a:c]] = (a + c - 1) / 2
    return r


def spearman(a, b):
    if a.size < 3:
        return float("nan")
    ra, rb = ranks(a), ranks(b)
    ra -= ra.mean()
    rb -= rb.mean()
    d = np.sqrt((ra * ra).sum() * (rb * rb).sum())
    return float((ra * rb).sum() / d) if d else float("nan")


def stats(ss, aa):
    """anti_zero_s, quartile ratios (cut on ss), rho -- for one antisense vector."""
    A = aa.sum()
    pos = ss > 0
    qs = [float("nan")] * 4
    if pos.sum() >= 8:
        edges = np.quantile(ss[pos], [0.25, 0.5, 0.75])
        q = np.searchsorted(edges, ss[pos], side="right")
        qs = []
        for k in range(4):
            sk = ss[pos][q == k].sum()
            qs.append(aa[pos][q == k].sum() / sk if sk else float("nan"))
    any_ = (ss + aa) > 0
    return ([(aa[~pos].sum() / A) if A else float("nan")] + qs
            + [spearman(ss[any_], aa[any_])])


def simulate(ss, r, rng, nsim=NSIM):
    """Mean of stats() over antisense simulated under pure artefact (docstring)."""
    m, v = ss.mean(), ss.var()
    if m <= 0:
        return float("nan"), [float("nan")] * 6
    od = max(v - m, 1e-9 * m)                       # gamma variance of mu
    k, theta = m * m / od, od / m
    shape, scale = k + ss, theta / (1 + theta)
    tot, acc = 0.0, np.zeros(6)
    for _ in range(nsim):
        aa = rng.poisson(r * rng.gamma(shape, scale)).astype(np.float64)
        tot += aa.sum()
        acc += np.array(stats(ss, aa), float)
    return tot / nsim, list(acc / nsim)


def selftest():
    rng = np.random.default_rng(7)
    mu = rng.gamma(0.3, 20.0, 20000)
    ss = rng.poisson(mu).astype(float)
    r = 0.05
    aa = rng.poisson(r * mu).astype(float)
    obs = stats(ss, aa)
    sim_tot, sim = simulate(ss, r, np.random.default_rng(8), 100)
    print("selftest  anti %.0f sim %.0f | zero_s %.3f sim %.3f | q1 %.3f sim %.3f | q4 %.3f sim %.3f"
          % (aa.sum(), sim_tot, obs[0], sim[0], obs[1], sim[1], obs[4], sim[4]))
    assert abs(np.log2(aa.sum() / sim_tot)) < 0.1
    assert abs(obs[0] - sim[0]) < 0.03 and abs(obs[1] - sim[1]) < 0.02 and abs(obs[4] - sim[4]) < 0.01
    print("selftest ok")


def main():
    if "--selftest" in sys.argv:
        selftest()
        return
    _spec = importlib.util.spec_from_file_location("ctx08", os.path.join(os.path.dirname(
        os.path.abspath(__file__)), "08_context.py"))
    ctx08 = importlib.util.module_from_spec(_spec)
    _argv, sys.argv[:] = sys.argv[:], sys.argv[:1]
    _spec.loader.exec_module(ctx08)
    sys.argv[:] = _argv
    bodies, _ = ctx08.load_genes_all(paths.GTF)
    abody = {}
    for (c, st), iv in bodies.items():
        abody[(c, st)] = ctx08.merge([[max(1, a - ctx08.ANTI_PAD), b + ctx08.ANTI_PAD] for a, b in iv])
    abs_ = {k: (np.array([a for a, _ in v], np.int64), np.array([b for _, b in v], np.int64))
            for k, v in abody.items()}

    def in_other_body(chrom, s, e, strand):
        other = "-" if strand == "+" else "+"
        if (chrom, other) not in abs_:
            return False
        a, b = abs_[(chrom, other)]
        i = np.searchsorted(a, e, side="right") - 1
        return i >= 0 and b[i] >= s
    rng = np.random.default_rng(SEED)
    bleed = {}
    with open(STRAND) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            bleed[f[0]] = float(f[4])
    fam, ctx, coords = {}, {}, {}
    with open(os.path.join(paths.DATA_DIR, "te_copy_key.tsv")) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            fam[f[0]] = f[2]
            coords[f[0]] = (f[3], int(f[4]), int(f[5]), f[6])
    with open(os.path.join(paths.DATA_DIR, "te_context.tsv")) as fh:
        next(fh)
        for line in fh:
            g, c = line.rstrip("\n").split("\t")
            ctx[g] = c
    dropped = 0
    for g, c in ctx.items():
        if c == "intron_same" and g in coords and in_other_body(*coords[g]):
            ctx[g] = "intron_same_overlapped"
            dropped += 1
    print("intron_same copies dropped (antisense strand inside another gene body): %d" % dropped)
    with open(os.path.join(ROOT, "config", "runs.tsv")) as fh:
        next(fh)
        runs = [l.rstrip("\n").split("\t")[:2] for l in fh if l.strip()]

    rows = []
    for sample, fraction in runs:
        ps = os.path.join(CNT, "%s.sense.txt" % sample)
        pa = os.path.join(CNT, "%s.antisense.txt" % sample)
        if not (os.path.exists(ps) and os.path.exists(pa)) or sample not in bleed:
            continue
        ids, s = read_fc(ps)
        ids_a, a = read_fc(pa)
        assert ids == ids_a, "sense/antisense SAF order differs for %s" % sample
        f = bleed[sample]
        r = f / (1 - f) if f < 1 else float("inf")
        famv = np.array([fam.get(i, "") for i in ids])
        ctxv = np.array([ctx.get(i, "") for i in ids])
        for fm in sorted(set(famv) - {""}):
            for cx in CONTEXTS:
                m = (famv == fm) & ((ctxv == cx) if cx != "all" else True)
                ss, aa = s[m], a[m]
                S, A = float(ss.sum()), float(aa.sum())
                obs = stats(ss, aa)
                sim_tot, sim = simulate(ss, r, rng)
                rows.append(dict(
                    sample=sample, fraction=fraction, family=fm, context=cx,
                    n_copies=int(m.sum()), bleed_f=f, sense=S, anti=A, anti_sim=sim_tot,
                    log2_excess=np.log2((A + 0.5) / (sim_tot + 0.5)),
                    anti_zero_s=obs[0], anti_zero_s_sim=sim[0],
                    ratio_q1=obs[1], ratio_q2=obs[2], ratio_q3=obs[3], ratio_q4=obs[4],
                    ratio_q1_sim=sim[1], ratio_q2_sim=sim[2], ratio_q3_sim=sim[3], ratio_q4_sim=sim[4],
                    rho=obs[5], rho_sim=sim[5]))

    cols = ["sample", "fraction", "family", "context", "n_copies", "bleed_f", "sense", "anti",
            "anti_sim", "log2_excess", "anti_zero_s", "anti_zero_s_sim", "ratio_q1", "ratio_q2",
            "ratio_q3", "ratio_q4", "ratio_q1_sim", "ratio_q2_sim", "ratio_q3_sim", "ratio_q4_sim",
            "rho", "rho_sim"]
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for x in rows:
            fh.write("\t".join(("%.5g" % x[c]) if isinstance(x[c], (float, np.floating))
                               else str(x[c]) for c in cols) + "\n")
    print("%-26s %-4s %-11s %7s %10s %10s %8s %13s %13s" % (
        "sample", "fam", "context", "bleed", "sense", "anti", "log2exc", "zero_s/sim", "rho/sim"))
    for x in rows:
        if x["context"] in ("intergenic", "intron_same"):
            print("%-26s %-4s %-11s %7.4f %10.0f %10.0f %+8.2f %6.3f/%6.3f %6.2f/%6.2f" % (
                x["sample"], x["family"], x["context"], x["bleed_f"], x["sense"], x["anti"],
                x["log2_excess"], x["anti_zero_s"], x["anti_zero_s_sim"], x["rho"], x["rho_sim"]))
    print("wrote %s" % OUT)


if __name__ == "__main__":
    main()
