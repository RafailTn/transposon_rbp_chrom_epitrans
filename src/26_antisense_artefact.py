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

Columns per (library, family, context):
  bleed_f      library bleed fraction f (04)
  sense, anti  summed unique fragments
  anti_expect  r * sense: the antisense the artefact alone would produce
  log2_excess  log2(anti / anti_expect). ~0 = consistent with pure artefact;
               >> 0 = more antisense than bleed-through can make
  anti_zero_s  share of antisense fragments on copies with NO sense fragment
               (an artefact cannot put reads there)
  ratio_q1..q4 anti/sense within quartiles of sense-expressing copies (by sense
               count). Artefact: flat, at ~r. Independent antisense: falls with
               sense depth.
  rho          Spearman correlation of sense and antisense counts over copies
               with any fragment

Writes results/antisense_artefact.tsv (all libraries, all cell lines).

Usage: 26_antisense_artefact.py [counts_unique_dir] [strandedness.tsv]
"""
import os
import sys
from collections import defaultdict

import numpy as np

import paths  # noqa: E402

ROOT = paths.ROOT
CNT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(paths.WORK, "counts_unique")
STRAND = sys.argv[2] if len(sys.argv) > 2 else os.path.join(ROOT, "results", "strandedness.tsv")
OUT = os.path.join(ROOT, "results", "antisense_artefact.tsv")
CONTEXTS = ("intergenic", "intron_same", "intron_opp", "all")


def read_fc(path):
    ids, n = [], []
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or line.startswith("Geneid"):
                continue
            f = line.rstrip("\n").split("\t")
            ids.append(f[0])
            n.append(int(float(f[-1])))
    return ids, np.array(n, np.int64)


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


def main():
    bleed = {}
    with open(STRAND) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            bleed[f[0]] = float(f[4])
    fam, ctx = {}, {}
    with open(os.path.join(ROOT, "data", "te_copy_key.tsv")) as fh:
        next(fh)
        for line in fh:
            f = line.split("\t", 3)
            fam[f[0]] = f[2]
    with open(os.path.join(ROOT, "data", "te_context.tsv")) as fh:
        next(fh)
        for line in fh:
            g, c = line.rstrip("\n").split("\t")
            ctx[g] = c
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
                S, A = int(ss.sum()), int(aa.sum())
                exp = r * S
                pos = ss > 0
                qs = []
                if pos.sum() >= 8:
                    edges = np.quantile(ss[pos], [0.25, 0.5, 0.75])
                    q = np.searchsorted(edges, ss[pos], side="right")
                    for k in range(4):
                        sk = ss[pos][q == k].sum()
                        qs.append(aa[pos][q == k].sum() / sk if sk else float("nan"))
                else:
                    qs = [float("nan")] * 4
                any_ = (ss + aa) > 0
                rows.append(dict(
                    sample=sample, fraction=fraction, family=fm, context=cx,
                    n_copies=int(m.sum()), bleed_f=f, sense=S, anti=A, anti_expect=exp,
                    log2_excess=np.log2((A + 0.5) / (exp + 0.5)),
                    anti_zero_s=(aa[~pos].sum() / A) if A else float("nan"),
                    ratio_q1=qs[0], ratio_q2=qs[1], ratio_q3=qs[2], ratio_q4=qs[3],
                    rho=spearman(ss[any_].astype(float), aa[any_].astype(float))))

    cols = ["sample", "fraction", "family", "context", "n_copies", "bleed_f", "sense", "anti",
            "anti_expect", "log2_excess", "anti_zero_s", "ratio_q1", "ratio_q2", "ratio_q3",
            "ratio_q4", "rho"]
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for x in rows:
            fh.write("\t".join(("%.5g" % x[c]) if isinstance(x[c], (float, np.floating))
                               else str(x[c]) for c in cols) + "\n")
    print("%-26s %-4s %-11s %7s %10s %10s %8s %7s %6s" % (
        "sample", "fam", "context", "bleed", "sense", "anti", "log2exc", "zero_s", "rho"))
    for x in rows:
        if x["context"] in ("intergenic", "intron_same"):
            print("%-26s %-4s %-11s %7.4f %10d %10d %+8.2f %7.3f %6.2f" % (
                x["sample"], x["family"], x["context"], x["bleed_f"], x["sense"], x["anti"],
                x["log2_excess"], x["anti_zero_s"], x["rho"]))
    print("wrote %s" % OUT)


if __name__ == "__main__":
    main()
