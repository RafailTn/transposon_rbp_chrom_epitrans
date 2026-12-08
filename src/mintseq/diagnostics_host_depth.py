#!/usr/bin/env python
"""Depth-stratified host-context comparison for the MINT-Seq m6A ratio.

WHY. The README's host-context table compares class medians of the per-copy
log2 IP/input across classes whose input depth differs ~6x (intergenic sense
channel median input 0.40, intronic_sense 2.56). A third of tested copies have
zero IP signal; each of those gets log2(eps / (input + eps)), a value fixed by
its own input depth and the pseudocount. So an unstratified class median is
largely the class's IP-zero fraction, which is a sampling property of depth --
the same artefact the iMARGI stage found ("more local" from low per-copy depth).

WHAT. Three claims from README "Host context" are re-tested with input depth
held flat:

  A  sense channel:     intronic_sense (= host pre-mRNA) vs intergenic
                        ("host pre-mRNA lifts the sense channel")
  B  antisense channel: intronic_anti (= host pre-mRNA) vs intergenic
                        ("host pre-mRNA does not lift the antisense channel")
  C  host vs host:      intronic_anti antisense channel vs intronic_sense
                        sense channel -- both are host pre-mRNA, differing in
                        whether the TE sequence inside it is antisense or sense
                        ("antisense TE sequence is depleted inside a genuine
                        transcript")

Strata are family (Alu/L1/SVA) x input-density quantile bin, the bin edges
computed on the pooled copies of the two groups being compared, so both groups
share them. Per stratum two statistics:

  d_med  difference in median log2fc (group 1 - group 2). Depends on eps.
  d_det  difference in the fraction of copies with any IP signal. Does not
         depend on eps at all; within a depth bin a higher detection rate is
         more IP per unit input.
  d_ros  difference in log2(sum IP / sum input) over the stratum's copies.
         Also eps-free, and uses every copy including the IP zeros.

d_med is the weakest of the three. In low-depth bins over half the copies have
zero IP, so the median IS the zero-IP value, and d_med jumps by 1-2 log2 units
in whichever bin one group's detection rate crosses 50% before the other's.
Quote d_det and d_ros; d_med is kept to connect to the README's medians.

Combined over strata with weights n1*n2/(n1+n2) (fixed at the point estimate).
CIs from a block bootstrap: chromosome x 1 Mb blocks resampled with
replacement, shared by every comparison in a replicate, so neighbouring copies
in one host transcript move together (copy-level tests ignore this).

Copies, input floor and eps are as in enrich_m6a.py (floor from ALL copies per
orientation; eps = 0.5 * floor), and eps is also scaled by --eps-mult values for
sensitivity. Comparison C spans two orientations whose eps differ; it is run
with each orientation's eps applied to both channels.

Writes new files only:
  results/mintseq/host_depth_strata.tsv    per stratum, eps x1
  results/mintseq/host_depth_summary.tsv   combined effect + CI per eps

Usage: diagnostics_host_depth.py [results_dir] [--bins N] [--boot N]
                                 [--block-mb M] [--min-cell N]
"""
import argparse
import gzip
import os
import sys

import numpy as np

PROJ = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

ap = argparse.ArgumentParser()
ap.add_argument("results_dir", nargs="?", default=os.path.join(PROJ, "results", "mintseq"))
ap.add_argument("--classes", default=os.path.join(PROJ, "data", "mintseq", "te_copy_class_hg19.tsv"))
ap.add_argument("--key", default=os.path.join(PROJ, "data", "mintseq", "te_copy_key_hg19.tsv"))
ap.add_argument("--bins", type=int, default=20)
ap.add_argument("--boot", type=int, default=200)
ap.add_argument("--block-mb", type=float, default=1.0)
ap.add_argument("--min-cell", type=int, default=20,
                help="drop a stratum unless both groups have this many copies")
ap.add_argument("--min-input-frac", type=float, default=0.25)
ap.add_argument("--eps-mult", default="0.1,0.5,1,2")
ap.add_argument("--seed", type=int, default=0)
args = ap.parse_args()
RES = args.results_dir
EPS_MULT = [float(x) for x in args.eps_mult.split(",")]


def load():
    totals = {}
    with open(os.path.join(RES, "library_totals.tsv")) as fh:
        next(fh)
        for line in fh:
            s, st, v = line.rstrip("\n").split("\t")
            totals[(s, st)] = float(v)
    cols = [f"{s}_{o}" for s in ("mint_r1", "mint_r2", "tt_r1", "tt_r2") for o in ("sense", "anti")]
    chrom, start, end, subfam, plus, length = [], [], [], [], [], []
    raw = {c: [] for c in cols}
    with gzip.open(os.path.join(RES, "te_copy_signal.tsv.gz"), "rt") as fh:
        ci = {c: i for i, c in enumerate(fh.readline().rstrip("\n").split("\t"))}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            chrom.append(f[ci["chrom"]])
            start.append(int(f[ci["start"]]))
            end.append(int(f[ci["end"]]))
            subfam.append(f[ci["subfamily"]])
            plus.append(f[ci["strand"]] == "+")
            length.append(int(f[ci["length"]]))
            for c in cols:
                raw[c].append(float(f[ci[c]]))
    # Same row-for-row guard as enrich_m6a.py: a stale key misassigns every class.
    with open(args.key) as fh:
        next(fh)
        kc = [(f[3], int(f[4]), int(f[5])) for f in (l.rstrip("\n").split("\t") for l in fh)]
    if kc != [(c, s + 1, e) for c, s, e in zip(chrom, start, end)]:
        sys.exit(f"{args.key} does not match the signal table row-for-row")
    with open(args.classes) as fh:
        next(fh)
        cls = np.array([l.rstrip("\n").split("\t")[1] for l in fh])
    if len(cls) != len(chrom):
        sys.exit("class table length mismatch")
    d = dict(chrom=np.array(chrom), start=np.array(start), cls=cls,
             plus=np.array(plus), length=np.array(length, float),
             fam=np.array(["Alu" if s.startswith("Alu") else "L1" if s.startswith("L1") else "SVA"
                           for s in subfam]))
    for c in cols:
        raw[c] = np.array(raw[c], float)
    return d, raw, totals


def channel(d, raw, totals, orient):
    """ip, input density, ok mask and base eps for one orientation (as enrich_m6a.py)."""
    key = "sense" if orient == "sense" else "anti"
    from_pos = d["plus"] if orient == "sense" else ~d["plus"]

    def dens(s):
        tot = np.where(from_pos, totals[(s, "pos")], totals[(s, "neg")])
        return raw[f"{s}_{key}"] / (d["length"] * tot) * 1e9

    ip = dens("mint_r1") + dens("mint_r2")
    inp = dens("tt_r1") + dens("tt_r2")
    floor = args.min_input_frac * np.median(inp[inp > 0])
    return ip, inp, inp >= floor, 0.5 * floor


def wmedian(v_sorted, w):
    """Weighted median of pre-sorted values; nan if total weight is zero."""
    cw = np.cumsum(w)
    if cw[-1] <= 0:
        return np.nan
    return v_sorted[np.searchsorted(cw, 0.5 * cw[-1])]


def main():
    d, raw, totals = load()
    n = len(d["cls"])
    print(f"loaded {n} copies")
    ch = {o: channel(d, raw, totals, o) for o in ("sense", "antisense")}
    for o, (ip, inp, ok, eps) in ch.items():
        print(f"  {o:9s} floor {2 * eps:.4g}  eps {eps:.4g}  ok {ok.sum()}  IP==0 among ok {(ip[ok] == 0).mean():.3f}")

    # Blocks for the bootstrap.
    blk_size = int(args.block_mb * 1e6)
    blk_key = np.char.add(np.char.add(d["chrom"], ":"), (d["start"] // blk_size).astype(str))
    _, blk = np.unique(blk_key, return_inverse=True)
    n_blk = blk.max() + 1
    rng = np.random.default_rng(args.seed)
    boot_w = [np.bincount(rng.integers(0, n_blk, n_blk), minlength=n_blk).astype(float)
              for _ in range(args.boot)]
    print(f"{n_blk} blocks of {args.block_mb:g} Mb, {args.boot} bootstrap replicates")

    # (name, label1, (class, orient) group 1, label2, group 2, eps orientation(s))
    comps = [
        ("A_sense_host_vs_intergenic", ("intronic_sense", "sense"), ("intergenic", "sense"), ["sense"]),
        ("B_anti_host_vs_intergenic", ("intronic_anti", "antisense"), ("intergenic", "antisense"), ["antisense"]),
        ("C_host_anti_vs_host_sense", ("intronic_anti", "antisense"), ("intronic_sense", "sense"),
         ["sense", "antisense"]),
    ]

    strata_rows, summ_rows = [], []
    for name, g1, g2, eps_from in comps:
        for fam in ("all", "Alu", "L1", "SVA"):
            fmask = np.ones(n, bool) if fam == "all" else d["fam"] == fam
            idx = []
            for cl, o in (g1, g2):
                ip, inp, ok, _ = ch[o]
                idx.append(np.flatnonzero(ok & fmask & (d["cls"] == cl)))
            inp1, inp2 = ch[g1[1]][1][idx[0]], ch[g2[1]][1][idx[1]]
            if min(len(inp1), len(inp2)) < args.min_cell:
                continue
            # Stratify within family for "all" too, so composition is held flat.
            fam1 = d["fam"][idx[0]]
            fam2 = d["fam"][idx[1]]
            cells = []  # (fam, bin, sel1, sel2)
            for f in (("Alu", "L1", "SVA") if fam == "all" else (fam,)):
                m1, m2 = fam1 == f, fam2 == f
                pooled = np.concatenate([inp1[m1], inp2[m2]])
                if len(pooled) == 0:
                    continue
                edges = np.unique(np.quantile(pooled, np.linspace(0, 1, args.bins + 1)))
                b1 = np.clip(np.searchsorted(edges, inp1, "right") - 1, 0, len(edges) - 2)
                b2 = np.clip(np.searchsorted(edges, inp2, "right") - 1, 0, len(edges) - 2)
                for b in range(len(edges) - 1):
                    s1 = np.flatnonzero(m1 & (b1 == b))
                    s2 = np.flatnonzero(m2 & (b2 == b))
                    if min(len(s1), len(s2)) >= args.min_cell:
                        cells.append((f, b, s1, s2))
            if not cells:
                print(f"  skip {name} {fam}: no stratum has >= {args.min_cell} copies in both groups")
                continue
            n_used = (sum(len(c[2]) for c in cells), sum(len(c[3]) for c in cells))

            for eo in eps_from:
                base_eps = ch[eo][3]
                for mult in EPS_MULT:
                    eps = base_eps * mult
                    lf = []
                    for (cl, o), ix in zip((g1, g2), idx):
                        ip, inp = ch[o][0][ix], ch[o][1][ix]
                        lf.append(np.log2((ip + eps) / (inp + eps)))
                    det = [ch[g1[1]][0][idx[0]] > 0, ch[g2[1]][0][idx[1]] > 0]
                    raw_d = float(np.median(lf[0]) - np.median(lf[1]))
                    raw_det = float(det[0].mean() - det[1].mean())

                    # Pre-sort each cell's values once for bootstrap medians.
                    prep = []
                    for f, b, s1, s2 in cells:
                        o1, o2 = np.argsort(lf[0][s1]), np.argsort(lf[1][s2])
                        prep.append((s1[o1], lf[0][s1][o1], s2[o2], lf[1][s2][o2],
                                     len(s1) * len(s2) / (len(s1) + len(s2))))
                    ipin = [(ch[g1[1]][0][idx[0]], ch[g1[1]][1][idx[0]]),
                            (ch[g2[1]][0][idx[1]], ch[g2[1]][1][idx[1]])]
                    W = np.array([p[4] for p in prep])

                    def combined(bw):
                        dm, dd, dr, ww = [], [], [], []
                        for (i1, v1, i2, v2, w), (f, b, s1, s2) in zip(prep, cells):
                            if bw is None:
                                w1, w2 = np.ones(len(i1)), np.ones(len(i2))
                            else:
                                w1 = bw[blk[idx[0][i1]]]
                                w2 = bw[blk[idx[1][i2]]]
                            m1, m2 = wmedian(v1, w1), wmedian(v2, w2)
                            if np.isnan(m1) or np.isnan(m2):
                                continue
                            dt1 = np.dot(w1, det[0][i1]) / w1.sum()
                            dt2 = np.dot(w2, det[1][i2]) / w2.sum()
                            r1 = np.dot(w1, ipin[0][0][i1]) / np.dot(w1, ipin[0][1][i1])
                            r2 = np.dot(w2, ipin[1][0][i2]) / np.dot(w2, ipin[1][1][i2])
                            dm.append(m1 - m2)
                            dd.append(dt1 - dt2)
                            # Zero total IP in a cell (possible only in a
                            # bootstrap replicate of a tiny cell) would give -inf.
                            dr.append(np.log2(max(r1, 1e-9)) - np.log2(max(r2, 1e-9)))
                            ww.append(w)
                        ww = np.array(ww)
                        return (np.dot(ww, dm) / ww.sum(), np.dot(ww, dd) / ww.sum(),
                                np.dot(ww, dr) / ww.sum(),
                                np.array(dm), np.array(dd), np.array(dr))

                    pt_m, pt_d, pt_r, per_m, per_d, per_r = combined(None)
                    bs = np.array([combined(bw)[:3] for bw in boot_w])
                    lo_m, hi_m = np.nanpercentile(bs[:, 0], [2.5, 97.5])
                    lo_d, hi_d = np.nanpercentile(bs[:, 1], [2.5, 97.5])
                    lo_r, hi_r = np.nanpercentile(bs[:, 2], [2.5, 97.5])
                    raw_r = float(np.log2(ipin[0][0].sum() / ipin[0][1].sum())
                                  - np.log2(ipin[1][0].sum() / ipin[1][1].sum()))
                    summ_rows.append(dict(
                        comparison=name, family=fam, eps_from=eps_from[0] if len(eps_from) == 1 else eo,
                        eps_mult=mult, eps=eps, n1=len(idx[0]), n2=len(idx[1]),
                        n1_used=n_used[0], n2_used=n_used[1], n_strata=len(cells),
                        raw_d_med=raw_d, strat_d_med=pt_m, d_med_lo=lo_m, d_med_hi=hi_m,
                        frac_strata_pos=float((per_m > 0).mean()),
                        raw_d_det=raw_det, strat_d_det=pt_d, d_det_lo=lo_d, d_det_hi=hi_d,
                        raw_d_ros=raw_r, strat_d_ros=pt_r, d_ros_lo=lo_r, d_ros_hi=hi_r))
                    if mult == 1 and (len(eps_from) == 1 or eo == eps_from[0]):
                        for (f, b, s1, s2), dm_, dd_, dr_ in zip(cells, per_m, per_d, per_r):
                            strata_rows.append(dict(
                                comparison=name, family=fam, stratum_family=f, bin=b,
                                n1=len(s1), n2=len(s2),
                                input_med1=float(np.median(inp1[s1])),
                                input_med2=float(np.median(inp2[s2])),
                                med1=float(np.median(lf[0][s1])), med2=float(np.median(lf[1][s2])),
                                d_med=float(dm_),
                                det1=float(det[0][s1].mean()), det2=float(det[1][s2].mean()),
                                d_det=float(dd_), d_ros=float(dr_)))
            print(f"  done {name} {fam}", flush=True)

    def write(path, rows):
        cols = list(rows[0])
        with open(path, "w") as fh:
            fh.write("\t".join(cols) + "\n")
            for r in rows:
                fh.write("\t".join(f"{r[c]:.6g}" if isinstance(r[c], float) else str(r[c])
                                   for c in cols) + "\n")
        print("wrote", path)

    write(os.path.join(RES, "host_depth_strata.tsv"), strata_rows)
    write(os.path.join(RES, "host_depth_summary.tsv"), summ_rows)

    print("\n%-28s %-4s %-9s %5s %8s %8s %17s %8s %8s %17s %8s %8s %17s"
          % ("comparison", "fam", "eps_from", "mult", "raw_dmed", "str_dmed", "95% CI",
             "raw_ddet", "str_ddet", "95% CI", "raw_dros", "str_dros", "95% CI"))
    for r in summ_rows:
        print("%-28s %-4s %-9s %5g %8.3f %8.3f [%6.3f,%6.3f] %8.3f %8.3f [%6.3f,%6.3f]"
              " %8.3f %8.3f [%6.3f,%6.3f]"
              % (r["comparison"], r["family"], r["eps_from"], r["eps_mult"], r["raw_d_med"],
                 r["strat_d_med"], r["d_med_lo"], r["d_med_hi"], r["raw_d_det"],
                 r["strat_d_det"], r["d_det_lo"], r["d_det_hi"], r["raw_d_ros"],
                 r["strat_d_ros"], r["d_ros_lo"], r["d_ros_hi"]))


if __name__ == "__main__":
    main()
