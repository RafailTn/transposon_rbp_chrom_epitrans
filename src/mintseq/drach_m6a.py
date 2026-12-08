#!/usr/bin/env python
"""Does DRACH motif content explain where m6A falls on TE nascent RNA?

The README's mechanism for antisense m6A depletion is sequence composition:
m6A sits at the A of DRACH, and the antisense strands of Alu and L1 are A-poor.
It also notes SVA antisense escapes the depletion. Four parts test that, using
per-copy motif counts from count_motifs.py:

  1 COMPOSITION. DRACH per kb and A fraction on each strand, per family and
    per subfamily, over all copies (no m6A involved).
    -> results/mintseq/drach_composition.tsv

  2 DOES COMPOSITION EXPLAIN THE ORIENTATION GAP? The antisense - sense gap in
    log2(sum IP / sum input) (d_ros, as in diagnostics_host_depth.py), within
    family, matched first on input depth only and then on depth x DRACH density.
    If DRACH density explains the gap, matching on it should shrink the gap.
    Also matched on depth x subfamily (x DRACH): within a family DRACH density
    tracks age, so depth x DRACH alone partly matches on subfamily.
    Two pairs of channels:
      host: intronic_anti antisense channel vs intronic_sense sense channel.
            Both are host pre-mRNA; they differ in the TE strand inside them.
      own:  intergenic antisense vs intergenic sense, the TE's own transcripts.
    Only strata containing both groups count, so "coverage" (the share of each
    group used) is reported: if the two strands' DRACH densities barely
    overlap, the matched estimate rests on few copies.
    -> results/mintseq/drach_orientation_gap.tsv

  3 DOSE-RESPONSE. Within one family x orientation, do the top-third DRACH
    copies carry more IP per input than the bottom third, at matched depth
    (and at matched depth x subfamily, to separate motif dose from age)?
    -> results/mintseq/drach_dose.tsv

  4 SVA STRUCTURE. Shared 12-mers between each SVA strand and sense / antisense
    Alu strands (AluY copies 280-320 bp). Tests whether SVA's antisense strand
    carries sense-orientation Alu sequence, which would be A/DRACH-rich.
    -> printed only

d_ros CIs: chromosome x 1 Mb block bootstrap (--boot replicates, the same draws
for every comparison). Copies, floor and densities as in enrich_m6a.py.

Usage: drach_m6a.py [--boot N] [--depth-bins N] [--drach-bins N] [--min-cell N]
                    [--no-kmer]
"""
import argparse
import gzip
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from count_motifs import read_fasta, RC  # noqa: E402

PROJ = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RES = os.path.join(PROJ, "results", "mintseq")
ap = argparse.ArgumentParser()
ap.add_argument("--boot", type=int, default=500)
ap.add_argument("--depth-bins", type=int, default=10)
ap.add_argument("--drach-bins", type=int, default=5)
ap.add_argument("--min-cell", type=int, default=10)
ap.add_argument("--min-acgt", type=int, default=50,
                help="skip copies with fewer non-N bases (DRACH/kb is noise)")
ap.add_argument("--block-mb", type=float, default=1.0)
ap.add_argument("--seed", type=int, default=0)
ap.add_argument("--no-kmer", action="store_true")
ap.add_argument("--fasta", default=os.path.join(PROJ, "data", "ref_hg19", "hg19.fa.gz"))
args = ap.parse_args()


def load():
    totals = {}
    with open(os.path.join(RES, "library_totals.tsv")) as fh:
        next(fh)
        for line in fh:
            s, st, v = line.rstrip("\n").split("\t")
            totals[(s, st)] = float(v)
    cols = [f"{s}_{o}" for s in ("mint_r1", "mint_r2", "tt_r1", "tt_r2") for o in ("sense", "anti")]
    d = {k: [] for k in ("chrom", "start", "end", "subfam", "plus", "length")}
    raw = {c: [] for c in cols}
    with gzip.open(os.path.join(RES, "te_copy_signal.tsv.gz"), "rt") as fh:
        ci = {c: i for i, c in enumerate(fh.readline().rstrip("\n").split("\t"))}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            d["chrom"].append(f[ci["chrom"]])
            d["start"].append(int(f[ci["start"]]))
            d["end"].append(int(f[ci["end"]]))
            d["subfam"].append(f[ci["subfamily"]])
            d["plus"].append(f[ci["strand"]] == "+")
            d["length"].append(int(f[ci["length"]]))
            for c in cols:
                raw[c].append(float(f[ci[c]]))
    d = {k: np.array(v) for k, v in d.items()}
    d["length"] = d["length"].astype(float)
    raw = {k: np.array(v, float) for k, v in raw.items()}
    d["fam"] = np.array(["Alu" if s.startswith("Alu") else "L1" if s.startswith("L1") else "SVA"
                         for s in d["subfam"]])
    n = len(d["chrom"])

    def table(path, want):
        with open(path) as fh:
            hdr = fh.readline().rstrip("\n").split("\t")
            rows = [l.rstrip("\n").split("\t") for l in fh]
        if len(rows) != n or rows[-1][0] != "TE%d" % n:
            sys.exit("%s is not row-aligned to the signal table" % path)
        return {c: np.array([r[hdr.index(c)] for r in rows]) for c in want}

    cls = table(os.path.join(PROJ, "data", "mintseq", "te_copy_class_hg19.tsv"), ["class"])["class"]
    mot = table(os.path.join(PROJ, "data", "mintseq", "te_copy_motifs_hg19.tsv"),
                ["drach_sense", "drach_anti", "a_sense", "a_anti", "acgt"])
    mot = {k: v.astype(float) for k, v in mot.items()}
    d["cls"] = cls
    d.update(mot)
    return d, raw, totals


def channel(d, raw, totals, orient):
    key = "sense" if orient == "sense" else "anti"
    from_pos = d["plus"] if orient == "sense" else ~d["plus"]

    def dens(s):
        tot = np.where(from_pos, totals[(s, "pos")], totals[(s, "neg")])
        return raw[f"{s}_{key}"] / (d["length"] * tot) * 1e9

    ip = dens("mint_r1") + dens("mint_r2")
    inp = dens("tt_r1") + dens("tt_r2")
    floor = 0.25 * np.median(inp[inp > 0])
    return ip, inp, inp >= floor


def qbin(x_pool, x, nb):
    edges = np.unique(np.quantile(x_pool, np.linspace(0, 1, nb + 1)))
    return np.clip(np.searchsorted(edges, x, "right") - 1, 0, max(len(edges) - 2, 0))


class Boot:
    """Shared block-bootstrap weights, regenerated from one seed per call."""

    def __init__(self, d):
        size = int(args.block_mb * 1e6)
        key = np.char.add(np.char.add(d["chrom"].astype(str), ":"),
                          (d["start"] // size).astype(str))
        _, self.blk = np.unique(key, return_inverse=True)
        self.n_blk = int(self.blk.max()) + 1

    def weights(self):
        rng = np.random.default_rng(args.seed)
        for _ in range(args.boot):
            yield np.bincount(rng.integers(0, self.n_blk, self.n_blk),
                              minlength=self.n_blk).astype(float)


def d_ros(boot, g1, g2, cell1, cell2):
    """Weighted mean over shared cells of log2(R1) - log2(R2), R = sum ip / sum inp.
    g = (copy index, ip, inp); cell = int stratum per copy. Returns point, lo, hi,
    coverage1, coverage2, n_cells."""
    nc = int(max(cell1.max(), cell2.max())) + 1
    n1 = np.bincount(cell1, minlength=nc)
    n2 = np.bincount(cell2, minlength=nc)
    good = (n1 >= args.min_cell) & (n2 >= args.min_cell)
    if not good.any():
        return (np.nan,) * 3 + (0.0, 0.0, 0)
    w = np.where(good, n1 * n2 / np.maximum(n1 + n2, 1), 0.0)

    def est(cw1, cw2):
        i1 = np.bincount(cell1, cw1 * g1[1], nc)
        p1 = np.bincount(cell1, cw1 * g1[2], nc)
        i2 = np.bincount(cell2, cw2 * g2[1], nc)
        p2 = np.bincount(cell2, cw2 * g2[2], nc)
        ok = good & (i1 > 0) & (i2 > 0) & (p1 > 0) & (p2 > 0)
        if not ok.any():
            return np.nan
        diff = np.log2(i1[ok] / p1[ok]) - np.log2(i2[ok] / p2[ok])
        return float(np.dot(w[ok], diff) / w[ok].sum())

    point = est(np.ones(len(cell1)), np.ones(len(cell2)))
    bs = [est(bw[boot.blk[g1[0]]], bw[boot.blk[g2[0]]]) for bw in boot.weights()]
    lo, hi = np.nanpercentile(bs, [2.5, 97.5])
    cov1 = float(n1[good].sum() / len(cell1))
    cov2 = float(n2[good].sum() / len(cell2))
    return point, float(lo), float(hi), cov1, cov2, int(good.sum())


def write(path, rows):
    cols = list(rows[0])
    with open(path, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(f"{r[c]:.6g}" if isinstance(r[c], float) else str(r[c])
                               for c in cols) + "\n")
    print("wrote", path)


def main():
    d, raw, totals = load()
    n = len(d["chrom"])
    good_seq = d["acgt"] >= args.min_acgt
    kb = d["acgt"] / 1000.0
    dr = {"sense": d["drach_sense"] / np.maximum(kb, 1e-9),
          "antisense": d["drach_anti"] / np.maximum(kb, 1e-9)}
    af = {"sense": d["a_sense"] / np.maximum(d["acgt"], 1),
          "antisense": d["a_anti"] / np.maximum(d["acgt"], 1)}
    print("loaded %d copies; %d with >= %d non-N bases" % (n, good_seq.sum(), args.min_acgt))

    # ---- 1 composition -------------------------------------------------------
    comp = []
    print("\n1. COMPOSITION (all copies): median DRACH per kb / median A fraction")
    print("   %-5s %16s %16s %8s" % ("fam", "sense", "antisense", "ratio"))
    for fam in ("Alu", "L1", "SVA"):
        m = good_seq & (d["fam"] == fam)
        s, a = np.median(dr["sense"][m]), np.median(dr["antisense"][m])
        print("   %-5s %7.1f / %.3f  %7.1f / %.3f  %8.2f" % (
            fam, s, np.median(af["sense"][m]), a, np.median(af["antisense"][m]), a / s))
    for name in np.unique(d["subfam"]):
        m = good_seq & (d["subfam"] == name)
        if m.sum() < 20:
            continue
        comp.append(dict(subfamily=name, family=d["fam"][m][0], n_copies=int(m.sum()),
                         median_len=float(np.median(d["length"][m])),
                         drach_kb_sense=float(np.median(dr["sense"][m])),
                         drach_kb_anti=float(np.median(dr["antisense"][m])),
                         a_frac_sense=float(np.median(af["sense"][m])),
                         a_frac_anti=float(np.median(af["antisense"][m]))))
    write(os.path.join(RES, "drach_composition.tsv"), comp)
    print("   SVA subfamilies:")
    for r in comp:
        if r["family"] == "SVA":
            print("   %-6s n=%4d len %5.0f  DRACH/kb sense %5.1f anti %5.1f  A sense %.3f anti %.3f"
                  % (r["subfamily"], r["n_copies"], r["median_len"], r["drach_kb_sense"],
                     r["drach_kb_anti"], r["a_frac_sense"], r["a_frac_anti"]))

    # ---- 2 orientation gap ---------------------------------------------------
    ch = {o: channel(d, raw, totals, o) for o in ("sense", "antisense")}
    boot = Boot(d)
    _, sub_code = np.unique(d["subfam"], return_inverse=True)
    pairs = [("host", ("intronic_anti", "antisense"), ("intronic_sense", "sense")),
             ("own_intergenic", ("intergenic", "antisense"), ("intergenic", "sense"))]
    gap_rows = []
    print("\n2. ORIENTATION GAP, antisense - sense d_ros (log2 IP/input), %d block reps" % args.boot)
    print("   %-15s %-4s %-18s %8s %18s %7s %7s %6s" % (
        "pair", "fam", "matched_on", "d_ros", "95% CI", "cov_as", "cov_s", "cells"))
    for pname, (c1, o1), (c2, o2) in pairs:
        for fam in ("Alu", "L1", "SVA"):
            base = good_seq & (d["fam"] == fam)
            i1 = np.flatnonzero(base & ch[o1][2] & (d["cls"] == c1))
            i2 = np.flatnonzero(base & ch[o2][2] & (d["cls"] == c2))
            if min(len(i1), len(i2)) < args.min_cell:
                continue
            g1 = (i1, ch[o1][0][i1], ch[o1][1][i1])
            g2 = (i2, ch[o2][0][i2], ch[o2][1][i2])
            pool_in = np.concatenate([g1[2], g2[2]])
            db1, db2 = qbin(pool_in, g1[2], args.depth_bins), qbin(pool_in, g2[2], args.depth_bins)
            x1, x2 = dr[o1][i1], dr[o2][i2]
            pool_x = np.concatenate([x1, x2])
            xb1, xb2 = qbin(pool_x, x1, args.drach_bins), qbin(pool_x, x2, args.drach_bins)
            # Subfamily matching: within a family DRACH density tracks age
            # (young copies keep more intact motifs and the young-L1 m6A), so
            # depth+DRACH alone can partly be matching on subfamily.
            sf1, sf2 = sub_code[i1], sub_code[i2]
            nd, nx = args.depth_bins, args.drach_bins
            for label, k1, k2 in (("depth", db1, db2),
                                  ("depth+DRACH", db1 * nx + xb1, db2 * nx + xb2),
                                  ("depth+subfam", sf1 * nd + db1, sf2 * nd + db2),
                                  ("depth+subfam+DRACH", (sf1 * nd + db1) * nx + xb1,
                                   (sf2 * nd + db2) * nx + xb2)):
                r = d_ros(boot, g1, g2, k1, k2)
                gap_rows.append(dict(pair=pname, family=fam, matched_on=label,
                                     n_antisense=len(i1), n_sense=len(i2),
                                     drach_kb_antisense=float(np.median(x1)),
                                     drach_kb_sense=float(np.median(x2)),
                                     d_ros=r[0], ci_lo=r[1], ci_hi=r[2],
                                     coverage_antisense=r[3], coverage_sense=r[4], n_cells=r[5]))
                print("   %-15s %-4s %-18s %8.3f [%7.3f,%7.3f] %7.2f %7.2f %6d"
                      % (pname, fam, label, r[0], r[1], r[2], r[3], r[4], r[5]))
    write(os.path.join(RES, "drach_orientation_gap.tsv"), gap_rows)

    # ---- 3 dose-response -----------------------------------------------------
    dose_rows = []
    print("\n3. DOSE-RESPONSE: top - bottom DRACH tercile d_ros at matched depth")
    print("   %-11s %-4s %-9s %-13s %8s %8s %8s %18s %5s" % (
        "copies", "fam", "orient", "matched_on", "n", "kb_lo", "kb_hi", "d_ros [95% CI]", "cov"))
    for scope in ("all", "intergenic"):
        for fam in ("Alu", "L1", "SVA"):
            for o in ("sense", "antisense"):
                m = good_seq & (d["fam"] == fam) & ch[o][2]
                if scope != "all":
                    m &= d["cls"] == scope
                idx = np.flatnonzero(m)
                if len(idx) < 3 * args.min_cell:
                    continue
                x = dr[o][idx]
                t1, t2 = np.quantile(x, [1 / 3, 2 / 3])
                lo_i, hi_i = idx[x <= t1], idx[x >= t2]
                if t1 == t2 or min(len(lo_i), len(hi_i)) < args.min_cell:
                    continue
                g_hi = (hi_i, ch[o][0][hi_i], ch[o][1][hi_i])
                g_lo = (lo_i, ch[o][0][lo_i], ch[o][1][lo_i])
                pool = np.concatenate([g_hi[2], g_lo[2]])
                bh, bl = qbin(pool, g_hi[2], args.depth_bins), qbin(pool, g_lo[2], args.depth_bins)
                nd = args.depth_bins
                for label, kh, kl in (("depth", bh, bl),
                                      ("depth+subfam", sub_code[hi_i] * nd + bh,
                                       sub_code[lo_i] * nd + bl)):
                    r = d_ros(boot, g_hi, g_lo, kh, kl)
                    dose_rows.append(dict(scope=scope, family=fam, orientation=o, matched_on=label,
                                          n=len(idx),
                                          drach_kb_bottom=float(np.median(dr[o][lo_i])),
                                          drach_kb_top=float(np.median(dr[o][hi_i])),
                                          d_ros=r[0], ci_lo=r[1], ci_hi=r[2],
                                          coverage_top=r[3], coverage_bottom=r[4], n_cells=r[5]))
                    print("   %-11s %-4s %-9s %-13s %8d %8.1f %8.1f %7.3f [%6.3f,%6.3f] %5.2f"
                          % (scope, fam, o, label, len(idx), dose_rows[-1]["drach_kb_bottom"],
                             dose_rows[-1]["drach_kb_top"], r[0], r[1], r[2], min(r[3], r[4])))
    write(os.path.join(RES, "drach_dose.tsv"), dose_rows)

    # ---- 4 SVA structure -----------------------------------------------------
    if args.no_kmer:
        return
    print("\n4. SVA STRUCTURE: share of each SVA strand's 12-mers found in Alu strands")
    k = 12
    alu = np.flatnonzero((np.char.startswith(d["subfam"].astype(str), "AluY"))
                         & (d["length"] >= 280) & (d["length"] <= 320))
    alu = np.random.default_rng(args.seed).choice(alu, size=min(3000, len(alu)), replace=False)
    sva = np.flatnonzero(np.isin(d["subfam"], ["SVA_A", "SVA_B", "SVA_C", "SVA_D"])
                         & (d["length"] >= 1000))
    want = np.concatenate([alu, sva])
    seqs = {}
    for name, seq in read_fasta(args.fasta, set(d["chrom"][want].tolist())):
        for i in want[d["chrom"][want] == name]:
            top = seq[d["start"][i]:d["end"][i]].tobytes().decode()
            seqs[i] = top if d["plus"][i] else top.translate(RC)[::-1]  # copy's sense strand

    def kmers(s):
        return {s[j:j + k] for j in range(len(s) - k + 1) if "N" not in s[j:j + k]}

    alu_s, alu_a = set(), set()
    for i in alu:
        alu_s |= kmers(seqs[i])
        alu_a |= kmers(seqs[i].translate(RC)[::-1])
    alu_s, alu_a = alu_s - alu_a, alu_a - alu_s   # strand-specific 12-mers only
    rows = []
    for i in sva:
        s = seqs[i]
        ks, ka = kmers(s), kmers(s.translate(RC)[::-1])
        rows.append((len(ks & alu_s) / len(ks), len(ks & alu_a) / len(ks),
                     len(ka & alu_s) / len(ka), len(ka & alu_a) / len(ka)))
    rows = np.array(rows)
    print("   %d SVA_A-D copies >= 1 kb, %d AluY copies (strand-specific 12-mers: %d / %d)"
          % (len(sva), len(alu), len(alu_s), len(alu_a)))
    print("   median share of 12-mers matching:     sense-Alu   antisense-Alu")
    print("     SVA sense strand                   %8.3f   %8.3f" % tuple(np.median(rows[:, :2], 0)))
    print("     SVA antisense strand               %8.3f   %8.3f" % tuple(np.median(rows[:, 2:], 0)))
    print("   copies where the antisense strand matches sense-Alu more than the sense strand"
          " does: %d/%d" % ((rows[:, 2] > rows[:, 0]).sum(), len(rows)))


if __name__ == "__main__":
    main()
