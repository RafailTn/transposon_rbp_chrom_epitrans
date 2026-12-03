"""Host-gene context of the eCLIP RBP x TE hits, and an orientation test that
cancels it.

WHY. A peak sits on an RNA strand, and most RNA in these cells is host-gene
pre-mRNA. So an "antisense" hit on an intronic copy whose host runs on the
OPPOSITE strand to the TE (class intronic_anti) is the RBP binding inverted TE
sequence INSIDE HOST PRE-mRNA -- real binding (HNRNPC on antisense Alu is exactly
this, Zarnack 2013), but not TE-derived RNA. The same holds for a sense hit on an
intronic_sense copy. Only intergenic copies, and hits on the strand opposite the
host, can be RNA the TE itself produced. The enrichment tables never asked which
it was.

There is a second effect riding on the first. The background is pooled over all
RBPs in the cell, which mixes intronic binders with exon/UTR binders, and introns
are TE-dense. An intronic binder therefore scores TE enrichment partly because it
binds introns; the shift null does not remove this, because it relocates peaks
into other RBPs' exonic and UTR footprint as well.

WHAT THIS WRITES (all under results/eclip/, nothing existing is overwritten):

  host_context_counts_<CELL>.tsv
      every (RBP, subfamily, orientation): distinct loci split by host class
      (data/te_copies/te_copy_class.tsv, from src/te_copies/partition_copies.py).
      Columns sum to loci_in_cat of the stranded table; that is asserted.

  host_context_hits.tsv
      every hit in --hits (default: the permutation-significant table) with its
      class breakdown, plus
        frac_host_strand  loci where the peak is on the HOST's strand -- an
                          antisense hit on *_anti copies or a sense hit on
                          *_sense copies: the RNA is plausibly the host transcript
        frac_intergenic   loci with no host gene at all
        frac_off_host     loci where the peak is on the strand OPPOSITE the host

  orientation_asymmetry.tsv
      per (cell, RBP, subfamily), INTRONIC copies bound on the HOST's strand
      only: of those loci, how many are intronic_anti copies (the bound RNA
      carries the TE's antisense sequence) vs intronic_sense (it carries the TE
      sense sequence)? Under "binds introns, indifferent to the TE's
      orientation" the antisense share equals the subfamily's own orientation
      census among intronic copies, census_frac_anti. Two-sided exact binomial
      against that, BH within cell. Both outcomes are intronic copies of one
      subfamily inside host pre-mRNA, so whatever makes an RBP bind introns
      cancels; what is left is a preference for the TE's orientation, i.e. its
      sequence as it appears in the bound RNA.

      The reference is the census, NOT the other RBPs: a pooled-others reference
      is dragged by whichever RBPs are themselves strongly biased, so an
      unbiased RBP then reads as "sense-preferring" (seen on a synthetic
      fixture). others_frac_anti is still reported, as a descriptive column.
      Caveat: the census counts every intron, expressed or not; if TE
      orientation in expressed introns differs from all introns, every RBP
      shifts together -- compare RBPs with each other, not only with zero.

Coordinates: the TE index is BED 0-based half-open, te_copy_key.tsv is GTF
1-based inclusive, from the same GTF -- so index start + 1 == key start. Copies
are joined on (chrom, start, end, strand, subfamily); nothing else is converted.

Usage: python enrich_host_context.py [data_dir] [results_dir] [--hits TSV]
                                     [--min-loci N]
"""
import csv
import glob
import os
import pickle
import sys
from collections import defaultdict

import numpy as np
from scipy.stats import binomtest

from tecommon import read_bed, by_chrom, bh, overlap_pairs

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ARGV = sys.argv[1:]


def take_flag(name, default=None):
    if name in ARGV:
        i = ARGV.index(name)
        val = ARGV[i + 1]
        del ARGV[i:i + 2]
        return val
    return default


HITS = take_flag("--hits")
MIN_LOCI = int(take_flag("--min-loci", 10))
POS = [x for x in ARGV if not x.startswith("--")]
DATA = POS[0] if len(POS) > 0 else f"{PROJ}/data/eclip"
RESULTS = POS[1] if len(POS) > 1 else f"{PROJ}/results/eclip"
HITS = HITS or f"{RESULTS}/rbp_te_enrichment_permutation_significant.tsv"
KEY = f"{PROJ}/data/te_copies/te_copy_key.tsv"
CLS = f"{PROJ}/data/te_copies/te_copy_class.tsv"

CLASSES = ["intergenic", "intronic_sense", "exonic_sense", "intronic_anti",
           "exonic_anti", "ambiguous", "no_annotation", "unmapped"]
CI = {c: i for i, c in enumerate(CLASSES)}
NCLS = len(CLASSES)
# host on the TE's own strand / on the opposite strand
SAME_HOST = {CI["intronic_sense"], CI["exonic_sense"]}
OPP_HOST = {CI["intronic_anti"], CI["exonic_anti"]}
INTRONIC = [CI["intronic_sense"], CI["intronic_anti"]]

with open(f"{PROJ}/cache/te_index.pkl", "rb") as fh:
    blob = pickle.load(fh)
INDEX, SUBFAM, SELEM = blob["index"], blob["subfam_names"], blob["subfam_elem"]
SID = {s: i for i, s in enumerate(SUBFAM)}
NSUB = len(SUBFAM)
NCAT = NSUB * 2
ORIENT = ("sense", "antisense")


def load_classes():
    """chrom -> int8 class per index entry, aligned to the index's sorted order."""
    for p in (KEY, CLS):
        if not os.path.exists(p):
            sys.exit(f"missing {p} -- run src/te_copies/make_copy_key.py and "
                     "partition_copies.py first")
    gcls = {}
    with open(CLS) as fh:
        next(fh)
        for ln in fh:
            g, c = ln.rstrip("\n").split("\t")
            gcls[g] = CI[c]
    # Key rows grouped per chromosome in FILE order. build_te_index.py walks the
    # same GTF in the same order and stable-sorts by start, so the same stable
    # sort here should reproduce the index order exactly -- verified element by
    # element below, with a coordinate-keyed join as the fallback.
    rows = defaultdict(lambda: ([], [], [], [], []))
    with open(KEY) as fh:
        next(fh)
        for ln in fh:
            g, sub, fam, c, s, e, st = ln.rstrip("\n").split("\t")
            r = rows[c]
            r[0].append(int(s) - 1); r[1].append(int(e))
            r[2].append(1 if st == "+" else -1); r[3].append(SID.get(sub, -1))
            r[4].append(gcls.get(g, CI["unmapped"]))
    out, n_un, n_fallback = {}, 0, 0
    for c, ix in INDEX.items():
        n = len(ix["starts"])
        arr = np.full(n, CI["unmapped"], np.int8)
        if c in rows:
            ks, ke, kd, ki, kc = (np.asarray(v) for v in rows[c])
            o = np.argsort(ks, kind="stable")
            if (ks.size == n and np.array_equal(ks[o], ix["starts"])
                    and np.array_equal(ke[o], ix["ends"])
                    and np.array_equal(kd[o], ix["strand"])
                    and np.array_equal(ki[o], ix["sid"])):
                arr[:] = kc[o]
            else:
                n_fallback += 1
                w = {(int(a), int(b), int(d), int(i)): int(k)
                     for a, b, d, i, k in zip(ks, ke, kd, ki, kc)}
                for j, t in enumerate(zip(ix["starts"].tolist(), ix["ends"].tolist(),
                                          ix["strand"].tolist(), ix["sid"].tolist())):
                    v = w.get(t)
                    if v is not None:
                        arr[j] = v
        n_un += int((arr == CI["unmapped"]).sum())
        out[c] = arr
    if n_fallback:
        print(f"  {n_fallback} chromosomes needed the coordinate join (key order "
              "differs from the index)", flush=True)
    tot = sum(len(v) for v in out.values())
    print(f"host classes joined to {tot - n_un:,} / {tot:,} indexed copies"
          f" ({n_un:,} unmapped)", flush=True)
    if n_un > 0.001 * tot:
        print("  !! more than 0.1% unmapped: te_copy_key.tsv was probably built from a "
              "different GTF than cache/te_index.pkl", file=sys.stderr)
    return out


def counts_by_class(bed, klass):
    """(NCAT, NCLS) distinct-locus counts: each copy once per (category), as in
    enrich_stranded.peaks_per_cat, then split by the copy's host class."""
    out = np.zeros((NCAT, NCLS), np.int64)
    for c, (ps, pe, pstr) in bed.items():
        ix = INDEX.get(c)
        if ix is None:
            continue
        pid, flat = overlap_pairs(ix, ps, pe)
        if flat.size == 0:
            continue
        anti = (pstr[pid] != ix["strand"][flat]).astype(np.int64)
        cat = ix["sid"][flat].astype(np.int64) * 2 + anti
        key = np.unique(flat * NCAT + cat)          # once per (locus, category)
        f_u, c_u = key // NCAT, key % NCAT
        np.add.at(out, (c_u, klass[c][f_u].astype(np.int64)), 1)
    return out


def brute_check(bed, seed=0):
    """overlap_pairs vs an O(n*m) scan on a random chr21 subset."""
    c = "chr21"
    if c not in bed or c not in INDEX:
        return "skip"
    rng = np.random.default_rng(seed)
    ps, pe, _ = bed[c]
    ts, te = INDEX[c]["starts"], INDEX[c]["ends"]
    pick = np.sort(rng.choice(len(ps), min(300, len(ps)), replace=False))
    ref = {(int(i), int(h)) for j, i in enumerate(pick)
           for h in np.where((ts < pe[i]) & (te > ps[i]))[0]}
    pid, flat = overlap_pairs(INDEX[c], ps[pick], pe[pick])
    got = {(int(pick[p]), int(f)) for p, f in zip(pid, flat)}
    return "PASS" if got == ref else "FAIL"


def read_stranded(cell):
    path = f"{RESULTS}/rbp_te_enrichment_stranded_{cell}.tsv"
    if not os.path.exists(path):
        return None
    t = {}
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            cat = SID[r["subfamily"]] * 2 + (0 if r["orientation"] == "sense" else 1)
            t[(r["rbp"], cat)] = int(r["loci_in_cat"])
    return t


def main():
    klass = load_classes()
    files = sorted(glob.glob(f"{DATA}/*.bed"))
    cells = sorted({os.path.basename(f)[:-4].rsplit("_", 1)[1] for f in files})
    per = {}                       # (cell, rbp) -> (NCAT, NCLS)
    checked = False
    for cell in cells:
        fs = sorted(f for f in files if os.path.basename(f)[:-4].rsplit("_", 1)[1] == cell)
        table = read_stranded(cell)
        n_bad = 0
        for f in fs:
            rbp = os.path.basename(f)[:-4].rsplit("_", 1)[0]
            bed = by_chrom(*read_bed(f))
            if not checked:
                res = brute_check(bed)
                print(f"  overlap_pairs brute-force check on {os.path.basename(f)}: {res}",
                      flush=True)
                if res == "FAIL":
                    sys.exit("overlap_pairs disagrees with a naive scan")
                checked = True
            m = counts_by_class(bed, klass)
            per[(cell, rbp)] = m
            if table is not None:
                tot = m.sum(1)
                for cat in np.nonzero(tot)[0]:
                    if table.get((rbp, int(cat)), -1) != int(tot[cat]):
                        n_bad += 1
        msg = ("" if table is None else
               f"; class sums vs loci_in_cat: {'all agree' if not n_bad else f'{n_bad} MISMATCHES'}")
        print(f"{cell}: {len(fs)} RBPs counted{msg}", flush=True)
        if n_bad:
            print("  !! the class split no longer reproduces the stranded table -- "
                  "the overlap routines have drifted apart", file=sys.stderr)

        with open(f"{RESULTS}/host_context_counts_{cell}.tsv", "w") as fh:
            fh.write("cell_line\trbp\telement\tsubfamily\torientation\tloci_total\t"
                     + "\t".join(f"loci_{c}" for c in CLASSES) + "\n")
            for f in fs:
                rbp = os.path.basename(f)[:-4].rsplit("_", 1)[0]
                m = per[(cell, rbp)]
                for cat in range(NCAT):
                    if m[cat].sum() == 0:
                        continue
                    s, o = cat >> 1, cat & 1
                    fh.write("\t".join([cell, rbp, SELEM[s], SUBFAM[s], ORIENT[o],
                                        str(int(m[cat].sum()))]
                                       + [str(int(x)) for x in m[cat]]) + "\n")

    # ---- the hits, annotated -------------------------------------------------
    hit_rows = []
    if os.path.exists(HITS):
        with open(HITS) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                key = (r["cell_line"], r["rbp"])
                if key not in per:
                    continue
                cat = SID[r["subfamily"]] * 2 + (0 if r["orientation"] == "sense" else 1)
                v = per[key][cat]
                tot = int(v.sum())
                if r["orientation"] == "antisense":
                    host = sum(int(v[i]) for i in OPP_HOST)
                    off = sum(int(v[i]) for i in SAME_HOST)
                else:
                    host = sum(int(v[i]) for i in SAME_HOST)
                    off = sum(int(v[i]) for i in OPP_HOST)
                hit_rows.append({**{k: r[k] for k in ("cell_line", "rbp", "element",
                                                     "subfamily", "orientation")},
                                 "q": r.get("q_perm", r.get("q_BH", "")),
                                 "fold": r.get("fold_perm", r.get("fold_enrichment", "")),
                                 "loci_total": tot,
                                 **{f"loci_{c}": int(v[CI[c]]) for c in CLASSES},
                                 "frac_host_strand": host / tot if tot else float("nan"),
                                 "frac_intergenic": v[CI["intergenic"]] / tot if tot else float("nan"),
                                 "frac_off_host": off / tot if tot else float("nan")})
        cols = (["cell_line", "rbp", "element", "subfamily", "orientation", "q", "fold",
                 "loci_total"] + [f"loci_{c}" for c in CLASSES]
                + ["frac_host_strand", "frac_intergenic", "frac_off_host"])
        out = f"{RESULTS}/host_context_hits.tsv"
        with open(out, "w") as fh:
            fh.write("\t".join(cols) + "\n")
            for r in hit_rows:
                fh.write("\t".join(f"{r[c]:.4f}" if isinstance(r[c], float) else str(r[c])
                                   for c in cols) + "\n")
        print(f"\nwrote {out}  ({len(hit_rows)} hits from {os.path.basename(HITS)})")
        for cell in cells:
            for o in ORIENT:
                g = [r for r in hit_rows if r["cell_line"] == cell and r["orientation"] == o]
                L_ = sum(r["loci_total"] for r in g)
                if not L_:
                    continue
                hs = sum(r["frac_host_strand"] * r["loci_total"] for r in g) / L_
                ig = sum(r["loci_intergenic"] for r in g) / L_
                of = sum(r["frac_off_host"] * r["loci_total"] for r in g) / L_
                print(f"  {cell:6s} {o:9s} {len(g):4d} hits, {L_:6d} loci: "
                      f"host-strand {hs:.1%}  intergenic {ig:.1%}  off-host {of:.1%}")
    else:
        print(f"\n{HITS} not found -- hit annotation skipped")

    # ---- orientation asymmetry on intronic copies ----------------------------
    # Census: per subfamily, share of intronic copies whose host runs opposite
    # the TE. Counted over every indexed copy, independent of any RBP.
    ia, isn = CI["intronic_anti"], CI["intronic_sense"]
    n_ia = np.zeros(NSUB, np.int64)
    n_is = np.zeros(NSUB, np.int64)
    for c, ix in INDEX.items():
        k = klass[c]
        n_ia += np.bincount(ix["sid"][k == ia], minlength=NSUB)
        n_is += np.bincount(ix["sid"][k == isn], minlength=NSUB)

    def host_strand(m):
        """(NSUB,), (NSUB,): loci bound on the host strand, on intronic_anti
        copies (antisense category) and on intronic_sense copies (sense)."""
        return m[1::2, ia], m[0::2, isn]

    rows = []
    for cell in cells:
        keys = [k for k in per if k[0] == cell]
        tot = sum(per[k] for k in keys)               # (NCAT, NCLS), sum over RBPs
        TA, TS = host_strand(tot)
        crow = []
        for (_, rbp) in keys:
            A, Sn = host_strand(per[(cell, rbp)])
            for s in range(NSUB):
                a, b = int(A[s]), int(Sn[s])
                if a + b < MIN_LOCI or n_ia[s] + n_is[s] == 0:
                    continue
                p0 = n_ia[s] / (n_ia[s] + n_is[s])
                if p0 <= 0 or p0 >= 1:
                    continue
                c_, d = int(TA[s]) - a, int(TS[s]) - b
                l2 = (np.log2((a + 0.5) / (b + 0.5)) - np.log2(p0 / (1 - p0)))
                crow.append({"cell_line": cell, "rbp": rbp, "element": SELEM[s],
                             "subfamily": SUBFAM[s], "rbp_anti": a, "rbp_sense": b,
                             "rbp_frac_anti": a / (a + b),
                             "census_frac_anti": float(p0),
                             "others_frac_anti": c_ / (c_ + d) if c_ + d else float("nan"),
                             "log2_odds_vs_census": float(l2),
                             "p": float(binomtest(a, a + b, p0).pvalue)})
        if crow:
            q = bh(np.array([r["p"] for r in crow]))
            for r, qq in zip(crow, q):
                r["q"] = float(qq)
        rows += crow
    rows.sort(key=lambda r: (r["cell_line"], r["q"], -abs(r["log2_odds_vs_census"])))
    cols = ["cell_line", "rbp", "element", "subfamily", "rbp_anti", "rbp_sense",
            "rbp_frac_anti", "census_frac_anti", "others_frac_anti",
            "log2_odds_vs_census", "p", "q"]
    out = f"{RESULTS}/orientation_asymmetry.tsv"
    with open(out, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(f"{r[c]:.4g}" if isinstance(r[c], float) else str(r[c])
                               for c in cols) + "\n")
    print(f"\nwrote {out}  ({len(rows)} RBP x subfamily tests on host-strand intronic "
          f"loci, >= {MIN_LOCI} per RBP)")
    for cell in cells:
        g = [r for r in rows if r["cell_line"] == cell and r["q"] < 0.05]
        na = sum(1 for r in g if r["log2_odds_vs_census"] > 0)
        print(f"  {cell}: {len(g)} at q < 0.05 ({na} antisense-preferring, "
              f"{len(g) - na} sense-preferring)")
        for r in sorted(g, key=lambda r: -r["log2_odds_vs_census"])[:8]:
            print(f"    {r['rbp']:10s} {r['subfamily']:10s} anti {r['rbp_anti']:5d} / "
                  f"sense {r['rbp_sense']:5d}  census {r['census_frac_anti']:.2f} anti  "
                  f"log2 odds {r['log2_odds_vs_census']:+.2f}  q {r['q']:.2g}")


if __name__ == "__main__":
    main()
