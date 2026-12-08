#!/usr/bin/env python
"""Where along the SVA element does the m6A signal sit? A positional profile of
the MINT-Seq / TT-Seq ratio on SVA_A-D copies, per strand, on the SVA consensus axis.

WHY. SVA_B/C/D sense RNA is m6A-enriched and SVA antisense is the least
depleted antisense class (README), but neither DRACH density nor SVA's Alu-like
segment explains it (drach_m6a.py). The profile shows which part of the element
carries the signal on each strand: hexamer, Alu-like region, VNTR or SINE-R.

COORDINATES. RepeatMasker aligns every SVA subfamily to a ~1386 bp consensus.
rmsk columns 14-16 (repStart, repEnd, repLeft) give the aligned consensus span.
On '+' that span is repStart..repEnd; on '-' it is repLeft..repEnd (UCSC
convention). Each genomic base is mapped LINEARLY onto that span, so indels are
smeared over the copy: copies whose VNTR is longer than the consensus compress
that region, and domain edges blur. Bins are 25 consensus bp.

SIGNAL. Per base, IP and input from the strand-matched bigWigs (sense = the
copy's own strand: .pos for '+' copies, .neg for '-'), each divided by its file
total as in enrich_m6a.py, both replicates summed. Per bin and group:
log2(sum IP / sum input) over copies that pass the input floor for that strand
(the floor is enrich_m6a.py's: 25% of the median input density over covered
copies). 95% bands come from resampling copies (2000 replicates). SVA copies sit
about one per 1 Mb block, so copy resampling is block resampling here. The
dashed reference is the same ratio over all qualifying TE copies of that strand
in the same host class.

SEQUENCE TRACKS (to locate domains from the data, not from memory), from the
sense strand of the same copies: GC fraction, CCCTCT hexamer starts per kb, the
share of 12-mers that match antisense-Alu-specific 12-mers (SVA's Alu-like region
is antisense to SVA; see drach_m6a.py part 4), and DRACH per kb on each strand.

MAPPABILITY. The GEO bigWigs hold unique alignments only, so the input
coverage per base (middle panel) is also a mappability trace; where it dips the
ratio rests on fewer reads.

Outputs: results/mintseq/sva_profile.tsv, sva_profile.{png,pdf}

Usage: sva_profile.py [--bin N] [--boot N] [--fasta hg19.fa.gz]
"""
import argparse
import gzip
import os
import sys

import numpy as np
import pyBigWig

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from count_motifs import read_fasta, RC, motif_starts  # noqa: E402

PROJ = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RES = os.path.join(PROJ, "results", "mintseq")
BWDIR = os.path.join(PROJ, "data", "mintseq")
ap = argparse.ArgumentParser()
ap.add_argument("--bin", type=int, default=25)
ap.add_argument("--boot", type=int, default=2000)
ap.add_argument("--seed", type=int, default=0)
ap.add_argument("--rmsk", default=os.path.join(PROJ, "data", "hg19_rmsk.gtf"))
ap.add_argument("--fasta", default=os.path.join(PROJ, "data", "ref_hg19", "hg19.fa.gz"))
args = ap.parse_args()

SAMPLES = [("mint_r1", "GSM4086534_K562-MINT-Seq"), ("mint_r2", "GSM4086536_K562-MINT-Seq-rep2"),
           ("tt_r1", "GSM4086533_K562-TT-Seq"), ("tt_r2", "GSM4086535_K562-TT-Seq-rep2")]
GROUPS = {"SVA_A-D": {"SVA_A", "SVA_B", "SVA_C", "SVA_D"}, "SVA_E-F": {"SVA_E", "SVA_F"}}
CONS_LEN = 1400
NB = CONS_LEN // args.bin


def load_signal():
    """Signal table + classes; densities, floors and per-copy pass masks."""
    totals = {}
    with open(os.path.join(RES, "library_totals.tsv")) as fh:
        next(fh)
        for line in fh:
            s, st, v = line.rstrip("\n").split("\t")
            totals[(s, st)] = float(v)
    cols = [f"{s}_{o}" for s, _ in SAMPLES for o in ("sense", "anti")]
    key, sub, plus, length = [], [], [], []
    raw = {c: [] for c in cols}
    with gzip.open(os.path.join(RES, "te_copy_signal.tsv.gz"), "rt") as fh:
        ci = {c: i for i, c in enumerate(fh.readline().rstrip("\n").split("\t"))}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            key.append((f[ci["chrom"]], int(f[ci["start"]]), int(f[ci["end"]]), f[ci["strand"]],
                        f[ci["subfamily"]]))
            sub.append(f[ci["subfamily"]])
            plus.append(f[ci["strand"]] == "+")
            length.append(int(f[ci["length"]]))
            for c in cols:
                raw[c].append(float(f[ci[c]]))
    plus = np.array(plus)
    length = np.array(length, float)
    raw = {k: np.array(v) for k, v in raw.items()}
    with open(os.path.join(PROJ, "data", "mintseq", "te_copy_class_hg19.tsv")) as fh:
        next(fh)
        cls = np.array([l.rstrip("\n").split("\t")[1] for l in fh])
    if len(cls) != len(key):
        sys.exit("class table not row-aligned")
    passing, bg = {}, {}
    for o, k in (("sense", "sense"), ("antisense", "anti")):
        from_pos = plus if o == "sense" else ~plus

        def dens(s):
            tot = np.where(from_pos, totals[(s, "pos")], totals[(s, "neg")])
            return raw[f"{s}_{k}"] / (length * tot) * 1e9

        ip = dens("mint_r1") + dens("mint_r2")
        inp = dens("tt_r1") + dens("tt_r2")
        ok = inp >= 0.25 * np.median(inp[inp > 0])
        passing[o] = ok
        # Reference: ratio of summed signal (density x length = total) over all
        # qualifying TE copies, per host class.
        for c in ("all", "intergenic"):
            m = ok & ((cls == c) if c != "all" else True)
            bg[(o, c)] = float(np.log2((ip[m] * length[m]).sum() / (inp[m] * length[m]).sum()))
    row = {kk: i for i, kk in enumerate(key)}
    return row, cls, passing, bg, totals, np.array(sub)


def read_rmsk_sva():
    out = []
    canon = {"chr%d" % i for i in range(1, 23)} | {"chrX", "chrY"}
    with open(args.rmsk) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if not f[10].startswith("SVA") or f[5] not in canon:
                continue
            strand = f[9]
            rs, re_, rl = int(f[13]), int(f[14]), int(f[15])
            cs, ce = (rs, re_) if strand == "+" else (rl, re_)
            out.append((f[5], int(f[6]), int(f[7]), strand, f[10], cs, ce))
    return out


def cons_bins(L, strand, cs, ce):
    """Consensus bin for each genomic base offset 0..L-1 (linear map, 1-based cs..ce)."""
    j = np.arange(L, dtype=float)
    if strand == "-":
        j = (L - 1) - j
    pos = cs + j * (ce - cs) / max(L - 1, 1)
    return np.clip(((pos - 1) // args.bin).astype(int), 0, NB - 1)


def main():
    row, cls, passing, bg, totals, sub = load_signal()
    copies = read_rmsk_sva()
    bws = {(lab, st): pyBigWig.open(os.path.join(BWDIR, f"{stem}.{st}.bigWig"))
           for lab, stem in SAMPLES for st in ("pos", "neg")}

    # Per copy, per bin, per strand: [ip, input, bases]. Kept per copy for the bootstrap.
    recs = []   # (group, class, pass_sense, pass_anti, arr[2 strands, 3, NB], seq-fetch info)
    missing = 0
    for chrom, s, e, strand, name, cs, ce in copies:
        i = row.get((chrom, s, e, strand, name))
        if i is None:
            missing += 1
            continue
        grp = next((g for g, m in GROUPS.items() if name in m), None)
        L = e - s
        b = cons_bins(L, strand, cs, ce)
        arr = np.zeros((2, 3, NB))
        for si, o in enumerate(("sense", "antisense")):
            # sense strand file = copy's own strand
            st = ("pos" if strand == "+" else "neg") if o == "sense" else \
                 ("neg" if strand == "+" else "pos")
            ip = np.zeros(L)
            inp = np.zeros(L)
            for lab, _ in SAMPLES:
                v = np.nan_to_num(np.array(bws[(lab, st)].values(chrom, s, e), float))
                v = v / totals[(lab, st)] * 1e9
                if lab.startswith("mint"):
                    ip += v
                else:
                    inp += v
            arr[si, 0] = np.bincount(b, ip, NB)
            arr[si, 1] = np.bincount(b, inp, NB)
            arr[si, 2] = np.bincount(b, minlength=NB)
        recs.append(dict(i=i, group=grp, cls=cls[i], name=name, chrom=chrom, s=s, e=e,
                         strand=strand, b=b, arr=arr,
                         ok=(passing["sense"][i], passing["antisense"][i])))
    print("%d rmsk SVA rows on primary chromosomes, %d matched to the signal table (%d unmatched)"
          % (len(copies), len(recs), missing))
    if missing:
        sys.exit("unmatched SVA rows: the signal table and rmsk dump disagree")

    # ---- sequence tracks (sense strand of the copy) -------------------------
    k = 12
    alu_rows = [(c, s, e, st) for c, s, e, st, n in
                (kk for kk in row if kk[4].startswith("AluY") and 280 <= kk[2] - kk[1] <= 320)]
    rng = np.random.default_rng(args.seed)
    alu_rows = [alu_rows[j] for j in rng.choice(len(alu_rows), size=3000, replace=False)]
    track = {t: np.zeros(NB) for t in ("bases", "gc", "hex", "alu_kmer", "kmers",
                                         "drach_s", "drach_a")}
    alu_seqs = []
    a_d = [r for r in recs if r["group"] == "SVA_A-D"]
    by_chrom = {}
    for r in a_d:
        by_chrom.setdefault(r["chrom"], []).append(r)
    alu_by_chrom = {}
    for a in alu_rows:
        alu_by_chrom.setdefault(a[0], []).append(a)
    sva_seqs = []
    for name, seq in read_fasta(args.fasta, set(by_chrom) | set(alu_by_chrom)):
        for c, s, e, st in alu_by_chrom.get(name, []):
            top = seq[s:e].tobytes().decode()
            alu_seqs.append(top if st == "+" else top.translate(RC)[::-1])
        for r in by_chrom.get(name, []):
            top = seq[r["s"]:r["e"]]
            sva_seqs.append((r, top))

    def kmers(x):
        return {x[j:j + k] for j in range(len(x) - k + 1)}

    alu_s, alu_a = set(), set()
    for x in alu_seqs:
        alu_s |= kmers(x)
        alu_a |= kmers(x.translate(RC)[::-1])
    alu_a_only = alu_a - alu_s
    for r, top in sva_seqs:
        L = len(top)
        b_gen = r["b"]  # bin per genomic offset (already strand-aware)
        gc = np.isin(top, np.frombuffer(b"GC", np.uint8))
        track["bases"] += np.bincount(b_gen, minlength=NB)
        track["gc"] += np.bincount(b_gen, gc, NB)
        # Sense-strand motifs at genomic offsets: on '+' sense = top strand.
        if r["strand"] == "+":
            hexs = motif_starts(top, "CCCTCT")
            d_s, d_a = motif_starts(top, "DRACH"), motif_starts(top, "DGTYH")
        else:
            hexs = motif_starts(top, "AGAGGG")
            d_s, d_a = motif_starts(top, "DGTYH"), motif_starts(top, "DRACH")
        track["hex"] += np.bincount(b_gen, hexs, NB)
        track["drach_s"] += np.bincount(b_gen, d_s, NB)
        track["drach_a"] += np.bincount(b_gen, d_a, NB)
        tops = top.tobytes().decode()
        sense = tops if r["strand"] == "+" else tops.translate(RC)[::-1]
        # k-mer j on the sense strand covers sense offsets j..j+k-1; its genomic
        # offset (for the bin) is j on '+', L-1-j on '-'.
        hit = np.array([sense[j:j + k] in alu_a_only for j in range(L - k + 1)], bool)
        gpos = np.arange(L - k + 1) if r["strand"] == "+" else (L - 1) - np.arange(L - k + 1)
        track["alu_kmer"] += np.bincount(b_gen[gpos], hit, NB)
        track["kmers"] += np.bincount(b_gen[gpos], minlength=NB)
    with np.errstate(invalid="ignore", divide="ignore"):
        tr = dict(gc=track["gc"] / track["bases"],
                  hex_per_kb=1000 * track["hex"] / track["bases"],
                  alu_like=track["alu_kmer"] / track["kmers"],
                  drach_kb_sense=1000 * track["drach_s"] / track["bases"],
                  drach_kb_anti=1000 * track["drach_a"] / track["bases"])

    # ---- profiles --------------------------------------------------------------
    rows_out = []
    prof = {}
    for grp in GROUPS:
        for cl in ("all", "intergenic"):
            for si, o in enumerate(("sense", "antisense")):
                sel = [r for r in recs if r["group"] == grp and r["ok"][si]
                       and (cl == "all" or r["cls"] == cl)]
                if len(sel) < 10:
                    continue
                A = np.array([r["arr"][si] for r in sel])          # n x 3 x NB
                ip, inp, nb_ = A[:, 0].sum(0), A[:, 1].sum(0), A[:, 2].sum(0)
                ncopy = (A[:, 2] > 0).sum(0)
                with np.errstate(divide="ignore", invalid="ignore"):
                    lr = np.log2(ip / inp)
                rg = np.random.default_rng(args.seed)
                bs = np.empty((args.boot, NB))
                for bi in range(args.boot):
                    pick = rg.integers(0, len(sel), len(sel))
                    with np.errstate(divide="ignore", invalid="ignore"):
                        bs[bi] = np.log2(A[pick, 0].sum(0) / A[pick, 1].sum(0))
                bs[~np.isfinite(bs)] = np.nan
                lo, hi = np.nanpercentile(bs, [2.5, 97.5], axis=0)
                cov = inp / np.maximum(nb_, 1)
                prof[(grp, cl, o)] = dict(lr=lr, lo=lo, hi=hi, cov=cov, ncopy=ncopy, n=len(sel))
                for j in range(NB):
                    rows_out.append(dict(group=grp, host_class=cl, orientation=o,
                                         bin_start=j * args.bin + 1, n_copies_pass=len(sel),
                                         n_copies_in_bin=int(ncopy[j]), ip_sum=float(ip[j]),
                                         input_sum=float(inp[j]), log2_ip_input=float(lr[j]),
                                         ci_lo=float(lo[j]), ci_hi=float(hi[j]),
                                         input_per_base=float(cov[j]),
                                         bg_log2=bg[(o, cl)],
                                         **{t: float(v[j]) for t, v in tr.items()}))
                print("%-8s %-10s %-9s %4d copies  whole-element log2 %.2f (bg %.2f)"
                      % (grp, cl, o, len(sel), np.log2(ip.sum() / inp.sum()), bg[(o, cl)]))
    cols = list(rows_out[0])
    with open(os.path.join(RES, "sva_profile.tsv"), "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows_out:
            fh.write("\t".join(f"{r[c]:.6g}" if isinstance(r[c], float) else str(r[c])
                               for c in cols) + "\n")
    print("wrote", os.path.join(RES, "sva_profile.tsv"))

    print("\nSVA_A-D sequence tracks by consensus bin (sense strand):")
    print("  %6s %6s %7s %8s %9s %9s" % ("bin", "GC", "hex/kb", "Alu-like", "DRACHs/kb", "DRACHa/kb"))
    for j in range(NB):
        print("  %6d %6.2f %7.1f %8.3f %9.1f %9.1f" % (j * args.bin + 1, tr["gc"][j], tr["hex_per_kb"][j],
                                                      tr["alu_like"][j], tr["drach_kb_sense"][j],
                                                      tr["drach_kb_anti"][j]))
    plot(prof, tr, bg)


def plot(prof, tr, bg):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    ink, ink2, grid, base = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
    col = {"sense": "#257de0", "antisense": "#f47230"}
    x = (np.arange(NB) + 0.5) * args.bin
    fig, axes = plt.subplots(5, 2, figsize=(11, 11), sharex=True,
                             gridspec_kw=dict(height_ratios=[3, 1.4, 1, 1, 1]))
    for ci, cl in enumerate(("all", "intergenic")):
        ax = axes[0, ci]
        for o in ("sense", "antisense"):
            p = prof.get(("SVA_A-D", cl, o))
            if p is None:
                continue
            ax.fill_between(x, p["lo"], p["hi"], color=col[o], alpha=0.18, lw=0)
            ax.plot(x, p["lr"], color=col[o], lw=2)
            ax.axhline(bg[(o, cl)], color=col[o], lw=1, ls=(0, (4, 3)))
            last = np.flatnonzero(np.isfinite(p["lr"]))[-1]
            ax.annotate("%s (n=%d)" % (o, p["n"]), (x[last], p["lr"][last]), xytext=(4, 0),
                        textcoords="offset points", color=ink, fontsize=8, va="center")
        ax.axhline(0, color=base, lw=0.8)
        ax.set_title("SVA_A-D, %s copies" % ("all" if cl == "all" else "intergenic (no host)"),
                     color=ink, fontsize=10, loc="left")
        ax.set_ylabel("log2 IP / input", color=ink2)
        ax.text(0.01, 0.02, "dashed: all qualifying TE copies, same strand & class",
                transform=ax.transAxes, fontsize=7, color=ink2)
        ax = axes[1, ci]
        for o in ("sense", "antisense"):
            p = prof.get(("SVA_A-D", cl, o))
            if p is not None:
                ax.plot(x, p["cov"], color=col[o], lw=2)
        ax.set_yscale("log")
        ax.set_ylabel("input per base\n(mappability)", color=ink2)
        tracks = [("gc", "GC fraction", ink), ("hex_per_kb", "CCCTCT / kb", ink),
                  ("alu_like", "Alu-like\n(12-mer share)", ink)]
        for ri, (t, lab, c) in enumerate(tracks):
            ax = axes[2 + ri, ci]
            ax.plot(x, tr[t], color=ink2, lw=1.5)
            ax.set_ylabel(lab, color=ink2)
        axes[4, ci].set_xlabel("SVA consensus position (bp, %d bp bins)" % args.bin, color=ink2)
    for ax in axes.flat:
        ax.grid(axis="y", color=grid, lw=0.6)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        for sp in ("left", "bottom"):
            ax.spines[sp].set_color(base)
        ax.tick_params(colors=ink2, labelsize=8)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(RES, "sva_profile.%s" % ext), dpi=150)
    print("wrote", os.path.join(RES, "sva_profile.{png,pdf}"))


if __name__ == "__main__":
    main()
