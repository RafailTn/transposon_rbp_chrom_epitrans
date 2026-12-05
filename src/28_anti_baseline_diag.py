#!/usr/bin/env python
"""What is in the anti-host intron baseline (intron_anti, 08/09)?

WHY. The anti-host channel (reads antisense to a host intron) is the baseline
for host-opposite TE reads in 10/11. In the first version it was
cytoplasm-heavy (K562 log2 chr/cyto +0.8 under gene normalisation, against +4
for the host-strand baseline), which a baseline of nascent antisense RNA should
not be. 08 now subtracts all RepeatMasker, every exon of every biotype on both
strands +- EXON_MARGIN, rDNA and opposite-strand gene bodies (+- ANTI_PAD).
This says what the remaining fragments are, so the residual gap between the two
baselines is explained rather than assumed.

WHAT. featureCounts -M --fracOverlap BASE_FRAC -R BAM over the anti SAF
(strand flipped, as 09) for
one chromatin and one cytoplasm library of CELL; every ASSIGNED fragment (read
1 only, so a fragment counts once) gets ONE class, first match wins:
  multimap   NH > 1
  spliced    N in read 1's CIGAR (a spliced antisense transcript)
  exon       read 1 overlaps an exon of any biotype on either strand (exons
             within EXON_MARGIN are already masked, so this is the margin's
             leak)
  rmsk:<class>  read 1 overlaps a RepeatMasker record (should be ~0 after 08)
  clean      none of the above
Also the 20 features (host genes) holding the most fragments, with their share
of the library's anti-baseline total: a few loci holding most of it point at
specific unannotated transcripts rather than at diffuse antisense RNA.

Writes results[/<CELL>]/anti_baseline_diag.tsv and anti_baseline_diag_top.tsv.

Usage: [CELL=K562] [LIBS=chr_lib,cyto_lib] 28_anti_baseline_diag.py [anti.saf] [bam_dir]
"""
import gzip
import importlib.util
import os
import re
import shutil
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict

import numpy as np

import paths  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = paths.ROOT
SAF = sys.argv[1] if len(sys.argv) > 1 else os.path.join(paths.DATA_DIR, "gencode_intron_anti.saf")
BAMDIR = sys.argv[2] if len(sys.argv) > 2 else os.path.join(paths.WORK, "bam")
CELL = os.environ.get("CELL", "K562")
RES = os.environ.get("RES") or (os.path.join(ROOT, "results") if CELL == "K562"
                                else os.path.join(ROOT, "results", CELL))
LIBS = os.environ.get("LIBS", "%s_chr_Takara_rep1,%s_cyto_Takara_rep1" % (CELL, CELL)).split(",")
THREADS = os.environ.get("THREADS", "8")
BASE_FRAC = os.environ.get("BASE_FRAC", "0.9")      # as 09
CIG = re.compile(r"(\d+)([MIDNSHP=X])")


def load08():
    spec = importlib.util.spec_from_file_location("ctx08", os.path.join(HERE, "08_context.py"))
    mod = importlib.util.module_from_spec(spec)
    argv, sys.argv = sys.argv, sys.argv[:1]
    spec.loader.exec_module(mod)
    sys.argv = argv
    return mod


class Ivs:
    """Sorted, merged 1-based intervals per chrom; overlap test by bisection."""

    def __init__(self, d):
        self.s = {c: np.array([a for a, _ in v], np.int64) for c, v in d.items()}
        self.e = {c: np.array([b for _, b in v], np.int64) for c, v in d.items()}

    def hit(self, c, a, b):
        if c not in self.s:
            return False
        i = np.searchsorted(self.s[c], b, side="right") - 1
        return i >= 0 and self.e[c][i] >= a


def rmsk_by_class(ctx08):
    rep = defaultdict(lambda: defaultdict(list))
    with gzip.open(ctx08.RMSK, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            rep[f[11]][f[5]].append([int(f[6]) + 1, int(f[7])])
    return {k: Ivs({c: ctx08.merge(v) for c, v in d.items()}) for k, d in rep.items()}


def main():
    ctx08 = load08()
    _, exons = ctx08.load_genes_all(paths.GTF)
    ex = defaultdict(list)
    for (c, _), v in exons.items():
        ex[c] += v
    exon_iv = Ivs({c: ctx08.merge(v) for c, v in ex.items()})
    rmsk = rmsk_by_class(ctx08)
    names = {}
    with gzip.open(paths.GTF, "rt") as fh:
        for line in fh:
            if "\tgene\t" in line:
                a = line.split("\t")[8]
                names[re.search(r'gene_id "([^"]+)"', a).group(1)] = re.search(r'gene_name "([^"]+)"', a).group(1)

    os.makedirs(RES, exist_ok=True)
    rows, top_rows = [], []
    tmp = tempfile.mkdtemp(dir=os.environ.get("TMPDIR", paths.WORK))
    try:
        for lib in LIBS:
            bam = os.path.join(BAMDIR, "%s.Aligned.sortedByCoord.out.bam" % lib)
            strand = os.environ.get("STRAND_" + lib, os.environ.get("STRAND_DEFAULT", "2"))
            anti = str(3 - int(strand))
            subprocess.run(["featureCounts", "-M", "-F", "SAF", "-T", THREADS, "-p", "--countReadPairs",
                            "-s", anti, "--fracOverlap", BASE_FRAC, "-R", "BAM", "--Rpath", tmp, "-a", SAF,
                            "-o", os.path.join(tmp, "fc.txt"), bam],
                           check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            rbam = os.path.join(tmp, os.path.basename(bam) + ".featureCounts.bam")
            cls, feat = Counter(), Counter()
            view = subprocess.Popen(["samtools", "view", "-f", "64", rbam], stdout=subprocess.PIPE, text=True)
            for line in view.stdout:
                f = line.rstrip("\n").split("\t")
                tags = {t[:2]: t[5:] for t in f[11:]}
                if tags.get("XS") != "Assigned":
                    continue
                c, pos, cig = f[2], int(f[3]), f[5]
                end = pos - 1 + sum(int(n) for n, op in CIG.findall(cig) if op in "MDN=X")
                if int(tags.get("NH", "1")) > 1:
                    k = "multimap"
                elif "N" in cig:
                    k = "spliced"
                elif exon_iv.hit(c, pos, end):
                    k = "exon"
                else:
                    k = next(("rmsk:" + rc for rc, iv in rmsk.items() if iv.hit(c, pos, end)), "clean")
                cls[k] += 1
                for g in tags.get("XT", "").split(","):
                    if g:
                        feat[g] += 1
            view.wait()
            os.remove(rbam)
            tot = sum(cls.values())
            print("== %s: %d assigned anti-baseline fragments (read 1, -M)" % (lib, tot))
            for k, n in cls.most_common():
                rows.append((lib, k, n, n / tot if tot else float("nan")))
                print("  %-20s %9d  %5.1f%%" % (k, n, 100 * n / tot if tot else 0))
            ftot = sum(feat.values())
            for g, n in feat.most_common(20):
                top_rows.append((lib, g, names.get(g, ""), n, n / ftot if ftot else float("nan")))
            print("  top-20 features hold %.1f%% of fragments"
                  % (100 * sum(n for _, n in feat.most_common(20)) / ftot if ftot else 0))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    with open(os.path.join(RES, "anti_baseline_diag.tsv"), "w") as fh:
        fh.write("sample\tclass\tfragments\tshare\n")
        for r in rows:
            fh.write("%s\t%s\t%d\t%.5f\n" % r)
    with open(os.path.join(RES, "anti_baseline_diag_top.tsv"), "w") as fh:
        fh.write("sample\tgene_id\tgene_name\tfragments\tshare\n")
        for r in top_rows:
            fh.write("%s\t%s\t%s\t%d\t%.5f\n" % r)
    print("wrote %s/anti_baseline_diag{,_top}.tsv" % RES)


if __name__ == "__main__":
    main()
