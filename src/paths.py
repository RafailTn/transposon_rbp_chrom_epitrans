"""Shared paths for the Python steps; same defaults and env overrides as paths.sh.

Scripts run as `python src/<step>.py`, so `import paths` resolves to this file.
"""
import hashlib
import os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
REF_DIR = os.environ.get("REF_DIR", os.path.join(ROOT, "data", "ref"))
GTF = os.environ.get("GTF", os.path.join(
    REF_DIR, "gencode.v47.primary_assembly.annotation.gtf.gz"))
GENOME_FA = os.environ.get("GENOME_FA", os.path.join(
    REF_DIR, "GRCh38.primary_assembly.genome.fa"))
TE_GTF = os.environ.get("TE_GTF", os.path.join(REF_DIR, "hg38_L1_Alu_SVA_canonical.gtf"))
GEO_DIR = os.environ.get("GEO_DIR", os.path.join(ROOT, "data", "geo_tables"))
DATA_DIR = os.environ.get("DATA_DIR", os.path.join(ROOT, "data"))
WORK = os.environ.get("WORK", os.path.join(ROOT, "work"))
STAR_INDEX = os.environ.get("STAR_INDEX", os.path.join(ROOT, "data", "star_index"))


# Stamps: same contract as paths.sh. An output is reused only if <out>.stamp
# holds the fingerprint of (script md5, parameters, input sizes + mtimes).
def fingerprint(script, params=(), inputs=()):
    h = hashlib.md5()
    with open(script, "rb") as fh:
        h.update(hashlib.md5(fh.read()).hexdigest().encode())
    for p in params:
        h.update(("p %s\n" % (p,)).encode())
    for f in inputs:
        if os.path.exists(f):
            st = os.stat(f)
            h.update(("i %s %d %d\n" % (f, st.st_size, int(st.st_mtime))).encode())
        else:
            h.update(("i %s MISSING\n" % f).encode())
    return h.hexdigest()


def stamp_ok(out, fp):
    try:
        return os.path.getsize(out) > 0 and open(out + ".stamp").read().strip() == fp
    except OSError:
        return False


def write_stamp(out, fp):
    with open(out + ".stamp", "w") as fh:
        fh.write(fp + "\n")
