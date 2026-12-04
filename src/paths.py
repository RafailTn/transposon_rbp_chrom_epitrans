"""Shared paths for the Python steps; same defaults and env overrides as paths.sh.

Scripts run as `python src/<step>.py`, so `import paths` resolves to this file.
"""
import os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
REF_DIR = os.environ.get("REF_DIR", os.path.join(ROOT, "data", "ref"))
GTF = os.environ.get("GTF", os.path.join(
    REF_DIR, "gencode.v47.primary_assembly.annotation.gtf.gz"))
GENOME_FA = os.environ.get("GENOME_FA", os.path.join(
    REF_DIR, "GRCh38.primary_assembly.genome.fa"))
TE_GTF = os.environ.get("TE_GTF", os.path.join(REF_DIR, "hg38_L1_Alu_SVA_canonical.gtf"))
GEO_DIR = os.environ.get("GEO_DIR", os.path.join(ROOT, "data", "geo_tables"))
WORK = os.environ.get("WORK", os.path.join(ROOT, "work"))
