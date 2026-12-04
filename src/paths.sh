# Shared paths for the shell steps. Source it; never run it.
#
#   ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
#   source "$ROOT/src/paths.sh"
#
# Every value is project-relative by default and can be overridden from the
# environment, so nothing machine-specific lives in the scripts. src/paths.py
# holds the same defaults for the Python steps; change both together.
#
#   REF_DIR     references fetched by 00_refs.sh            data/ref
#   GTF         GENCODE v47 primary-assembly annotation      $REF_DIR/gencode.v47.primary_assembly.annotation.gtf.gz
#   GENOME_FA   GRCh38 primary assembly, uncompressed + .fai $REF_DIR/GRCh38.primary_assembly.genome.fa
#   TE_GTF      canonical L1/Alu/SVA annotation              $REF_DIR/hg38_L1_Alu_SVA_canonical.gtf
#   STAR_INDEX  STAR 2.7.2b genome index                     data/star_index
#   GEO_DIR     authors' per-sample count tables             data/geo_tables
#   WORK        FASTQ, BAMs, count tables                    work
: "${ROOT:?set ROOT before sourcing paths.sh}"
REF_DIR="${REF_DIR:-$ROOT/data/ref}"
GTF="${GTF:-$REF_DIR/gencode.v47.primary_assembly.annotation.gtf.gz}"
GENOME_FA="${GENOME_FA:-$REF_DIR/GRCh38.primary_assembly.genome.fa}"
TE_GTF="${TE_GTF:-$REF_DIR/hg38_L1_Alu_SVA_canonical.gtf}"
STAR_INDEX="${STAR_INDEX:-$ROOT/data/star_index}"
GEO_DIR="${GEO_DIR:-$ROOT/data/geo_tables}"
WORK="${WORK:-$ROOT/work}"
# Temporary files from STAR, samtools and fasterq-dump can run to tens of GB;
# keep them on the project volume rather than a small system /tmp.
export TMPDIR="${TMPDIR:-$WORK/tmp}"
mkdir -p "$TMPDIR"
