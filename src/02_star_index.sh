#!/usr/bin/env bash
# Build the hg38 STAR index. Run once on the server; ~32 GB RAM, ~1 h.
#
# No GTF is passed to genomeGenerate on purpose. Splice junctions from a gene
# annotation would bias alignment toward annotated exons, and most TE copies are
# intronic or intergenic -- the thing being measured here is precisely the reads
# that a gene-model-guided aligner would down-weight. Quantification happens
# afterwards with featureCounts against the TE SAF.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$ROOT/src/paths.sh"

# Defaults from src/paths.sh: $GENOME_FA (00_refs.sh) and $STAR_INDEX.
GENOME_FA="${1:-$GENOME_FA}"
IDX="${2:-$STAR_INDEX}"
[ -s "$GENOME_FA" ] || { echo "missing $GENOME_FA -- run 00_refs.sh first" >&2; exit 1; }
THREADS="${THREADS:-16}"

command -v STAR >/dev/null || { echo "missing STAR" >&2; exit 1; }

mkdir -p "$IDX"
STAR --runMode genomeGenerate \
     --outTmpDir "$TMPDIR/star_index_$$" \
     --runThreadN "$THREADS" \
     --genomeDir "$IDX" \
     --genomeFastaFiles "$GENOME_FA"

echo "index written to $IDX"
