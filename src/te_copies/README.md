# te_copies: one row per TE copy, with its host-gene class

Shared input for every stage that splits copies by host context: eCLIP host context
(`src/enrich_host_context.py`), all of `src/imargi/`, `src/nuclear/te_nuclear_position.py`
and, with an hg19 key, MINT-Seq (`src/mintseq/enrich_m6a.py --keep`).

```bash
deps/.pixi/envs/default/bin/python src/te_copies/make_copy_key.py           # -> data/te_copies/te_copy_key.tsv
deps/.pixi/envs/default/bin/python src/te_copies/partition_copies.py \
    data/gencode.v48.annotation.gtf.gz                                      # -> data/te_copies/te_copy_class.tsv
```

- **Key:** `gene_id` is `TE<n>`, the 1-based record order in `hg38_L1_Alu_SVA_canonical.gtf`
  (2,224,106 copies). Coordinates are copied from the GTF, so they are **1-based inclusive**:
  `cache/te_index.pkl` start + 1 == key start.
- **Classes:** `intergenic`, `intronic_sense`, `exonic_sense`, `intronic_anti`, `exonic_anti`,
  `ambiguous` (genes on both strands), `no_annotation` (a sequence GENCODE has no genes for;
  never folded into `intergenic`). "Genic" means any GENCODE gene of any biotype, which makes
  `intergenic` the strictest class.
- **Use GENCODE v48.** The committed host-context tables used it. `partition_copies.py` works
  in GTF coordinates, so don't paste the half-open overlap test from `build_te_index.py` or the
  eCLIP scripts into it.
- **MINT-Seq (hg19):** `src/mintseq/make_hg19_key.py` writes an hg19 key, then run
  `partition_copies.py` on it with `data/gencode.v19.annotation.gtf.gz` (see
  `src/mintseq/README.md`).

These scripts came from the removed chrrna stage (`make_saf.py`, `08_partition_copies.py`).
The SAF output is gone, but ids, coordinates and classes are unchanged. Both outputs were
regenerated on 2026-12-03 and are byte-identical to the files built by the old scripts.
