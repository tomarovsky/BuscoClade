# Advanced Usage

## Starting from completed BUSCO results

Move genome assemblies (or create empty placeholder files) into
`input/genomes/`, then place BUSCO output directories under `results/busco/`.
Expected structure for `Ailurus_fulgens.fasta`:

```
results/
    busco/
        Ailurus_fulgens/
            busco_sequences/
                fragmented_busco_sequences/
                multi_copy_busco_sequences/
                single_copy_busco_sequences/
            hmmer_output/
            logs/
            metaeuk_output/
            full_table_Ailurus_fulgens.tsv
            missing_busco_list_Ailurus_fulgens.tsv
            short_summary_Ailurus_fulgens.txt
            short_summary.json
            short_summary.specific.mammalia_odb10.Ailurus_fulgens.json
            short_summary.specific.mammalia_odb10.Ailurus_fulgens.txt
```

---

## Gap-aware insertion of reconstructed sequences

When `altref_gapaware_insertion: True`, BuscoClade uses an alternative
strategy to incorporate reconstructed sequences (both VCF-derived `.AltRef` and
consensus-FASTA-derived `.Consensus`) into multiple alignments. Instead of
including them in the aligner input — which multiplies wall time linearly with
the number of reconstructed samples — the pipeline runs the aligner only on the
reference genomes and FASTA-assembled species, then inserts each reconstructed
sequence into the finished alignment by copying the gap pattern of its
reference.

This is always valid in BuscoClade because reconstruction is substitution-only:
`apply_vcf_to_busco.py` applies only SNPs (indels ignored; one sample per VCF),
and `apply_consensus_to_busco.py` slices exon regions from a consensus genome
that is coordinate-identical to the reference. As a result, every reconstructed
gene has exactly the same ungapped length as the corresponding reference gene,
and the reference gap positions in the alignment are directly transferable.

### Execution flow with `altref_gapaware_insertion: True`

```
merged_sequences/          ← refs + FASTA species only (no reconstructed samples)
        │
        ▼
alignments/pre_altref/     ← aligner output (MAFFT / MUSCLE / PRANK)
        │
        │  add_altref_to_alignment.py
        ▼
alignments/raw/            ← reconstructed sequences inserted using reference gap positions
```

An explicit `species_list` controls the final alignment, overriding
`reconstruct_refs_as_species`. Use complete IDs such as `A.ref1.AltRef` and
`B.ref2.Consensus`. Both references serve as gap templates, but only `ref1`
remains in the output if you also list `ref1`. Without `species_list`,
`reconstruct_refs_as_species` controls whether all templates are retained.

The script `workflow/scripts/add_altref_to_alignment.py` handles the insertion
step. For each reference present in the alignment it:

1. Reads the aligned reference sequence and records gap positions.
2. Loads each unaligned reconstructed gene (VCF- or consensus-derived) from the BUSCO output directory.
3. Validates that the ungapped length matches the reference.
4. Inserts gaps at the same positions and appends the sequence to the alignment.
5. Matches the case (upper / lower) of the inserted sequence to the alignment convention.
6. Removes any reference used only as a gap template.

`common_ids` selects genes shared by all samples. Gap-aware insertion stops if a
reference or reconstructed gene is missing, an ID is duplicated, or a reconstructed
sequence does not match the ungapped reference length.

Before concatenation, each non-empty alignment must contain exactly one sequence
per expected sample, all of the same positive length. Empty files are skipped,
but concatenation fails if no non-empty alignment remains.

### When to use this option

| Scenario | Recommendation |
|---|---|
| Many reconstructed samples (>5–10) | `altref_gapaware_insertion: True` — significant speedup |
| Few reconstructed samples | Either setting works; `False` is simpler |
