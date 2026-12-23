#!/usr/bin/env python3
__author__ = "tomarovsky"
import argparse
from collections import defaultdict
from Bio import SeqIO

def main():
    sequence_map = defaultdict(list)
    total_length = 0
    empty_files = 0
    expected = set(args.species) if args.species is not None else None
    if expected is not None and len(expected) != len(args.species):
        raise ValueError("Duplicate ID in expected species list")

    for path in args.input:
        gene = {}
        for record in SeqIO.parse(path, "fasta"):
            if record.id in gene:
                raise ValueError(f"{path}: Duplicate ID {record.id}")
            gene[record.id] = str(record.seq)
        if not gene:
            empty_files += 1
            continue

        if expected is None:
            expected = set(gene)
        if gene.keys() != expected:
            raise ValueError(f"{path}: missing {sorted(expected - gene.keys())}, "
                             f"unexpected {sorted(gene.keys() - expected)}")
        lengths = {len(seq) for seq in gene.values()}
        if len(lengths) != 1 or 0 in lengths:
            raise ValueError(f"{path}: invalid sequence lengths {sorted(lengths)}")
        total_length += lengths.pop()
        for name, seq in gene.items():
            sequence_map[name].append(seq)

    if not sequence_map:
        raise ValueError("No non-empty alignments to concatenate")

    print(f"Total input files: {len(args.input)}")
    print(f"Non-empty files: {len(args.input) - empty_files}")
    print(f"Empty files: {empty_files}")

    with open(args.output, "w") as outfile:
        for name, fragments in sequence_map.items():
            outfile.write(f">{name}\n")
            outfile.write("".join(fragments))
            outfile.write("\n")
    print(f"Sequence length in output FASTA: {total_length}")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="script for concatenate FASTA files into one big FASTA file by concatenating sequences with the same identifier"
    )
    parser.add_argument("--species", nargs="+", help="Expected IDs (default: first non-empty alignment)")
    group_required = parser.add_argument_group("Required options")
    group_required.add_argument("-i", "--input", type=str, nargs="+", help="input list of concat FASTA files with the same headers")
    group_required.add_argument("-o", "--output", type=str, help="output FASTA file name")
    args = parser.parse_args()
    main()
