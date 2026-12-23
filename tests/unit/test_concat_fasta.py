"""Unit tests for workflow/scripts/concat_fasta.py.

Verifies that per-gene FASTA files are concatenated by shared header, in file
order, and that empty inputs are tolerated (dropped genes on prank routes).
"""
from types import SimpleNamespace

import pytest
from Bio import SeqIO

import concat_fasta as cf


def _fasta_dict(path):
    return {r.id: str(r.seq) for r in SeqIO.parse(str(path), "fasta")}


def test_main_concatenates_by_header_in_input_order(tmp_path, capsys):
    f1 = tmp_path / "gene1.fna"
    f2 = tmp_path / "gene2.fna"
    f1.write_text(">sp1\nAAA\n>sp2\nCCC\n")
    f2.write_text(">sp2\nT-TG\n>sp1\nGGGA\n")
    out = tmp_path / "concat.fna"

    cf.args = SimpleNamespace(input=[str(f1), str(f2)], output=str(out), species=["sp1", "sp2"])
    cf.main()

    assert out.read_bytes() == b">sp1\nAAAGGGA\n>sp2\nCCCT-TG\n"
    assert "Sequence length in output FASTA: 7\n" in capsys.readouterr().out


def test_main_tolerates_empty_input_files(tmp_path):
    f1 = tmp_path / "gene1.fna"
    empty = tmp_path / "gene_empty.fna"
    f1.write_text(">sp1\nAAA\n>sp2\nCCC\n")
    empty.write_text("")  # e.g. a prank gene that timed out
    out = tmp_path / "concat.fna"

    cf.args = SimpleNamespace(input=[str(f1), str(empty)], output=str(out), species=None)
    cf.main()

    assert _fasta_dict(out) == {"sp1": "AAA", "sp2": "CCC"}


@pytest.mark.parametrize("genes, species, error", [
    ([">A\nAAA\n", ">B\nCCC\n"], None, "missing.*A.*unexpected.*B"),
    ([">A\nAAA\n"], ["A", "B"], "missing.*B"),
    ([">A\nAAA\n>B\nCCC\n"], ["A"], "unexpected.*B"),
    ([">A\nAAA\n>A annotation\nCCC\n"], None, "Duplicate.*A"),
    ([">A\nAAA\n>B\nCC\n", ">A\nTT\n>B\nGGG\n"], None, "length"),
    ([">A\n"], None, "length"),
    ([">A\nAAA\n"], ["A", "A"], "Duplicate ID"),
    ([""], None, "No non-empty"),
])
def test_invalid_alignment_does_not_write_output(tmp_path, genes, species, error):
    paths = []
    for i, contents in enumerate(genes):
        path = tmp_path / f"gene{i}.fna"
        path.write_text(contents)
        paths.append(path)
    out = tmp_path / "concat.fna"
    cf.args = SimpleNamespace(input=paths, output=out, species=species)
    with pytest.raises(ValueError, match=error):
        cf.main()
    assert not out.exists()
