"""Check both reconstruction entry points with a failed gene between valid genes."""
import sys

import pytest

pysam = pytest.importorskip("pysam")
import apply_consensus_to_busco
import apply_vcf_to_busco


@pytest.mark.parametrize("source", ["vcf", "consensus"])
def test_incomplete_reconstruction_fails_after_processing_all_genes(
    tmp_path, monkeypatch, capsys, source
):
    genes = tmp_path / "genes"
    genes.mkdir()
    initial = tmp_path / "initial_results"
    initial.mkdir()
    output = tmp_path / "output"
    rows = []
    for gene in ("A", "B", "C"):
        row = f"chr1\tMetaEuk\tCDS\t1\t3\t.\t+\t.\tTarget_ID={gene};\n"
        rows.append(row)
        (genes / f"{gene}.gff").write_text(row)
        (genes / f"{gene}.fna").write_text("" if gene == "B" else f">{gene}|chr1:0-2|+\nATG\n")
    (initial / "genes.gff").write_text("".join(rows))

    if source == "vcf":
        script = apply_vcf_to_busco
        vcf = tmp_path / "sample.vcf"
        vcf.write_text("##fileformat=VCFv4.2\n##contig=<ID=chr1,length=3>\n"
                       "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                       "chr1\t2\t.\tT\tC\t.\tPASS\t.\n")
        path = pysam.tabix_index(str(vcf), preset="vcf")
    else:
        script = apply_consensus_to_busco
        path = tmp_path / "sample.fa"
        path.write_text(">chr1\nACG\n")

    monkeypatch.setattr(sys, "argv", [script.__file__, f"--{source}", str(path),
        "--single_copy_busco_sequences", str(genes), "--metaeuk_output", str(tmp_path),
        "--output_dir", str(output)])
    with pytest.raises(SystemExit) as exc:
        script.main()
    assert exc.value.code == 1
    log = capsys.readouterr().out
    assert "ERROR: B:" in log
    assert "2 succeeded, 1 failed" in log
    for gene in ("A", "C"):
        assert (output / f"{gene}.fna").read_text().endswith("ACG\n")
