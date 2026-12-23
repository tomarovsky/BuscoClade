"""Unit tests for workflow/scripts/apply_vcf_to_busco.py.

Covers the VCF-facing logic: sample resolution and the SNP-loading rules
(SNP-only filtering, genotype-aware allele selection, IUPAC het encoding,
and random-het allele draws).
"""
import random

import pytest

pysam = pytest.importorskip("pysam")

import apply_vcf_to_busco as avb


VCF_HEADER = (
    "##fileformat=VCFv4.2\n"
    "##contig=<ID=chr1,length=1000>\n"
    "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE1\n"
)

VCF_RECORDS = (
    "chr1\t10\t.\tA\tG\t.\t.\t.\tGT\t1/1\n"   # hom-alt SNP
    "chr1\t15\t.\tC\tT,A\t.\t.\t.\tGT\t0/1\n"  # het, multi-allelic
    "chr1\t20\t.\tAT\tA\t.\t.\t.\tGT\t1/1\n"   # indel (ref len 2) -> ignored
    "chr1\t25\t.\tG\tC\t.\t.\t.\tGT\t0/0\n"    # hom-ref
)


def _make_vcf(tmp_path, header, records, name="s.vcf"):
    """Write, bgzip and tabix-index a VCF; return an open VariantFile."""
    path = tmp_path / name
    path.write_text(header + records)
    gz = pysam.tabix_index(str(path), preset="vcf", force=True)  # -> <path>.gz + .tbi
    return pysam.VariantFile(gz)


# ---------------------------------------------------------------------------
# Sample resolution
# ---------------------------------------------------------------------------

def test_resolve_vcf_sample_single_sample_autodetected(tmp_path):
    vcf = _make_vcf(tmp_path, VCF_HEADER, VCF_RECORDS)
    assert avb.resolve_vcf_sample(vcf, None) == "SAMPLE1"
    assert avb.resolve_vcf_sample(vcf, "SAMPLE1") == "SAMPLE1"


def test_resolve_vcf_sample_unknown_sample_exits(tmp_path):
    vcf = _make_vcf(tmp_path, VCF_HEADER, VCF_RECORDS)
    with pytest.raises(SystemExit):
        avb.resolve_vcf_sample(vcf, "NOPE")


def test_resolve_vcf_sample_sites_only_returns_none(tmp_path):
    header = (
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=1000>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    )
    vcf = _make_vcf(tmp_path, header, "chr1\t10\t.\tA\tG\t.\t.\t.\n", name="sites.vcf")
    assert avb.resolve_vcf_sample(vcf, None) is None


# ---------------------------------------------------------------------------
# SNP loading
# ---------------------------------------------------------------------------

def test_load_vcf_snps_rejects_unknown_contig(tmp_path):
    with _make_vcf(tmp_path, VCF_HEADER, VCF_RECORDS) as vcf:
        with pytest.raises(ValueError, match="contig"):
            avb.load_vcf_snps(vcf, "1", 1, 3, "SAMPLE1", iupac=False)


@pytest.mark.parametrize("corrupt", [False, True])
def test_load_vcf_snps_rejects_unusable_index(tmp_path, corrupt):
    _make_vcf(tmp_path, VCF_HEADER, VCF_RECORDS).close()
    index = tmp_path / "s.vcf.gz.tbi"
    if corrupt:
        index.write_bytes(b"invalid index")
    else:
        index.unlink()
    with pysam.VariantFile(str(tmp_path / "s.vcf.gz")) as vcf:
        with pytest.raises(ValueError, match="index"):
            avb.load_vcf_snps(vcf, "chr1", 1, 3, "SAMPLE1", iupac=False)


@pytest.mark.parametrize("chrom", ["chr1", "chr2"])
def test_empty_region_preserves_reference(tmp_path, chrom):
    header = VCF_HEADER.replace("#CHROM", "##contig=<ID=chr2,length=1000>\n#CHROM")
    output = tmp_path / "output"
    output.mkdir()
    reference = f">gene|{chrom}:0-2|+\nATG\n"
    (tmp_path / "gene.fna").write_text(reference)
    (tmp_path / "gene.gff").touch()
    with _make_vcf(tmp_path, header, VCF_RECORDS) as vcf:
        avb.process_busco_gene("gene", tmp_path, output, vcf, "SAMPLE1", False,
                               {}, {("gene", chrom): [(1, 3)]})
    assert (output / "gene.fna").read_text() == reference


def test_load_vcf_snps_non_iupac_uses_alt_allele(tmp_path):
    vcf = _make_vcf(tmp_path, VCF_HEADER, VCF_RECORDS)
    snps = avb.load_vcf_snps(vcf, "chr1", 1, 30, "SAMPLE1", iupac=False)
    # 10: hom-alt -> G; 15: het picks first ALT -> T; 20 indel skipped; 25 hom-ref dropped.
    assert snps == {10: "G", 15: "T"}


def test_load_vcf_snps_iupac_encodes_hets(tmp_path):
    vcf = _make_vcf(tmp_path, VCF_HEADER, VCF_RECORDS)
    snps = avb.load_vcf_snps(vcf, "chr1", 1, 30, "SAMPLE1", iupac=True)
    # 10: {G} -> G; 15: {C,T} -> Y; 20 indel skipped; 25: {G} -> G.
    assert snps == {10: "G", 15: "Y", 25: "G"}


def test_load_vcf_snps_sites_only(tmp_path):
    header = (
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=1000>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    )
    records = "chr1\t10\t.\tA\tG\t.\t.\t.\n"
    vcf = _make_vcf(tmp_path, header, records, name="sites.vcf")
    assert avb.load_vcf_snps(vcf, "chr1", 1, 30, None, iupac=False) == {10: "G"}
    vcf2 = _make_vcf(tmp_path, header, records, name="sites2.vcf")
    assert avb.load_vcf_snps(vcf2, "chr1", 1, 30, None, iupac=True) == {10: "R"}


# ---------------------------------------------------------------------------
# Random-het allele draws
# ---------------------------------------------------------------------------

def _random_het_snps(tmp_path, seed, name):
    vcf = _make_vcf(tmp_path, VCF_HEADER, VCF_RECORDS, name=name)
    return avb.load_vcf_snps(
        vcf, "chr1", 1, 30, "SAMPLE1",
        iupac=False, random_het=True, rng=random.Random(seed),
    )


def test_load_vcf_snps_random_het_resolves_to_single_base(tmp_path):
    snps = _random_het_snps(tmp_path, seed=0, name="rh.vcf")
    # 10 hom-alt -> G always; 15 het (C/T,A) -> a single REF/ALT base, never IUPAC;
    # 20 indel skipped; 25 hom-ref -> REF G. No ambiguity codes appear.
    assert snps[10] == "G"
    assert snps[15] in {"C", "T"}
    assert snps[25] == "G"
    assert set(snps) == {10, 15, 25}


def test_load_vcf_snps_random_het_is_reproducible_per_seed(tmp_path):
    a = _random_het_snps(tmp_path, seed=42, name="rh_a.vcf")
    b = _random_het_snps(tmp_path, seed=42, name="rh_b.vcf")
    assert a == b


def test_load_vcf_snps_random_het_draws_both_alleles_across_seeds(tmp_path):
    # Over many seeds the het site must resolve to both REF (C) and ALT (T),
    # confirming the draw is genuinely random rather than a fixed pick.
    seen = {
        _random_het_snps(tmp_path, seed=s, name=f"rh_{s}.vcf")[15]
        for s in range(20)
    }
    assert seen == {"C", "T"}
