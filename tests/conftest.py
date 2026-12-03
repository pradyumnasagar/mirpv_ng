# tests/conftest.py
"""
Shared pytest fixtures for miRPV-NG tests.
"""

import pytest


# ==================== Sample Sequences ====================

@pytest.fixture
def simple_hairpin_seq():
    """A simple 70nt hairpin-like sequence."""
    return "CCUGCCGACUAUGCCAAUUGUCAGGUCCCAACCUGGGCUGGGGUCCGAGGGGAGUUGGUAGAUGGGUGG"


@pytest.fixture
def simple_hairpin_struct():
    """Expected structure for the simple hairpin (pre-computed)."""
    # This is a realistic hairpin structure with paired brackets
    return "(((((((.((((((((((((((......))))))))...........))))))))))))......."


@pytest.fixture
def simple_hairpin_mfe():
    """Example MFE value."""
    return -25.5


@pytest.fixture
def short_seq():
    """A short sequence (too short for hairpin)."""
    return "ACGUACGU"


@pytest.fixture
def short_struct():
    """Structure for short sequence."""
    return "........"


@pytest.fixture
def valid_mirna_seq():
    """Known pre-miRNA-like sequence from examples."""
    return "ATCCTGCCGACTATGCCAATTGTCAGGTCCCAACCTGGGCTGGGGTCCGAGGGGAGTTGGTAGATGGGTGGCAGGTAGT"


# ==================== Sample FASTA Content ====================

@pytest.fixture
def sample_fasta_content():
    """Sample FASTA file content for testing read_fasta."""
    return """>seq1
ACGUACGUACGU
>seq2
GCAUGCAUGCAU
>seq3 with description
UUUAAACCCGGG
"""


# ==================== Model Path ====================

@pytest.fixture
def rf_model_path():
    """Path to the pre-trained RF model."""
    from pathlib import Path
    return Path(__file__).parent.parent / "models" / "hsa_premirna_rf_extended_tier2_v6_calibrated.pkl"


@pytest.fixture
def mature_model_path():
    """Path to the mature XGBoost ranker model."""
    from pathlib import Path

    return Path(__file__).parent.parent / "models" / "hsa_mature_xgbrank_len18_26_v4.pkl"


# ==================== BAM Fixtures (Stage 13.5) ====================

import pysam


@pytest.fixture(scope="module")
def test_bam_path(tmp_path_factory):
    """Create a minimal sorted/indexed BAM file for confirm_mature tests.
    Uses programmatic AlignedSegment construction to avoid SAM-parsing issues
    with certain pysam/samtools versions.
    """
    tmp = tmp_path_factory.mktemp("bam_fixture")
    genome_fa = tmp / "genome.fa"
    genome_fa.write_text(">chr1\n" + "N" * 10000 + "\n")

    bam_path = tmp / "test.aln.bam"
    header = {
        "HD": {"VN": "1.0", "SO": "coordinate"},
        "SQ": [{"SN": "chr1", "LN": 10000}],
    }
    with pysam.AlignmentFile(str(bam_path), "wb", header=header) as out:
        # read1: 20bp, 0-based start=100, end=120, flag=99 (paired, proper pair)
        seg1 = pysam.AlignedSegment()
        seg1.query_name = "read1"
        seg1.query_sequence = "ATCGATCGATCGATCGATCG"
        seg1.query_qualities = [30] * 20
        seg1.flag = 99
        seg1.reference_id = 0
        seg1.reference_start = 100
        seg1.mapping_quality = 60
        seg1.cigar = ((0, 20),)
        seg1.next_reference_id = 0
        seg1.next_reference_start = 121
        seg1.template_length = 43
        out.write(seg1)

        # read2: 20bp, 0-based start=109, end=129, flag=147 (mate reverse)
        seg2 = pysam.AlignedSegment()
        seg2.query_name = "read2"
        seg2.query_sequence = "GCTAGCTAGCTAGCTAGTAC"
        seg2.query_qualities = [30] * 20
        seg2.flag = 147
        seg2.reference_id = 0
        seg2.reference_start = 109
        seg2.mapping_quality = 60
        seg2.cigar = ((0, 20),)
        seg2.next_reference_id = 0
        seg2.next_reference_start = 100
        seg2.template_length = -31
        out.write(seg2)

    sorted_bam = tmp / "test.sorted.bam"
    pysam.sort("-o", str(sorted_bam), str(bam_path))
    pysam.index(str(sorted_bam))
    return str(sorted_bam)
