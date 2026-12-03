import pytest
from mirpv_ng.confirm_mature import (
    BamReader,
    shannon_entropy,
    compute_confirmation_score,
    ReadRecord,
)


def test_shannon_entropy_uniform():
    fractions = [0.25, 0.25, 0.25, 0.25]
    score = shannon_entropy(fractions)
    assert abs(score - 1.0) < 0.01


def test_shannon_entropy_biased():
    fractions = [1.0, 0.0, 0.0, 0.0]
    score = shannon_entropy(fractions)
    assert score < 0.1


def test_shannon_entropy_empty():
    fractions = []
    score = shannon_entropy(fractions)
    assert score == 0.0


def test_confirmation_score_confirmed():
    reads = [
        ReadRecord(
            query_name=f"r{i}",
            start=100 + i * 2,
            end=122 + i * 2,
            length=22,
            seq="ATCGATCGATCGATCGATCGAT",
            cigar="22M",
        )
        for i in range(100)
    ]
    score, depth, entropy, length, frac = compute_confirmation_score(
        reads, mature_len=22, region_start=100
    )
    assert score >= 0.6


def test_confirmation_score_unsupported():
    reads = []
    score, depth, entropy, length, frac = compute_confirmation_score(
        reads, mature_len=22
    )
    assert score < 0.3


def test_bam_reader_loads_reads(test_bam_path):
    genome_fa = str(
        pytest.importorskip("pathlib").Path(test_bam_path).parent / "genome.fa"
    )
    from pathlib import Path
    genome_fa = str(Path(test_bam_path).parent / "genome.fa")
    reader = BamReader(test_bam_path, genome_fa)
    reads = reader.fetch_region("chr1", 90, 130)
    assert isinstance(reads, list)
    reader.close()


def test_bam_reader_blocklist(tmp_path_factory):
    """Blocklisted reads are excluded from fetch results."""
    import pysam
    from pathlib import Path

    tmp = tmp_path_factory.mktemp("blocklist_test")
    genome_fa = tmp / "genome.fa"
    genome_fa.write_text(">chr1\n" + "N" * 10000 + "\n")

    # Build main BAM programmatically
    header = {
        "HD": {"VN": "1.0", "SO": "coordinate"},
        "SQ": [{"SN": "chr1", "LN": 10000}],
    }
    main_bam = tmp / "test.bam"
    with pysam.AlignmentFile(str(main_bam), "wb", header=header) as out:
        seg1 = pysam.AlignedSegment()
        seg1.query_name = "read1"
        seg1.query_sequence = "ATCGATCGATCGATCGATCG"
        seg1.query_qualities = [30] * 20
        seg1.flag = 0
        seg1.reference_id = 0
        seg1.reference_start = 100
        seg1.mapping_quality = 60
        seg1.cigar = ((0, 20),)
        out.write(seg1)

        seg2 = pysam.AlignedSegment()
        seg2.query_name = "read2"
        seg2.query_sequence = "GCTAGCTAGCTAGCTAGTAC"
        seg2.query_qualities = [30] * 20
        seg2.flag = 0
        seg2.reference_id = 0
        seg2.reference_start = 110
        seg2.mapping_quality = 60
        seg2.cigar = ((0, 20),)
        out.write(seg2)

    sorted_main = tmp / "test.sorted.bam"
    pysam.sort("-o", str(sorted_main), str(main_bam))
    pysam.index(str(sorted_main))

    # Build blocklist BAM programmatically
    bl_bam = tmp / "blocklist.bam"
    with pysam.AlignmentFile(str(bl_bam), "wb", header=header) as out:
        bl_seg = pysam.AlignedSegment()
        bl_seg.query_name = "read1"
        bl_seg.query_sequence = "ATCGATCGATCGATCGATCG"
        bl_seg.query_qualities = [30] * 20
        bl_seg.flag = 0
        bl_seg.reference_id = 0
        bl_seg.reference_start = 100
        bl_seg.mapping_quality = 60
        bl_seg.cigar = ((0, 20),)
        out.write(bl_seg)

    pysam.sort("-o", str(bl_bam), str(bl_bam))
    pysam.index(str(bl_bam))

    reader = BamReader(str(sorted_main), str(genome_fa), blocklist_bam=str(bl_bam))
    reads = reader.fetch_region("chr1", 90, 140)
    # read1 is blocklisted; only read2 should remain
    assert all(r.query_name != "read1" for r in reads)
    reader.close()


def test_compute_confirmation_score_components():
    """Score components are in [0,1] range and frac_21_24nt is correct."""
    reads = [
        ReadRecord(
            query_name=f"r{i}",
            start=100 + i,
            end=121 + i,
            length=21,
            seq="ATCGATCGATCGATCGATCGAT",
            cigar="21M",
        )
        for i in range(10)
    ]
    # Add some non-canonical lengths
    reads += [
        ReadRecord(
            query_name=f"r_extra{i}",
            start=200 + i,
            end=230 + i,
            length=30,
            seq="A" * 30,
            cigar="30M",
        )
        for i in range(10)
    ]
    score, depth, entropy, length, frac = compute_confirmation_score(
        reads, mature_len=22
    )
    assert 0.0 <= depth <= 1.0
    assert 0.0 <= entropy <= 1.0
    assert 0.0 <= length <= 1.0
    assert 0.0 <= score <= 1.0
    # 10 out of 20 reads are canonical 21-24nt
    assert abs(frac - 0.5) < 0.01