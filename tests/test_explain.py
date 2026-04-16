"""Tests for --explain mode across all handlers.

Verify that --explain adds explanations (↳ lines) and doesn't break anything.
"""

from conftest import fixture_path, run_handler


EXPLAIN_OPTS = {"head": 5, "explain": True}
NORMAL_OPTS = {"head": 5, "explain": False}


class TestExplainVcf:
    """VCF --explain adds Ts/Tv and FILTER explanations."""

    def setup_method(self):
        from peek_bio.formats.vcf import peek_vcf
        self.output = run_handler(peek_vcf, fixture_path("test_simple.vcf"), opts=EXPLAIN_OPTS)
        self.normal = run_handler(peek_vcf, fixture_path("test_simple.vcf"), opts=NORMAL_OPTS)

    def test_has_tstv_explanation(self):
        assert "Transition/transversion ratio" in self.output

    def test_has_filter_explanation(self):
        assert "quality filters" in self.output

    def test_normal_no_explanation(self):
        assert "Transition/transversion ratio" not in self.normal

    def test_data_still_present(self):
        assert "7 variants" in self.output
        assert "4.00" in self.output


class TestExplainFastq:
    """FASTQ --explain adds quality and GC explanations."""

    def setup_method(self):
        from peek_bio.formats.fastq import peek_fastq
        self.output = run_handler(peek_fastq, fixture_path("test_4reads.fq"), opts=EXPLAIN_OPTS)

    def test_has_quality_explanation(self):
        assert "Phred quality score" in self.output

    def test_has_gc_explanation(self):
        assert "G or C" in self.output

    def test_has_read_length_explanation(self):
        assert "base pairs" in self.output


class TestExplainFasta:
    """FASTA --explain adds GC explanation."""

    def setup_method(self):
        from peek_bio.formats.fasta import peek_fasta
        self.output = run_handler(peek_fasta, fixture_path("test_3seq.fa"), opts=EXPLAIN_OPTS)

    def test_has_gc_explanation(self):
        assert "G+C bases" in self.output


class TestExplainBed:
    """BED --explain adds width explanation."""

    def setup_method(self):
        from peek_bio.formats.bed import peek_bed
        self.output = run_handler(peek_bed, fixture_path("test_simple.bed"), opts=EXPLAIN_OPTS)

    def test_has_width_explanation(self):
        assert "end - start" in self.output


class TestExplainGtf:
    """GTF --explain adds feature type explanation."""

    def setup_method(self):
        from peek_bio.formats.gtf import peek_gtf
        self.output = run_handler(peek_gtf, fixture_path("test_simple.gtf"), opts=EXPLAIN_OPTS)

    def test_has_feature_explanation(self):
        assert "Feature types" in self.output


class TestExplainOff:
    """Without --explain, no explanation lines appear."""

    def setup_method(self):
        from peek_bio.formats.vcf import peek_vcf
        self.output = run_handler(peek_vcf, fixture_path("test_simple.vcf"), opts=NORMAL_OPTS)

    def test_no_arrows(self):
        # No ↳ prefix lines
        for line in self.output.splitlines():
            assert not line.strip().startswith("↳"), f"Unexpected explanation: {line}"
