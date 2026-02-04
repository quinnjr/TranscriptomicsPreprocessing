"""
Unit tests for TranscriptomicsPreprocessing PluMA Plugin.

Author: Joseph R. Quinn <quinn.josephr@protonmail.com>
"""

import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from TranscriptomicsPreprocessing import TranscriptomicsPreprocessing


@pytest.fixture
def sample_counts() -> pd.DataFrame:
    """Create sample RNA-seq count matrix."""
    np.random.seed(42)
    n_genes = 100
    n_samples = 10
    
    # Generate realistic count data (negative binomial-like)
    counts = np.random.negative_binomial(n=5, p=0.1, size=(n_genes, n_samples))
    
    gene_names = [f"GENE_{i:04d}" for i in range(n_genes)]
    sample_names = [f"Sample_{i}" for i in range(n_samples)]
    
    return pd.DataFrame(counts, index=gene_names, columns=sample_names)


@pytest.fixture
def sample_metadata() -> pd.DataFrame:
    """Create sample metadata with group labels."""
    samples = [f"Sample_{i}" for i in range(10)]
    groups = ["control"] * 5 + ["disease"] * 5
    
    return pd.DataFrame({"group": groups}, index=samples)


@pytest.fixture
def sample_gene_lengths() -> pd.DataFrame:
    """Create sample gene lengths for TPM/FPKM normalization."""
    gene_names = [f"GENE_{i:04d}" for i in range(100)]
    lengths = np.random.randint(500, 5000, size=100)
    
    return pd.DataFrame({"length": lengths}, index=gene_names)


@pytest.fixture
def temp_dir():
    """Create temporary directory for test files."""
    with tempfile.TemporaryDirectory() as tmpdir:
        yield Path(tmpdir)


@pytest.fixture
def plugin_with_data(temp_dir, sample_counts, sample_metadata, sample_gene_lengths):
    """Create plugin instance with loaded test data."""
    # Write test files
    counts_path = temp_dir / "counts.csv"
    metadata_path = temp_dir / "metadata.csv"
    lengths_path = temp_dir / "gene_lengths.csv"
    
    sample_counts.to_csv(counts_path)
    sample_metadata.to_csv(metadata_path)
    sample_gene_lengths.to_csv(lengths_path)
    
    # Write parameter file
    param_path = temp_dir / "params.txt"
    param_path.write_text(f"""counts\t{counts_path}
metadata\t{metadata_path}
gene_lengths\t{lengths_path}
normalization\tlog2
min_counts\t5
min_samples\t2
""")
    
    # Initialize plugin
    plugin = TranscriptomicsPreprocessing()
    plugin.input(str(param_path))
    
    return plugin


class TestTranscriptomicsPreprocessingInit:
    """Tests for plugin initialization."""
    
    def test_default_parameters(self):
        """Test default parameter values."""
        plugin = TranscriptomicsPreprocessing()
        
        assert plugin.normalization_method == "vst"
        assert plugin.min_counts == 10
        assert plugin.min_samples == 2
        assert plugin.counts is None
        assert plugin.metadata is None
    
    def test_load_counts(self, temp_dir, sample_counts):
        """Test loading count matrix."""
        counts_path = temp_dir / "counts.csv"
        sample_counts.to_csv(counts_path)
        
        param_path = temp_dir / "params.txt"
        param_path.write_text(f"counts\t{counts_path}\n")
        
        plugin = TranscriptomicsPreprocessing()
        plugin.input(str(param_path))
        
        assert plugin.counts is not None
        assert plugin.counts.shape == sample_counts.shape
    
    def test_load_metadata(self, temp_dir, sample_metadata):
        """Test loading sample metadata."""
        metadata_path = temp_dir / "metadata.csv"
        sample_metadata.to_csv(metadata_path)
        
        param_path = temp_dir / "params.txt"
        param_path.write_text(f"metadata\t{metadata_path}\n")
        
        plugin = TranscriptomicsPreprocessing()
        plugin.input(str(param_path))
        
        assert plugin.metadata is not None
        assert "group" in plugin.metadata.columns
    
    def test_parse_parameters(self, temp_dir):
        """Test parsing custom parameters."""
        param_path = temp_dir / "params.txt"
        param_path.write_text("""normalization\ttpm
min_counts\t20
min_samples\t5
""")
        
        plugin = TranscriptomicsPreprocessing()
        plugin.input(str(param_path))
        
        assert plugin.normalization_method == "tpm"
        assert plugin.min_counts == 20
        assert plugin.min_samples == 5


class TestFilterLowExpression:
    """Tests for low expression filtering."""
    
    def test_filter_by_counts(self, plugin_with_data):
        """Test filtering genes by minimum counts."""
        plugin = plugin_with_data
        
        filtered = plugin._filter_low_expression(plugin.counts)
        
        # All remaining genes should have total counts >= min_counts
        assert (filtered.sum(axis=1) >= plugin.min_counts).all()
    
    def test_filter_by_samples(self, plugin_with_data):
        """Test filtering genes by minimum samples."""
        plugin = plugin_with_data
        
        filtered = plugin._filter_low_expression(plugin.counts)
        
        # All remaining genes should be expressed in >= min_samples
        samples_expressed = (filtered > 0).sum(axis=1)
        assert (samples_expressed >= plugin.min_samples).all()
    
    def test_filter_reduces_genes(self, plugin_with_data):
        """Test that filtering removes some genes."""
        plugin = plugin_with_data
        
        original_genes = len(plugin.counts)
        filtered = plugin._filter_low_expression(plugin.counts)
        
        # Should have fewer or equal genes after filtering
        assert len(filtered) <= original_genes


class TestNormalization:
    """Tests for normalization methods."""
    
    def test_log2_normalization(self, plugin_with_data):
        """Test log2(counts + 1) normalization."""
        plugin = plugin_with_data
        plugin.normalization_method = "log2"
        
        normalized = plugin._normalize_log2(plugin.counts)
        
        # Check shape preserved
        assert normalized.shape == plugin.counts.shape
        
        # Check values are log-transformed
        expected = np.log2(plugin.counts + 1)
        np.testing.assert_array_almost_equal(normalized.values, expected.values)
    
    def test_vst_normalization(self, plugin_with_data):
        """Test VST normalization."""
        plugin = plugin_with_data
        plugin.normalization_method = "vst"
        
        normalized = plugin._normalize_vst(plugin.counts)
        
        # Check shape preserved
        assert normalized.shape == plugin.counts.shape
        
        # Check no NaN or inf values
        assert not normalized.isna().any().any()
        assert not np.isinf(normalized.values).any()
    
    def test_tpm_requires_lengths(self, plugin_with_data):
        """Test that TPM requires gene lengths."""
        plugin = plugin_with_data
        plugin.gene_lengths = None
        
        with pytest.raises(ValueError, match="Gene lengths required"):
            plugin._normalize_tpm(plugin.counts)
    
    def test_tpm_normalization(self, plugin_with_data):
        """Test TPM normalization with gene lengths."""
        plugin = plugin_with_data
        
        normalized = plugin._normalize_tpm(plugin.counts)
        
        # TPM should sum to ~1e6 per sample
        col_sums = normalized.sum(axis=0)
        np.testing.assert_array_almost_equal(col_sums.values, np.ones(len(col_sums)) * 1e6, decimal=0)
    
    def test_fpkm_normalization(self, plugin_with_data):
        """Test FPKM normalization."""
        plugin = plugin_with_data
        
        normalized = plugin._normalize_fpkm(plugin.counts)
        
        # Check shape preserved
        assert normalized.shape == plugin.counts.shape
        
        # Check no negative values
        assert (normalized >= 0).all().all()


class TestDifferentialExpression:
    """Tests for differential expression analysis."""
    
    def test_de_requires_two_groups(self, plugin_with_data):
        """Test that DE requires exactly 2 groups."""
        plugin = plugin_with_data
        
        # Modify metadata to have 3 groups
        plugin.metadata["group"] = ["A", "A", "A", "B", "B", "B", "C", "C", "C", "C"]
        
        with pytest.raises(ValueError, match="exactly 2 groups"):
            plugin._differential_expression(plugin.counts, plugin.metadata["group"])
    
    def test_de_returns_expected_columns(self, plugin_with_data):
        """Test DE results have expected columns."""
        plugin = plugin_with_data
        
        results = plugin._differential_expression(plugin.counts, plugin.metadata["group"])
        
        expected_columns = ["gene", "log2FoldChange", "pvalue", "padj", "baseMean"]
        for col in expected_columns:
            assert col in results.columns
    
    def test_de_pvalues_valid(self, plugin_with_data):
        """Test that p-values are between 0 and 1."""
        plugin = plugin_with_data
        
        results = plugin._differential_expression(plugin.counts, plugin.metadata["group"])
        
        assert (results["pvalue"] >= 0).all()
        assert (results["pvalue"] <= 1).all()
        assert (results["padj"] >= 0).all()
        assert (results["padj"] <= 1).all()


class TestRunPipeline:
    """Tests for full pipeline execution."""
    
    def test_run_completes(self, plugin_with_data):
        """Test that run() completes without error."""
        plugin = plugin_with_data
        
        plugin.run()
        
        assert plugin.normalized is not None
    
    def test_run_with_de(self, plugin_with_data):
        """Test run with differential expression."""
        plugin = plugin_with_data
        
        plugin.run()
        
        assert plugin.de_results is not None
        assert len(plugin.de_results) > 0


class TestOutput:
    """Tests for output generation."""
    
    def test_output_creates_files(self, plugin_with_data, temp_dir):
        """Test that output creates expected files."""
        plugin = plugin_with_data
        plugin.run()
        
        output_path = temp_dir / "output"
        plugin.output(str(output_path))
        
        # Check files exist
        assert output_path.with_suffix(".normalized.csv").exists()
        assert output_path.with_suffix(".summary.txt").exists()
    
    def test_output_de_results(self, plugin_with_data, temp_dir):
        """Test that DE results are written."""
        plugin = plugin_with_data
        plugin.run()
        
        output_path = temp_dir / "output"
        plugin.output(str(output_path))
        
        assert output_path.with_suffix(".de_results.csv").exists()


if __name__ == "__main__":
    pytest.main([__file__, "-v"])
