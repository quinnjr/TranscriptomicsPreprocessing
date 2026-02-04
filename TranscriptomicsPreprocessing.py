"""
TranscriptomicsPreprocessing PluMA Plugin

RNA-seq data normalization and differential expression analysis plugin
for PluMA pipeline integration with metagenomics data.

This plugin prepares transcriptomics data for multi-omics integration by:
1. Loading RNA-seq count matrices
2. Applying normalization (TPM, FPKM, or DESeq2 VST)
3. Performing differential expression analysis
4. Outputting normalized matrices compatible with integration plugins

Author: Joseph R. Quinn <quinn.josephr@protonmail.com>
License: MIT

References:
    Normalization Methods:
    - Wagner GP, Kin K, Lynch VJ (2012). Measurement of mRNA abundance using 
      RNA-seq data: RPKM measure is inconsistent among samples. Theory Biosci. 
      131(4):281-5. doi:10.1007/s12064-012-0162-3 [TPM normalization]
    
    - Mortazavi A, Williams BA, McCue K, Schaeffer L, Wold B (2008). Mapping 
      and quantifying mammalian transcriptomes by RNA-Seq. Nat Methods. 
      5(7):621-8. doi:10.1038/nmeth.1226 [FPKM/RPKM normalization]
    
    - Love MI, Huber W, Anders S (2014). Moderated estimation of fold change 
      and dispersion for RNA-seq data with DESeq2. Genome Biol. 15(12):550. 
      doi:10.1186/s13059-014-0550-8 [VST normalization, differential expression]
    
    - Anders S, Huber W (2010). Differential expression analysis for sequence 
      count data. Genome Biol. 11(10):R106. doi:10.1186/gb-2010-11-10-r106 
      [DESeq methodology]
    
    Quality Control:
    - Conesa A, et al. (2016). A survey of best practices for RNA-seq data 
      analysis. Genome Biol. 17:13. doi:10.1186/s13059-016-0881-8
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Literal

import numpy as np
import pandas as pd


NormalizationMethod = Literal["tpm", "fpkm", "vst", "log2"]


class TranscriptomicsPreprocessing:
    """
    PluMA plugin for transcriptomics data preprocessing.
    
    Normalizes RNA-seq count data and performs differential expression
    analysis to prepare transcriptomics features for multi-omics integration.
    
    Parameters (via input file):
        counts: Path to raw count matrix (genes x samples)
        metadata: Path to sample metadata CSV with group labels
        gene_lengths: Path to gene length file (for TPM/FPKM normalization)
        normalization: Normalization method ("tpm", "fpkm", "vst", "log2")
        min_counts: Minimum total counts to retain a gene (default: 10)
        min_samples: Minimum samples with counts > 0 (default: 2)
    
    Outputs:
        - Normalized expression matrix (genes x samples)
        - Differential expression results (if groups provided)
        - Feature statistics summary
    """
    
    def __init__(self) -> None:
        """Initialize plugin state."""
        self.parameters: dict[str, str] = {}
        self.counts: pd.DataFrame | None = None
        self.metadata: pd.DataFrame | None = None
        self.gene_lengths: pd.Series | None = None
        self.normalized: pd.DataFrame | None = None
        self.de_results: pd.DataFrame | None = None
        
        # Default parameters
        self.normalization_method: NormalizationMethod = "vst"
        self.min_counts: int = 10
        self.min_samples: int = 2
    
    def input(self, filename: str) -> None:
        """
        Load input data and configuration parameters.
        
        Args:
            filename: Path to parameter file with key-value pairs
        """
        param_path = Path(filename)
        
        # Parse parameter file
        with param_path.open() as f:
            for line in f:
                line = line.strip()
                if line and not line.startswith("#"):
                    parts = line.split(maxsplit=1)
                    if len(parts) == 2:
                        self.parameters[parts[0]] = parts[1]
        
        # Load count matrix
        if "counts" in self.parameters:
            self.counts = self._load_count_matrix(self.parameters["counts"])
        
        # Load sample metadata
        if "metadata" in self.parameters:
            self.metadata = pd.read_csv(self.parameters["metadata"], index_col=0)
        
        # Load gene lengths (optional, for TPM/FPKM)
        if "gene_lengths" in self.parameters:
            lengths_df = pd.read_csv(self.parameters["gene_lengths"], index_col=0)
            self.gene_lengths = lengths_df.iloc[:, 0]
        
        # Parse optional parameters
        if "normalization" in self.parameters:
            self.normalization_method = self.parameters["normalization"].lower()  # type: ignore
        
        if "min_counts" in self.parameters:
            self.min_counts = int(self.parameters["min_counts"])
        
        if "min_samples" in self.parameters:
            self.min_samples = int(self.parameters["min_samples"])
    
    def run(self) -> None:
        """
        Execute transcriptomics preprocessing pipeline.
        
        Steps:
        1. Filter low-expression genes
        2. Apply normalization
        3. Perform differential expression (if metadata with groups provided)
        """
        if self.counts is None:
            raise ValueError("Count matrix not loaded. Check 'counts' parameter.")
        
        # Step 1: Filter low-expression genes
        filtered_counts = self._filter_low_expression(self.counts)
        
        # Step 2: Normalize
        self.normalized = self._normalize(filtered_counts)
        
        # Step 3: Differential expression (if groups available)
        if self.metadata is not None and "group" in self.metadata.columns:
            self.de_results = self._differential_expression(
                filtered_counts, 
                self.metadata["group"]
            )
    
    def output(self, filename: str) -> None:
        """
        Write results to output files.
        
        Args:
            filename: Base path for output files
        """
        output_path = Path(filename)
        output_path.parent.mkdir(parents=True, exist_ok=True)
        
        # Write normalized expression matrix
        if self.normalized is not None:
            normalized_path = output_path.with_suffix(".normalized.csv")
            self.normalized.to_csv(normalized_path)
        
        # Write differential expression results
        if self.de_results is not None:
            de_path = output_path.with_suffix(".de_results.csv")
            self.de_results.to_csv(de_path)
        
        # Write summary statistics
        self._write_summary(output_path.with_suffix(".summary.txt"))
    
    def _load_count_matrix(self, filepath: str) -> pd.DataFrame:
        """
        Load RNA-seq count matrix from file.
        
        Args:
            filepath: Path to count matrix (CSV or TSV)
            
        Returns:
            DataFrame with genes as rows, samples as columns
        """
        path = Path(filepath)
        
        if path.suffix == ".tsv":
            df = pd.read_csv(path, sep="\t", index_col=0)
        else:
            df = pd.read_csv(path, index_col=0)
        
        return df
    
    def _filter_low_expression(self, counts: pd.DataFrame) -> pd.DataFrame:
        """
        Filter out genes with low expression.
        
        Args:
            counts: Raw count matrix
            
        Returns:
            Filtered count matrix
        """
        # Filter by minimum total counts
        total_counts = counts.sum(axis=1)
        mask_counts = total_counts >= self.min_counts
        
        # Filter by minimum samples with expression
        samples_expressed = (counts > 0).sum(axis=1)
        mask_samples = samples_expressed >= self.min_samples
        
        # Apply both filters
        mask = mask_counts & mask_samples
        
        return counts.loc[mask]
    
    def _normalize(self, counts: pd.DataFrame) -> pd.DataFrame:
        """
        Apply normalization to count matrix.
        
        Args:
            counts: Filtered count matrix
            
        Returns:
            Normalized expression matrix
        """
        if self.normalization_method == "tpm":
            return self._normalize_tpm(counts)
        elif self.normalization_method == "fpkm":
            return self._normalize_fpkm(counts)
        elif self.normalization_method == "vst":
            return self._normalize_vst(counts)
        elif self.normalization_method == "log2":
            return self._normalize_log2(counts)
        else:
            raise ValueError(f"Unknown normalization: {self.normalization_method}")
    
    def _normalize_tpm(self, counts: pd.DataFrame) -> pd.DataFrame:
        """
        Transcripts Per Million normalization.
        
        Args:
            counts: Raw count matrix
            
        Returns:
            TPM-normalized matrix
        """
        # TODO: Implement TPM normalization
        # TPM = (reads / gene_length) / sum(reads / gene_length) * 1e6
        
        if self.gene_lengths is None:
            raise ValueError("Gene lengths required for TPM normalization")
        
        # Align gene lengths with count matrix
        common_genes = counts.index.intersection(self.gene_lengths.index)
        counts_aligned = counts.loc[common_genes]
        lengths_aligned = self.gene_lengths.loc[common_genes]
        
        # Calculate reads per kilobase
        rpk = counts_aligned.div(lengths_aligned / 1000, axis=0)
        
        # Scale to TPM
        tpm = rpk.div(rpk.sum(axis=0), axis=1) * 1e6
        
        return tpm
    
    def _normalize_fpkm(self, counts: pd.DataFrame) -> pd.DataFrame:
        """
        Fragments Per Kilobase per Million normalization.
        
        Args:
            counts: Raw count matrix
            
        Returns:
            FPKM-normalized matrix
        """
        # TODO: Implement FPKM normalization
        # FPKM = (reads * 1e9) / (gene_length * total_reads)
        
        if self.gene_lengths is None:
            raise ValueError("Gene lengths required for FPKM normalization")
        
        common_genes = counts.index.intersection(self.gene_lengths.index)
        counts_aligned = counts.loc[common_genes]
        lengths_aligned = self.gene_lengths.loc[common_genes]
        
        # Total reads per sample
        total_reads = counts_aligned.sum(axis=0)
        
        # Calculate FPKM
        fpkm = counts_aligned.mul(1e9).div(lengths_aligned, axis=0).div(total_reads, axis=1)
        
        return fpkm
    
    def _normalize_vst(self, counts: pd.DataFrame) -> pd.DataFrame:
        """
        Variance Stabilizing Transformation (DESeq2-style).
        
        Args:
            counts: Raw count matrix
            
        Returns:
            VST-normalized matrix
        """
        # TODO: Implement full VST or call DESeq2 via rpy2
        # Simplified version using log2(counts + 1) for now
        
        # Placeholder: Use simplified VST approximation
        # Full implementation would use DESeq2's VST via rpy2
        
        # Calculate size factors (geometric mean normalization)
        log_counts = np.log(counts + 1)
        log_geo_means = log_counts.mean(axis=1)
        
        # Filter genes with valid geometric means
        valid_genes = np.isfinite(log_geo_means) & (log_geo_means > 0)
        
        size_factors = np.exp(
            (log_counts.loc[valid_genes] - log_geo_means.loc[valid_genes].values[:, np.newaxis])
            .median(axis=0)
        )
        
        # Normalize and apply variance stabilization
        normalized = counts.div(size_factors, axis=1)
        vst = np.log2(normalized + 1)
        
        return vst
    
    def _normalize_log2(self, counts: pd.DataFrame) -> pd.DataFrame:
        """
        Simple log2(counts + 1) normalization.
        
        Args:
            counts: Raw count matrix
            
        Returns:
            Log2-transformed matrix
        """
        return np.log2(counts + 1)
    
    def _differential_expression(
        self, 
        counts: pd.DataFrame, 
        groups: pd.Series
    ) -> pd.DataFrame:
        """
        Perform differential expression analysis.
        
        Args:
            counts: Count matrix
            groups: Sample group labels
            
        Returns:
            DataFrame with DE statistics (log2FC, p-value, adjusted p-value)
        """
        # TODO: Implement full DE analysis (DESeq2-style or use pyDESeq2)
        # Placeholder implementation using simple fold change
        
        from scipy import stats
        
        unique_groups = groups.unique()
        if len(unique_groups) != 2:
            raise ValueError("DE analysis requires exactly 2 groups")
        
        group1, group2 = unique_groups
        
        # Get samples for each group
        samples_g1 = groups[groups == group1].index
        samples_g2 = groups[groups == group2].index
        
        # Align samples with counts
        samples_g1 = samples_g1.intersection(counts.columns)
        samples_g2 = samples_g2.intersection(counts.columns)
        
        # Calculate mean expression per group
        mean_g1 = counts[samples_g1].mean(axis=1)
        mean_g2 = counts[samples_g2].mean(axis=1)
        
        # Calculate log2 fold change
        log2fc = np.log2((mean_g2 + 1) / (mean_g1 + 1))
        
        # Calculate p-values (t-test, simplified)
        pvalues = []
        for gene in counts.index:
            _, pval = stats.ttest_ind(
                counts.loc[gene, samples_g1],
                counts.loc[gene, samples_g2],
                equal_var=False
            )
            pvalues.append(pval)
        
        pvalues = np.array(pvalues)
        
        # Multiple testing correction (Benjamini-Hochberg)
        from statsmodels.stats.multitest import multipletests
        _, padj, _, _ = multipletests(pvalues, method="fdr_bh")
        
        # Compile results
        de_results = pd.DataFrame({
            "gene": counts.index,
            "log2FoldChange": log2fc.values,
            "pvalue": pvalues,
            "padj": padj,
            "baseMean": counts.mean(axis=1).values
        })
        
        de_results = de_results.sort_values("pvalue")
        
        return de_results
    
    def _write_summary(self, filepath: Path) -> None:
        """
        Write preprocessing summary statistics.
        
        Args:
            filepath: Path for summary file
        """
        with filepath.open("w") as f:
            f.write("TranscriptomicsPreprocessing Summary\n")
            f.write("=" * 40 + "\n\n")
            
            if self.counts is not None:
                f.write(f"Input genes: {self.counts.shape[0]}\n")
                f.write(f"Input samples: {self.counts.shape[1]}\n")
            
            if self.normalized is not None:
                f.write(f"Output genes (after filtering): {self.normalized.shape[0]}\n")
                f.write(f"Normalization method: {self.normalization_method}\n")
            
            if self.de_results is not None:
                sig_genes = (self.de_results["padj"] < 0.05).sum()
                f.write(f"Significant DE genes (padj < 0.05): {sig_genes}\n")
            
            f.write(f"\nParameters:\n")
            f.write(f"  min_counts: {self.min_counts}\n")
            f.write(f"  min_samples: {self.min_samples}\n")
