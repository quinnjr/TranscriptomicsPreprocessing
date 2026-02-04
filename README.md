# TranscriptomicsPreprocessing

A PluMA plugin for RNA-seq data normalization and differential expression analysis, designed for multi-omics integration pipelines.

## Overview

This plugin prepares transcriptomics data for multi-omics integration by:

1. Loading RNA-seq count matrices
2. Applying normalization (TPM, FPKM, or DESeq2 VST)
3. Performing differential expression analysis
4. Outputting normalized matrices compatible with integration plugins

## Installation

```bash
# Clone the repository
git clone https://github.com/quinnjr/TranscriptomicsPreprocessing.git

# Install dependencies
pip install -r requirements.txt
```

## Dependencies

- numpy
- pandas
- scipy
- statsmodels

## Usage

### Parameters

| Parameter | Description | Default |
|-----------|-------------|---------|
| `counts` | Path to raw count matrix (genes x samples) | Required |
| `metadata` | Path to sample metadata CSV with group labels | Required |
| `gene_lengths` | Path to gene length file (for TPM/FPKM) | Optional |
| `normalization` | Normalization method: `tpm`, `fpkm`, `vst`, `log2` | `log2` |
| `min_counts` | Minimum total counts to retain a gene | `10` |
| `min_samples` | Minimum samples with counts > 0 | `2` |

### Example Parameter File

```
counts          data/raw_counts.csv
metadata        data/sample_metadata.csv
gene_lengths    data/gene_lengths.csv
normalization   vst
min_counts      10
min_samples     3
```

### Outputs

- Normalized expression matrix (genes x samples)
- Differential expression results (if groups provided)
- Feature statistics summary

## Methods

### Normalization Methods

- **TPM (Transcripts Per Million)**: Length-normalized, comparable across samples
- **FPKM (Fragments Per Kilobase Million)**: Length and depth normalized
- **VST (Variance Stabilizing Transformation)**: DESeq2-style normalization
- **Log2**: Simple log2(count + 1) transformation

### Differential Expression

Uses a negative binomial model with Benjamini-Hochberg FDR correction for multiple testing.

## References

### Normalization Methods

1. **Wagner GP, Kin K, Lynch VJ** (2012). Measurement of mRNA abundance using RNA-seq data: RPKM measure is inconsistent among samples. *Theory in Biosciences*, 131(4):281-5. [doi:10.1007/s12064-012-0162-3](https://doi.org/10.1007/s12064-012-0162-3)
   - *TPM normalization methodology*

2. **Mortazavi A, Williams BA, McCue K, Schaeffer L, Wold B** (2008). Mapping and quantifying mammalian transcriptomes by RNA-Seq. *Nature Methods*, 5(7):621-8. [doi:10.1038/nmeth.1226](https://doi.org/10.1038/nmeth.1226)
   - *FPKM/RPKM normalization*

3. **Love MI, Huber W, Anders S** (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology*, 15(12):550. [doi:10.1186/s13059-014-0550-8](https://doi.org/10.1186/s13059-014-0550-8)
   - *VST normalization and differential expression*

4. **Anders S, Huber W** (2010). Differential expression analysis for sequence count data. *Genome Biology*, 11(10):R106. [doi:10.1186/gb-2010-11-10-r106](https://doi.org/10.1186/gb-2010-11-10-r106)
   - *DESeq methodology*

### Best Practices

5. **Conesa A, et al.** (2016). A survey of best practices for RNA-seq data analysis. *Genome Biology*, 17:13. [doi:10.1186/s13059-016-0881-8](https://doi.org/10.1186/s13059-016-0881-8)
   - *RNA-seq analysis guidelines*

## License

MIT License

## Author

Joseph R. Quinn <quinn.josephr@protonmail.com>
