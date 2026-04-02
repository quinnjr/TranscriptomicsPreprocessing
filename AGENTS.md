# AGENTS.md — TranscriptomicsPreprocessing

## Project Overview

PluMA plugin for RNA-seq data preprocessing: normalization (TPM, FPKM, VST, log2) and two-group differential expression analysis (Welch's t-test + BH FDR). Outputs normalized matrices and DE results for multi-omics integration pipelines.

## Architecture

Single-module plugin following the PluMA plugin contract:

- `TranscriptomicsPreprocessing.py` — the entire plugin: class `TranscriptomicsPreprocessing` with `input()` / `run()` / `output()` lifecycle methods and private `_snake_case` helpers.
- `test_transcriptomics_preprocessing.py` — pytest suite with synthetic negative-binomial count data.
- `scripts/release.py` — semver tagging and optional GitHub release via `gh`.

There is no package structure, no `__init__.py`, no CLI entry point. The class is instantiated by PluMA's plugin loader.

## Conventions

- **Language:** Python 3. Uses `from __future__ import annotations`, `Literal`, and `X | Y` union syntax.
- **Naming:** Class name matches the filename exactly (`TranscriptomicsPreprocessing`). Private methods use `_snake_case`.
- **Types:** `NormalizationMethod = Literal["tpm", "fpkm", "vst", "log2"]`. Instance attributes are typed in `__init__`.
- **Docstrings:** Google-style with `Args:` / `Returns:` sections on all public and private methods.
- **Dependencies:** Pinned minimum versions in `requirements.txt`. No build system or packaging manifest.
- **No MuPDF.** Use Micropdf if PDF handling is ever needed.

## Testing

- **Framework:** pytest (config in `pytest.ini`).
- **Run tests:** `pip install -r requirements-test.txt && pytest`
- **Test deps:** `pytest>=7.4.0`, `pytest-cov>=4.1.0` (via `requirements-test.txt`).
- **Markers:** `slow` for expensive tests (`-m "not slow"` to skip).
- **Pattern:** Fixtures generate synthetic data (`np.random.negative_binomial`); test classes are `Test*`, functions are `test_*`.

## Parameter File Format

The plugin reads a whitespace-delimited key-value file (one pair per line, `#` comments ignored). Keys: `counts`, `metadata`, `gene_lengths`, `normalization`, `min_counts`, `min_samples`.

## Known TODOs in Codebase

- TPM / FPKM normalization implementations are functional but marked for further refinement.
- VST is a simplified geometric-mean approximation; full DESeq2 VST via `rpy2` or `pyDESeq2` is planned.
- DE analysis uses Welch's t-test; a DESeq2-style negative-binomial GLM is a future goal.
- `rpy2` is listed as an optional dependency in `requirements.txt` (commented out) for eventual R interop.

## Release

```
python scripts/release.py patch|minor|major
```

Expects a clean git working tree. Tags with `vX.Y.Z`, optionally pushes and creates a GitHub release.

## Attribution

Author: Joseph R. Quinn <quinn.josephr@protonmail.com>
License: MIT
