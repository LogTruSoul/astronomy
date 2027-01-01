# An Offset of 10,000 Days in the N2K Periastron Epochs: Radial Velocity Tests and Implications for Transit Predictions and Gaia Orbits

Hanxiao Zhang · v1.0 · 1 January 2027 · [Zenodo preprint](https://doi.org/10.5281/zenodo.25866773)

[English text](paper-en.md) · [English PDF](N2K_en.pdf) · [中文全文](paper-zh.md) · [中文 PDF](N2K_zh.pdf) · [BibTeX](citation.bib)

## Results

The periastron epochs in Table 4 of [Ment et al. (2018)](https://doi.org/10.3847/1538-3881/aae1f5) appear to use JD 2440000 as their origin. This interpretation fits 61 of the 62 signals better than the printed origin of JD 2450000. The comparisons with public data products refer to December 2026.

* [Review catalog](N2K_epoch_review.csv) · [Field definitions and caveats](ZENODO.md#interpreting-the-catalog). Proposed_JD is intentionally blank for HD 207832 b. HD 75898 c denotes stellar activity. Inspect both review_few_points entries separately.
* [Gaia orbital solutions](reproduction/results/gaia18.csv) · [55-work literature review](reproduction/literature_55.csv) · [Input sources](reproduction/inputs.csv)
* [Manuscript sources](sources/) · [Verification](reproduction/README.md) · [Extended analysis](reproduction/extended/README.md)

## Offline checks

From this directory with Python 3.12, NumPy and SciPy installed, run

    python sources/crosscheck.py --manifest
    python reproduction/check.py

The two archives are already extracted here. The checks verify the stored results and refit the along-scan models. See the extended analysis for the original inputs and additional numerical work.

The HTML and Markdown editions are reading copies prepared from the archived sources. The PDFs, review CSV and contents of both archives preserve the published files. [Original deposit guide, attribution and reuse](ZENODO.md).
