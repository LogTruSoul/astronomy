# An Offset of 10,000 Days in the N2K Periastron Epochs: Radial Velocity Tests and Implications for Transit Predictions and Gaia Orbits

Hanxiao Zhang · zhanghanxiao@westlake.edu.cn

English preprint and Chinese edition, version 1.0. The archive comparisons refer to December 2026. Cite the preprint using its record DOI and cite the original data products when reusing their measurements.

## Files

| File | Contents |
| --- | --- |
| N2K_en.pdf | English preprint |
| N2K_zh.pdf | Chinese edition |
| N2K_epoch_review.csv | Review of all 62 signals in Ment et al. (2018), Table 4 |
| N2K_sources.zip | LaTeX for both editions, figures, AASTeX class, Chinese Markdown and source checks |
| N2K_reproduction.zip | Python analyses, derived tables, Gaia measurements, marginal samples and input references |
| README.md | File guide, data provenance and reuse notes |

## Interpreting the catalog

Table4_line points to the line in the journal machine-readable table, counting the header. T0_printed is the printed number of days. A_literal_JD adds 2,450,000 days and B_trial_JD adds 2,440,000 days. P_d is the period in days and e is the eccentricity. Abs_phase_cycles is the shortest separation modulo one orbit. Profile_RMS_A_ms and Profile_RMS_B_ms are in m/s. Delete_one_B_wins counts individual omissions that favor the trial. See Table 7 for Action and the text for the downstream match flags.

Proposed_JD is a candidate interpretation. It is deliberately blank for **HD 207832 b**. Its figure-based epoch is diagnostic only. Inspect both review_few_points rows individually. For circular solutions keep the epoch and argument of periastron together. HD 75898 c represents an activity signal. Use a consistent orbital solution and recent photometric ephemerides for transit planning. The source and archive names differ for HD 147506 b (HAT-P-2 b).

## Verification

Keep the CSV beside the two extracted directories. With Python 3.12, NumPy and SciPy available, run these commands in the directory containing the downloaded files.

    python -m zipfile -e N2K_sources.zip sources
    python -m zipfile -e N2K_reproduction.zip reproduction
    python reproduction/check.py

The first check runs offline. It verifies the published summaries and refits the along-scan models. For a replay of the ground-based epoch test and common-offset scan from the original measurements, see reproduction/inputs.csv and reproduction/README.md. Rebuilding the PDFs is independent of those tests. See sources/BUILD.md.

The reproduction archive also includes the 55-work citation review, plotting routines, grouped velocity tests, matrix preparation and the HD 79498 sampler. See reproduction/extended/README.md for additional inputs and dependencies.

## Provenance and reuse

* [Ment et al. 2018](https://doi.org/10.3847/1538-3881/aae1f5), Tables 2–4 and [preprint curves](https://arxiv.org/abs/1809.01228), supply the orbital elements, Keck measurements and curve comparisons. [Robertson et al. 2012](https://doi.org/10.1088/0004-637X/749/1/39), Table 1, supplies Smith/Tull velocities. The catalog retains row identifiers and selected factual fields needed to interpret the corrections. Obtain the original tables and figures from the publishers.
* The NASA Exoplanet Archive [Planetary Systems](https://doi.org/10.26133/NEA12) and [Composite](https://doi.org/10.26133/NEA13) tables and the [Transit Service](https://exoplanetarchive.ipac.caltech.edu/docs/transit/transit_API.html) were used with the selection in Appendix B. The TESS timing measurements are from [Ivshina & Winn 2022](https://doi.org/10.3847/1538-4365/ac545b), [Table 4](https://github.com/transit-timing/tt/blob/master/3_database/table4.csv). Live services can change.
* Credit for Gaia observations and products goes to ESA/Gaia/DPAC. See the [DR4 citation instructions](https://gea.esac.esa.int/archive/documentation/GDR4/Miscellaneous/sec_credit_and_citation_instructions/), the [release paper](https://arxiv.org/abs/2612.06191), [exoplanet catalog](https://arxiv.org/abs/2612.15775), [spectroscopy](https://arxiv.org/abs/2612.04042) and [astrometric solution](https://arxiv.org/abs/2612.03167). See the papers for the individual tables and funding acknowledgments.
* The long-baseline analysis uses [Brandt 2021](https://doi.org/10.3847/1538-4365/abf93c) and [van Leeuwen 2007](https://doi.org/10.1007/978-1-4020-6342-8). Additional comparisons include [Russell v1.1.0](https://doi.org/10.5281/zenodo.25017552) and [Morgan v1](https://doi.org/10.5281/zenodo.17161694). Their archives are available separately.

The author's original contributions, including code, are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Third-party data and software retain their own terms. The unmodified AASTeX class is covered by LPPL 1.3c or later. See sources/BUILD.md.
