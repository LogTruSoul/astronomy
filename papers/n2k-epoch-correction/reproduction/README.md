# Reproducing the N2K comparisons

Keep N2K_epoch_review.csv in the parent directory. Extract N2K_sources.zip to the sibling directory sources/ and this archive to reproduction/. Use Python 3.12 with NumPy and SciPy. Tested versions are listed in requirements.txt. From reproduction/ run

    python check.py

Keep Python assertions enabled. No network or GPU is needed. This checks SHA-256 digests before running the numerical tests. A successful run ends with PASS for 62 entries, 49 hosts, 18 curves, 16 spectroscopic tests, 53 ephemerides, 43 transits and 18 constrained solutions.

## Independent replay from the two journal tables

For the original RV fits, download the two ASCII files identified by URL and SHA-256 in inputs.csv. Save them unchanged as input/ment_t2.txt and input/ment_t4.txt. Then run

    python raw.py --scan

The program reads the journal byte ranges and fits the two choices of epoch for each signal, profiling over the other signals in each system. It repeats the fits after each single deletion and compares every entry with N2K_epoch_review.csv. The optional --scan step regenerates the 40,001 grid points and both sample splits. The minimum is at zero in each case. The all-system median normalized residuals are 0.15908 at zero and 1.59497 at +10,000 days. The file scan_new.csv.gz stores natural logarithms in the three score columns. The even and odd samples alternate in sorted host order, starting at index zero.

## Data and scope of the offline calculation

* tables.py compares the English manuscript to the archived diagnostics, including all 11 tables. The source archive also checks the Chinese tables. review.py checks the circular-orbit flags, scan minimum, model sensitivity and priority list. The two letters A and B denote the header and trial epochs throughout.
* data/hd79498.csv contains squared velocity residuals in (m/s)² and single-omission rms values by instrument. data/hd207832.csv contains centered sums of squares on the 64-point subset. data/ment_ground.csv contains fixed-trend comparisons for 49 stars. The catalog instead reports signal-level profile fits. data/author_figures.csv and results/curves_check.csv summarize fits to the published curves. No original vector paths are included.
* data/external.csv gives the number of valid RVS visits and three chi-squared values per star. data/service_audit.csv records the service comparison, with the reproduction error in milliseconds and the conjunction shift in days. results/timings.csv contains dimensionless timing residuals uA and uB and the time-scale margin epsilon, all in units of the transit duration. The checks recompute the event counts from these residuals. The historical service response, original timing measurements and unrounded calendar conversions are separate upstream inputs.
* results/gaia18.csv contains the constrained solutions and velocity tests. T_out is a full JD. The phase checks use the M18 period in the catalog. results/catalog_matches.csv links the solutions to source identifiers. group_sensitivity.csv gives the validation statistics for each grouping and weight choice. The checks recompute phase distances and summarize the archived fits.
* fits.py refits the two noise models in Table 6 from data/sky46.csv and data/ccd_errors.csv for HD 79498 (ESA/Gaia/DPAC, source 686996756484129664). Times are in BJD on the TCB scale, angles in radians and along-scan positions and errors in mas. Each mode has a full fit and 46 omissions. sky.py provides a second implementation of the independent-error test. Run it in a copy as it writes results/sky.csv. The optional XML conversion in that program needs Astropy and the original Gaia epoch astrometry VOTable.
* For HD 79498 the arrays in posterior.npz contain mass in Jupiter masses and inclination in degrees for five batches per model, with a scalar log evidence per batch. fits.py recomputes quantiles and the logarithm of the mean evidence. hdmc.csv and hdmc_runs.csv summarize fits and batches. For HD 148164 c, duo.csv, duo_mc.npz and pairh_masses.npz give model summaries and marginal masses in Jupiter masses. The seven sets of quantiles are recomputed. Sampling, the input-matrix reconstruction and a fresh reduction of the original archive snapshots are outside this offline test.

See the parent README for data credits and the paper appendices for methods. CSV files use UTF-8, some with a byte-order mark. Read Gaia identifiers as strings to retain all digits.

## Extended analyses

See extended/README.md for the additional analyses. The quick checks above do not run them. A separate review also reported successful core tests under Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0.

literature_55.csv lists the 55 accessible citing works included in the December 2026 review. The decision codes distinguish phase-independent use (nonphase), a new fit (refit), background citations (context), a citation mismatch (mismatch), a code comment (comment), an auxiliary variable (auxiliary) and a cycle choice (cycle). Locations refer to the versions inspected. These classifications describe how the works used Ment et al. and do not imply that any of their physical conclusions changed.
