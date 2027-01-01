# An Offset of 10,000 Days in the N2K Periastron Epochs

Radial Velocity Tests and Implications for Transit Predictions and Gaia Orbits

Hanxiao Zhang · [doi:10.5281/zenodo.25866773](https://doi.org/10.5281/zenodo.25866773) · [PDF](N2K_en.pdf)

## Abstract

The heading in Table 4 of Ment et al. (2018) gives the N2K periastron epochs in days since Julian Date (JD) 2450000.
Our reanalysis of 2286 radial velocities of 49 systems suggests that the epochs were tabulated relative to JD 2440000, 10,000 days (27.4 yr) earlier.
This correction improves the fit to 61 of 62 signals and better reproduces 17 of 18 model curves in the original paper.
The sole exception, HD 207832 b, has an additional phase offset.
The discrepancy has propagated into public data products.
For 53 entries, the NASA Exoplanet Archive ephemeris service used the epochs implied by the column header.
We test the predictions against 43 transits of five planets observed by TESS.
All 43 predicted midpoints differ from the observations by more than one transit duration.
After correction, 38 predictions for four planets agree to within half a duration.
Accumulated period error accounts for most of the remaining offset in the five transits of HAT-P-4 b.
In the Gaia DR4 performance verification data, 18 orbital solutions for 11 systems used the header epochs as external radial velocity constraints.
Ground-based velocities identify three systems as priorities for refitting.
For HD 79498 b, Gaia epoch astrometry favors the corrected phase.
A joint fit with radial velocities and long-baseline astrometry yields a median mass of $4.97\,M_{\mathrm{Jup}}$ (central 95% credible interval $3.50$–$6.65\,M_{\mathrm{Jup}}$) in our baseline one-companion model.
We provide a row-by-row catalog and code to reproduce the comparisons.

**Keywords** — Exoplanets — orbital epochs — radial velocities — transit ephemerides — astrometry — Gaia DR4

## 1  Introduction

The N2K survey monitored stellar Doppler shifts with the High Resolution Echelle Spectrometer on Keck (Keck/HIRES).
As a star and its planet orbit their common center of mass, the stellar line-of-sight velocity varies with orbital phase. The radial velocity (RV) curve constrains the period $P$, eccentricity $e$, velocity semiamplitude $K$, and time of periastron passage $T_p$, an instant at which the two bodies are closest.
In their survey report, [Ment et al. (2018, hereafter M18)](#bib-ment) announced six new cold gas giants and published 5008 RVs of 378 stars in their machine-readable Table 2.
Their Table 4 gives Keplerian elements for 62 signals attributed to companions or stellar activity in 49 systems. These 49 systems account for the 2286 velocities analyzed here.

M18 tabulate observing dates as days since Julian Date (JD) 2440000 in Table 2. The heading in Table 4 specifies a different origin, JD 2450000, for the tabulated periastron times $T_0$.
For HD 79498 b, for example, $T_0=13380$. Adding 2440000 places periastron in January 2005, during the observing era. Adding 2450000 puts it in May 2032, 10,000 days (about 27.4 yr) later.

The two tables can legitimately use different origins. We can determine which origin applies to Table 4 by predicting the velocities at the dates in Table 2.
At time $t$ the mean anomaly is


$$M(t) = \frac{2\pi}{P}(t - T_p) \pmod{2\pi}. \tag{1}$$

Epochs an integer number of periods apart yield the same phase. The phase shift therefore depends on how far $10000/P$ lies from the nearest integer. The shift in the predicted time of an event can be a dozen hours or nearly half an orbit. An offset of 10,000 days may span nearly an integer number of orbits for one planet, but is unlikely to do so for dozens of planets with different periods.

The NASA Exoplanet Archive computes transit ephemerides from published elements ([Akeson et al. 2013](#bib-akeson); [Christiansen et al. 2025](#bib-christiansen)). The European Space Agency (ESA) mission Gaia ([Gaia Collaboration 2016](#bib-gaia); [Gaia Collaboration 2026a](#bib-gaiarel)) uses RV elements to constrain stellar orbits on the sky.
We check the epochs against the original RVs and model curves and trace the offset into public ephemerides and astrometric orbits.

## 2  Orbital Model and Tests

### 2.1  Periastron Epoch and Orbital Phase

Let $T_0$ be the value in bytes 90–100 of the machine-readable Table 4 of M18. The origin in its header and that in Table 2 give two full Julian dates for $T_p$,


$$\begin{aligned}
  T_{\mathrm{A}} &= 2450000 + T_0,  \\
  T_{\mathrm{B}} &= 2440000 + T_0.
\end{aligned} \tag{2}$$

We refer to $T_{\mathrm{A}}$ as the *header epoch* and to $T_{\mathrm{B}}$, 10,000 days earlier, as the *corrected epoch*. The subscripts A and B retain these meanings throughout.
For epochs $T_1$ and $T_2$ the shortest phase distance in cycles is


$$d_P(T_1, T_2) = \min_{n \in \mathbb{Z}} \left|\frac{T_1 - T_2}{P} - n\right|, \quad 0 \le d_P \le \tfrac12. \tag{3}$$

The smaller angular separation in mean anomaly is $2\pi d_P(T_{\mathrm{A}},T_{\mathrm{B}})$.

### 2.2  Radial Velocity at a Given Epoch

On an eccentric orbit the mean anomaly $M$ increases uniformly, whereas the true anomaly $f$ gives the instantaneous direction from the focus relative to periastron. In units of the semimajor axis, with the $X$-axis pointing toward periastron, the orbital coordinates are $X=\cos E-e$ and $Y=\sqrt{1-e^2}\sin E$. Kepler's equation and the relations between the eccentric anomaly $E$ and $f$ give


$$E - e\sin E = M, \tag{4}$$


$$\begin{aligned}
  \cos f &= \frac{\cos E - e}{1 - e\cos E},  \\
  \sin f &= \frac{\sqrt{1 - e^2}\sin E}{1 - e\cos E}.
\end{aligned} \tag{5}$$

We take positive velocities to be receding. At the ascending node the star crosses the plane of the sky through the barycenter from the near side to the far side. The angle in the orbital plane from this node to stellar periastron is the stellar argument of periastron $\omega$.
One Keplerian contributes


$$u(t; T_p) = K\big\{\cos[f(t; T_p) + \omega] + e\cos\omega\big\} \tag{6}$$

to the stellar RV. The $e\cos\omega$ term makes the time average over an orbit zero.

The star and planet lie on opposite sides of the barycenter and reach periastron simultaneously. They share $f$, but $\omega_\star=\omega_p+180^\circ$.
The description of $\omega$ in M18 Table 4 specifies the planet. Adding $180^\circ$ to the listed angle, as that convention would require, reverses the sign of Equation (6).
With the corrected epochs, 48 of 49 systems give smaller residuals if we use the tabulated angles directly. This result and the tests in Sections 3.1 and 3.4 lead us to interpret the listed angles as stellar values.
For the eight entries with $e=0$, periastron has no preferred direction. Only the combination $\omega-2\pi T_p/P$ enters the RV, so the epoch must be used with its tabulated angle.

### 2.3  Instrumental Zero Points and Residuals

Each instrument has its own velocity zero point set by its reference spectrum and calibration. From observation $i$ with instrument $j$ we subtract the secular trend $b(t)$ and all Keplerian signals for that star.
The mean of the remaining velocities $z_{ji}$ is the equal-weight least-squares estimate of the zero point $\widehat{\gamma}_j$. For $N_j$ measurements per instrument, the offsets and root mean square (rms) residual are


$$\begin{aligned}
  z_{ji} &= v_{ji}^{\mathrm{obs}} - b(t_{ji}) - \sum_{\ell} u_\ell(t_{ji}; T_{p,\ell}),  \\
  \widehat{\gamma}_j &= \frac{1}{N_j}\sum_{i=1}^{N_j} z_{ji},
\end{aligned} \tag{7}$$


$$\mathrm{RMS} = \left[\frac{1}{N}\sum_{j,i}(z_{ji} - \widehat{\gamma}_j)^2\right]^{1/2}, \quad N = \sum_j N_j. \tag{8}$$

We fit each zero point separately for the two epochs. A constant velocity offset thus has no bearing on the phase comparison.

## 3  Observational Tests of the N2K Epochs

### 3.1  HD 79498 b with Two Spectrographs

For the eccentric giant planet HD 79498 b, M18 Table 4 gives $P=1807$ days, $e=0.575$, $K=26.0\,\mathrm{m\,s^{-1}}$, $\omega=226.8^\circ$, and $T_0=13380$. Thus $T_{\mathrm{A}}=\mathrm{JD}\,2463380$ and $T_{\mathrm{B}}=\mathrm{JD}\,2453380$. The nearest integer number of orbits to 10,000 days is six. The difference, $|10000-6\times1807|=842$ days, corresponds to $842/1807=0.466$ cycles, or about $168^\circ$ in mean anomaly.

![Figure 1](figures/en-1.png)

**Figure 1.** Observed RVs of HD 79498 and predictions for the fixed M18 orbit. Both panels use the same velocity scale and dates relative to JD 2440000. Error bars are the published measurement uncertainties. (a) Keck/HIRES. Omitting the circled point reverses the ranking of the two epochs. (b) Smith/Tull. The corrected epoch reproduces the velocity minimum near $\mathrm{JD}-2440000=15200$.

Both data sets favor the corrected epoch (Figure 1 and Table 1). For the seven Keck/HIRES velocities in M18 Table 2, we set $b(t)=0$ and fit a zero point at each epoch. The rms falls from 7.66 to $3.34\,\mathrm{m\,s^{-1}}$, although removing one influential observation reverses the preference (Appendix A.1).
The 65 measurements in [Table 1](https://arxiv.org/abs/1202.0265) of [Robertson et al. (2012)](#bib-robertson), obtained with the Tull Coudé spectrograph on the 2.7 m Harlan J. Smith Telescope at McDonald Observatory (Smith/Tull), sample the velocity minimum around periastron. The rms falls from 25.06 to $5.68\,\mathrm{m\,s^{-1}}$. The corrected epoch gives the smaller residuals whichever measurement we omit.

**Table 1.** Fixed-orbit RV Test for HD 79498

| Instrument | $N$ | Header ($\mathrm{m\,s^{-1}}$) | Corrected ($\mathrm{m\,s^{-1}}$) | Omissions favoring correction |
| :--- | :--- | :--- | :--- | :--- |
| Keck/HIRES | 7 | 7.66 | 3.34 | 6 / 7 |
| Smith/Tull | 65 | 25.06 | 5.68 | 65 / 65 |

*Note.* Columns 3 and 4 give rms residuals. The last column counts single-point omissions for which the corrected epoch gives the smaller rms after refitting the zero point.

With the corrected epoch, adding $180^\circ$ to $\omega$ and refitting the zero point raises the Smith/Tull rms to $34.71\,\mathrm{m\,s^{-1}}$, supporting the convention in Section 2.2.
M18 Table 3 reports 56 observations of HD 79498, whereas Table 2 supplies seven. The counts differ for 34 of the 49 systems. Smith/Tull provides a check with a second instrument. Its overlap with the original fit sample is unknown.

### 3.2  A Common Epoch Shift across the Catalog

If the entries share a time origin, orbits with different periods can jointly determine it.
We shift all 62 signals in the 49 systems, including massive companions and the stellar activity signal HD 75898 c, by setting $T_{p,\ell}=T_{{\mathrm{B}},\ell}+\delta$.
The corrected and header epochs correspond to $\delta=0$ and $+10000$ days, respectively.
We subtract the tabulated linear trends from the 2286 velocities. For each system $s$ we divide the rms in Equation (8) by the standard deviation $\sigma_{v,s}$ of its detrended velocities, using $N_s$ as the variance divisor. We take the median over systems,


$$S(\delta) = \operatorname*{median}_{s} \frac{\mathrm{RMS}_s(\delta)}{\sigma_{v,s}}. \tag{9}$$

A constant fit gives a normalized rms of unity. Normalization and the median keep high-amplitude binaries from dominating the comparison.

![Figure 2](figures/en-2.png)

**Figure 2.** Catalog tests. (a) System rms residuals with the M18 trends fixed, including four quadratic terms. The solid line marks equality and the dashed line a factor of two reduction. (b) Common epoch shift after subtracting only the linear trends. The band and thin line show the range and median of $S(\delta)$ in 100-day bins. The inset gives daily values within two days of zero.

Of 40,001 integer shifts from $-20000$ to $+20000$ days, zero gives the unique minimum, $S(0)=0.159$ (Figure 2(b)). The median ratio of rms residual to velocity dispersion is thus 15.9%.
A shift of just one day gives $S(+1)=0.2976$ or $S(-1)=0.2985$. The header gives $S(10000)=1.595$.
When we sort the stars by name and assign alternate stars to two groups, both groups independently reach their minimum at zero on the same grid (Appendix A.2).

### 3.3  Paired Tests by System and by Signal

With the M18 linear trends and four applicable quadratic terms held fixed, we refit only the stellar zero points (Figure 2(a)). The rms decreases in 48 of 49 systems and falls by at least half in 47. The median of the individual $\mathrm{RMS}_{\mathrm{A}}/\mathrm{RMS}_{\mathrm{B}}$ ratios is 9.65.

For systems with several signals, we fix the signal of interest at each of its two epochs in turn and try every combination of epochs for the other signals.
For each combination we refit the zero point, slope, and quadratic term where applicable. The minimum total rms at each target epoch is its profile residual (Appendix A.2).
Of the 62 signals, 61 favor the correction. For 59 the preference survives every single-point omission. HD 79498 b and HD 219828 c each have one omission that reverses the ranking.
Tests for signals in the same system are correlated because they use the same velocities.

### 3.4  Reconstructing the Published Model Curves

If the discrepancy arose when the elements were tabulated, the published curves should retain the corrected phases. We can therefore use the figures to determine which phases the authors plotted.

M18 show fully dated time series for a subset of systems. We selected 18 figures with legible date ticks in the upper panel of the [preprint](https://arxiv.org/abs/1809.01228). We extracted the continuous vector paths of the models, calibrated dates against the grid lines, and computed predictions for both epochs. After removing a constant and any relevant low-order trend, we measured the Pearson correlation, which is insensitive to a zero-point shift or an overall positive scale factor.
For 17 of the 18 curves the correlation exceeds 0.9999 at the corrected epoch and falls below 0.90 at the header epoch (Figure 3(a)).
The plotted orbits and measured velocities point to the same time origin. The origin given in the Table 4 heading is likely mislabeled.

![Figure 3](figures/en-3.png)

**Figure 3.** Reconstruction of the published curves. Phase is $(t-T_p)/P$ minus the nearest integer. (a) HD 148284 b folded on the corrected epoch. Black dots mark the vector path vertices on page 24 of the M18 preprint. (b) HD 207832 b folded on the epoch inferred from M18 Figure 41. Black points are 64 activity-corrected velocities. All three curves use the orbital shape in M18 Table 4.

### 3.5  An Additional Phase Offset for HD 207832 b

HD 207832 b is the exception in both tests. For all 68 velocities in M18 Table 2 the common correction increases the rms from 13.74 to $29.82\,\mathrm{m\,s^{-1}}$ (Figure 2(a)).
Of these velocities, 64 have a Ca II H and K emission index $S_{\mathrm{HK}}$ tracing stellar magnetic activity.
After correcting these 64 velocities for activity, we find rms residuals of 11.95 and $27.21\,\mathrm{m\,s^{-1}}$ for the header and corrected epochs, respectively (Table 2).

Using JD 2440000 as the origin of the time axis in M18 Figure 41 brings all 64 plotted observations within 0.012 days of their Table 2 dates.
On this time axis the model path yields $P\simeq160.067$ days and $T_p\simeq\mathrm{JD}\,2453209.68$, another 67.22 days earlier than the common correction implies.

**Table 2.** Three Epochs for HD 207832 b

| Source of epoch | $T_p$ (JD) | rms ($\mathrm{m\,s^{-1}}$) |
| :--- | :--- | :--- |
| Header | 2463276.90 | 11.95 |
| Common correction | 2453276.90 | 27.21 |
| M18 Figure 41 | 2453209.68 | 5.53 |

*Note.* All rows use the same 64 activity-corrected RVs and the values of $P,e,K,\omega$ in M18 Table 4.

A separate orbital fit to the 64 activity-corrected velocities gives $P=160.039$ days and $T_p=\mathrm{JD}\,2453209.92$ (Appendix A.3). Both estimates draw on the same historical observations. Their last digits reflect numerical precision.
The epoch inferred from the figure better reproduces the RV variations (Figure 3(b)). We list it separately for review and leave the recommended epoch blank.

### 3.6  An External Test with Gaia Spectroscopy

The Gaia Radial Velocity Spectrometer (RVS) ([Blomme et al. 2026](#bib-blomme)) provides an independent set of velocities, although the observing intervals may overlap. Because individual RVS measurements are less precise than Keck/HIRES velocities, we selected all 16 M18 systems with at least one signal of $K\ge150\,\mathrm{m\,s^{-1}}$. These yield 608 valid observations.

We fixed the M18 orbits and trends, weighted each measurement by its inverse variance, and fitted one zero point per star. The correction lowers $\chi^2$ in all 16 systems. In 13 it also improves on a constant fit after subtraction of the same trend. HD 149143, HD 86081, and HD 37605 fail the latter test (Table A1).
Even where the correction helps, appreciable discrepancies can remain. HD 24505 still gives $\chi^2=252.67$ for 36 degrees of freedom.

## 4  Public Ephemerides and Transit Predictions

An ephemeris computed with the header epoch carries the offset into the predicted transit times. We first reproduce the predictions published by the NASA Exoplanet Archive and then compare them with transits observed by the Transiting Exoplanet Survey Satellite (TESS).

### 4.1  From Periastron to Inferior Conjunction

We use the Archive's [orbital element algorithm](https://exoplanetarchive.ipac.caltech.edu/docs/transit/transit_algorithms.html). For an edge-on orbit ($i=90^\circ$), the projected centers of the planet and star coincide at inferior conjunction, with the planet in front. At other inclinations, whether a transit occurs depends on the projected separation and the two radii.
For an edge-on orbit, the stellar convention in Equation (6) gives $f_c+\omega=\pi/2\pmod{2\pi}$ at inferior conjunction. Inverting Equation (5) and applying Kepler's equation gives


$$E_c = \operatorname{atan2}\!\left(\sqrt{1 - e^2}\sin f_c, e + \cos f_c\right), \tag{10}$$


$$T_{{\mathrm{conj}}, n} = T_p + \frac{P}{2\pi}(E_c - e\sin E_c) + nP, \quad n \in \mathbb{Z}. \tag{11}$$

At fixed $P,e,\omega$, changing $T_p$ translates the entire sequence. The closest events in the two sequences differ by $P\,d_P(T_{\mathrm{A}},T_{\mathrm{B}})$.
For the hot Jupiter HAT-P-2 b (HD 147506 b), $P=5.6335158$ days. Advancing the corrected epoch by 1775 periods gives a shift relative to the header epoch of


$$-10000\,\mathrm{d}+1775P=-0.509455\,\mathrm{d}.$$

The predicted transit falls 12.23 hr earlier, nearly three transit durations ($4.25$ hr each).

### 4.2  Matches and Timing Shifts in the Archive

The [Planetary Systems (PS) table](https://doi.org/10.26133/NEA12) contains 53 entries for 41 stars that cite M18, including 25 default solutions. All 53 periastron times match the header epochs exactly. Substituting them into Equation (11) reproduces all 53 conjunction midpoints returned by the ephemeris service (Appendix B.1).
Excluding HD 207832 b leaves 52 entries to which the common correction applies. In 35 cases the nearest conjunction moves by more than $P/4$ (Table 3). The median absolute shift is 54.59 days, rising to 482.00 days for the 12 targets with a single prediction.

**Table 3.** Shifts in the Nearest Inferior Conjunction

| Sample | Entries | $>P/4$ | Median $\|\Delta t\|$ (days) |
| :--- | :--- | :--- | :--- |
| All M18 entries | 53 | 36 | 55.73 |
| Common correction | 52 | 35 | 54.59 |
| ↳ Default | 24 | 18 | 51.26 |
| ↳ Most precise | 30 | 23 | 70.93 |
| ↳ Only prediction | 12 | 10 | 482.00 |

*Note.* The first row applies the same shift to every M18 entry. All subsequent rows exclude HD 207832 b. Subsets of the 52 entries overlap.

The query returned a single prediction for HD 207832 b. Subtracting 10,000 days would move the nearest conjunction 75.66 days earlier. Using the epoch inferred from M18 Figure 41 with the other elements unchanged moves it 17.19 days later.

### 4.3  Individual Transit Times from TESS

For five matching planets the timing catalog of [Ivshina & Winn (2022)](#bib-ivshina) contains 43 transits observed after publication of M18.
Let $t_j$ be the measured midpoint of event $j$ and $D$ the duration from first to fourth contact. For each planet we take the median duration among PS entries reporting both an observed transit midpoint and a total duration.
In each predicted sequence $X$ we select the midpoint $t_{X,j}$ nearest to $t_j$. We express the signed residual and a timing allowance in units of $D$,


$$\begin{aligned}
 u_{X,j} &= \frac{t_{X,j}-t_j}{D},\quad X\in\{\mathrm{A},\mathrm{B}\}, \\
 \epsilon_j &= \frac{15\,\mathrm{min}+3\sigma_{t,j}}{D}.
\end{aligned} \tag{12}$$

The service labels its times as Universal Time (UT), whereas the TESS times are barycentric Julian dates on the TDB scale ($\mathrm{BJD}_{\mathrm{TDB}}$).
Light travel across Earth's orbit introduces a correction of up to about $\pm8.3$ minutes ([Eastman et al. 2010](#bib-eastman)). For the direct comparison of reported dates, we allow 15 minutes for time conventions plus three times the timing uncertainty $\sigma_{t,j}$. This allowance excludes orbital extrapolation uncertainties.

![Figure 4](figures/en-4.png)

**Figure 4.** Predicted minus observed midpoints of all 43 TESS transits in units of transit duration. Positive residuals indicate late predictions. The upper panel (header epoch) is linear for $|u|\le1$ and logarithmic outside this interval. The lower panel (corrected epoch) is linear. Shading marks $|u|\le0.5$ and vertical bars show the timing allowance $\epsilon_j$.

**Table 4.** Median Timing Residuals for 43 TESS Transits

| Planet | $N$ | $D$ (hr) | Header (hr) | Corrected (hr) | Within $D/2$ |
| :--- | :--- | :--- | :--- | :--- | :--- |
| HAT-P-2 b | 9 | 4.25 | $+13.18$ | $+0.95$ | 9 |
| HAT-P-3 b | 14 | 2.08 | $-28.55$ | $\simeq0$ | 14 |
| HAT-P-4 b | 5 | 4.24 | $-13.07$ | $-5.75$ | 0 |
| HAT-P-12 b | 12 | 2.25 | $+23.69$ | $+0.64$ | 12 |
| HD 17156 b | 3 | 3.15 | $+167.13$ | $+0.70$ | 3 |

*Note.* Residuals use the dates as reported. The last column counts events with $|u_{\mathrm{B}}|+\epsilon<0.5$.

All 43 header predictions satisfy $|u_{\mathrm{A}}|-\epsilon>1$, with a minimum of 3.00 (Figure 4 and Table 4).
After correction, all 38 events on four of the planets satisfy $|u_{\mathrm{B}}|+\epsilon<0.5$, with a maximum of 0.422.
A window of width $D$ centered on the prediction would include the measured midpoint, though it might miss part of the transit.
Treating the service dates as geocentric UTC and converting them to barycentric times leaves both counts unchanged (Appendix B.1).

### 4.4  Epoch Offset and Accumulated Period Error

Only for HAT-P-2 b is M18 the default solution among the five planets in Table 4. This retrospective test measures the accuracy of specific ephemerides, which may differ from those observers used.
For transit 568 of HAT-P-2 b the header prediction is 13.16 hr late. Removing the 12.23 hr shift derived in Section 4.1 leaves 0.93 hr, about 22% of a transit duration.

The five remaining predictions are still substantially early. All five are for HAT-P-4 b.
The M18 period $P_{\mathrm{B}}=3.056328$ days is 16.85 s shorter than the photometric period $P_{\mathrm{phot}}=3.05652301$ days of [Kokori et al. (2023)](#bib-kokori).
Relative to their reference transit $t_0$, the difference between the corrected M18 and photometric predictions at cycle $n$ is


$$\Delta t_n = \Delta t_0 + n(P_{\mathrm{B}} - P_{\mathrm{phot}}). \tag{13}$$

The two predictions already differ by $-0.56$ hr at the reference transit. Over more than 1000 cycles the period difference contributes another $-5.2$ hr. Together these terms account for the median residual of $-5.75$ hr. The photometric predictions agree with the measured times to within 0.03 hr (Table B1).

## 5  Consequences for Gaia Orbital Solutions

### 5.1  External RV Constraints and Fitted Phases

The Gaia DR4 performance verification data (see also [Gaia Collaboration 2026b](#bib-gaiaexo)) include astrometric orbits constrained by published RV elements in separate tables for [single](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_performance_verification/ssec_dm_rv_constrained_single_systems.html) and [multiple](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_performance_verification/ssec_dm_rv_constrained_multiple_systems.html) systems. These are distinct from the `RVCombined` product, which incorporates Gaia's own spectroscopy.
We matched entries by the M18 bibliographic code, stellar name, and a fractional difference in input period below $10^{-3}$, without consulting the epoch fields.
We found 10 solutions for seven stars in the single-system table and eight solutions for four stars in the multiple-system table. We checked all four orbit slots in the latter. All matches were in the first slot.

In all 18 solutions the input field `t0_rv` equals the M18 header epoch exactly.
We add JD 2457936.875 to `t_periastron`, given in days from the Gaia DR4 reference epoch J2017.5, to obtain $T_{\mathrm{out}}$. Using the M18 period in Equation (3) and rounding the phase distances to six decimal places, we obtain


$$0.000029 \le d_P(T_{\mathrm{out}}, T_{\mathrm{A}}) \le 0.033801, \tag{14}$$


$$0.289729 \le d_P(T_{\mathrm{out}}, T_{\mathrm{B}}) \le 0.480555. \tag{15}$$

Every fitted phase lies within 0.034 cycles of the header phase and at least 0.289 cycles from the corrected phase. All 18 remain closer to the header epoch when we substitute each solution's fitted period $P_g$.
The common correction applies to 16 solutions for 10 stars. The other two are for HD 207832 b. Multiple solutions for the same system share astrometric measurements.

### 5.2  Grouped Cross-validation with Ground-based RVs

To test the fitted phases against ground-based RVs without imposing a sign convention for $\omega$, we fix the output period $P_g$ and eccentricity $e_g$ and fit two linear coefficients $a,b$ in Equation (6),


$$\begin{aligned}
  u(t) &= a(\cos f + e_g) - b\sin f,  \\
  a &= K\cos\omega, \quad b = K\sin\omega.
\end{aligned} \tag{16}$$

A $180^\circ$ change of convention simply reverses the signs of both coefficients. For a circular orbit, any epoch shift rotates the phase of a sinusoid and can be absorbed by $a,b$ with no change in the residuals. On an eccentric orbit $f$ advances nonuniformly, so a change in $\omega$ generally cannot compensate for a shift in time.

Small differences between $P_g$ and $P$ can accumulate over a long extrapolation. We therefore choose the periastron passage in the corrected M18 sequence nearest $T_{\mathrm{out}}$,


$$T_{\mathrm{ref}} = T_{\mathrm{B}} + P\,\operatorname{round}\!\left[\frac{T_{\mathrm{out}} - T_{\mathrm{B}}}{P}\right]. \tag{17}$$

We propagate from $T_{\mathrm{out}}$ and $T_{\mathrm{ref}}$ to the ground-based observations with the same $(P_g,e_g)$. We also test a direct shift to $T_{\mathrm{out}}-10000\,\mathrm{d}$.

We use M18 Table 2, adding Smith/Tull for HD 79498. We fit a zero point per instrument and a linear trend per star, with an additional quadratic term for HD 164509.
For other companions to the same star we adopt their corrected epochs and fit the coefficients in Equation (16).
Observations a few days apart often sample similar phases and may share correlated noise. We order the velocities by date and start a new group whenever the gap exceeds four days.
We omit each group $g$ in turn, refit the linear parameters to the remaining groups, and predict the omitted measurements. The rms prediction error and the ratio for the two epochs are


$$\begin{gathered}
  E_{\mathrm{cv}}(T) = \left[\frac{1}{N}\sum_{g}\sum_{i \in g}\big(v_i - \widehat{v}_{i, (-g)}(T)\big)^2\right]^{1/2},  \\
  R_{\mathrm{cv}} = \frac{E_{\mathrm{cv}}(T_{\mathrm{out}})}{E_{\mathrm{cv}}(T_{\mathrm{ref}})}.
\end{gathered} \tag{18}$$

A value $R_{\mathrm{cv}}>1$ favors the reference phase. Some velocities may have informed the external priors, so this test measures internal consistency at the specified $(P_g,e_g)$.

With equal weights, both corrections reduce prediction errors for all 16 solutions of the 10 stars. For the two HD 79498 solutions, using $T_{\mathrm{ref}}$ reduces $E_{\mathrm{cv}}$ from 14.89 and 15.05 to 5.96 and $5.98\,\mathrm{m\,s^{-1}}$, respectively. With the seven Keck velocities alone the ranking depends on the group omitted.

With the four-day gap threshold, neither solution for HD 207832 b improves under the common correction.
Replacing $T_{\mathrm{B}}$ in Equation (17) with the epoch inferred from M18 Figure 41 reduces the error from about 12.84 to $12.57\,\mathrm{m\,s^{-1}}$ for the 68 velocities. For the 64 with $S_{\mathrm{HK}}$, we also fit an activity term using only the training groups in each fold. The errors decrease from 6.73 and 6.74 to about $6.09\,\mathrm{m\,s^{-1}}$.
The published figure and this test draw on the same historical velocities.

### 5.3  Bounded Orbital Fits and Priorities for Refitting

We next test how much of the discrepancy the reported orbital uncertainties can accommodate.
We hold the reference solution $(P_g,e_g,T_{\mathrm{ref}})$ fixed and allow $(P_g,e_g,T_{\mathrm{out}})$ to vary jointly within three times their respective upper and lower uncertainties, subject to $0\le e_g\le0.97$. We refit the linear parameters at every step.
With equal weights, we define $R_{\mathrm{fit}}$ as the lowest in-sample rms found from 27 starting points divided by the in-sample rms at the fixed reference solution.
The minimum is specific to this search. The bounds use marginal errors and ignore parameter correlations.

![Figure 5](figures/en-5.png)

**Figure 5.** Phase distances (left) and ground-based RV residual ratios (right) for 18 externally constrained Gaia solutions. Circles on the right give $R_{\mathrm{cv}}$ for a four-day gap and squares give $R_{\mathrm{fit}}$ from the bounded search, both with equal weights. The dashed line marks a ratio of two. O denotes a basic orbit, Q and J include quadratic and cubic position terms, respectively, and M denotes the multiple-orbit model.

**Table 5.** Priority Targets for New Astrometric Fits

| Planet | Solutions | Min. $R_{\mathrm{cv}}$ | $R_{\mathrm{fit}}$ |
| :--- | :--- | :--- | :--- |
| HD 55696 b | 3 | 6.86 | 4.75 |
| HD 148164 b | 2 | 3.05 | 2.65 |
| HD 79498 b | 2 | 2.39 | 2.09 |

*Note.* Each ratio is the minimum over all matching solutions. The minimum $R_{\mathrm{cv}}$ also spans seven gap thresholds and two weighting schemes (Appendix B.2 and Table B2).

With a four-day gap threshold, six systems have $R_{\mathrm{cv}}\ge2$ under both weighting schemes (Figure 5 and Table B2). For other gaps HD 98736 b and HIP 14810 c sometimes fall below two.
HD 211810 b exceeds two in every cross-validation test but gives $R_{\mathrm{fit}}=1.51$.
Only the three systems in Table 5 have $R_{\mathrm{cv}}>2$ in all 14 settings and $R_{\mathrm{fit}}>2$ for every matching solution.

For HD 55696 b ($e=0.705$), the smallest $R_{\mathrm{fit}}$ among the three solutions is 4.75. The catalog reanalysis AS-033 ([Russell 2026](#bib-russell)) lists this planet as having a resolved three-dimensional orbit and a mass of about $3.52\,M_{\mathrm{Jup}}$.
For all three systems the fitted projection of the orbit on the sky depends on phase. They are therefore priorities for new astrometric fits with corrected epochs.

## 6  HD 79498 b

Two public analyses of HD 79498 b, [SkyDex](https://skydex.org/hd-22781-b-and-six-gaia-dr4-true-masses) and AS-033 ([Russell 2026](#bib-russell)), provide points of comparison.
We first compare the two phases against the individual Gaia positions. We then combine the astrometry with spectroscopy and long-baseline measurements to estimate the planet's mass.

### 6.1  The Phase Test with Gaia Epoch Astrometry

On each scan, Gaia measures the one-dimensional projection $y_j$ of the position along the scan direction, at angle $\psi_j$ east of north.
After rejecting blended and multipeaked transits in the DR4 [epoch astrometry](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_astrometry.html) of HD 79498 ([Hernández et al. 2026](#bib-hernandez)), we combine 406 valid along-scan CCD measurements into 46 positions spanning 1844 days.
Here a transit is one passage of the star across the satellite's field of view as Gaia rotates.

Our baseline is the five-parameter astrometric model with design matrix $H$, two position components, two proper motions, and annual parallax.
For fixed $(P,e,T_p)$ we use the orbital coordinates $(X_j,Y_j)$ of Section 2.2 to fit four free projection coefficients equivalent to the Thiele–Innes constants. At this stage we impose no RV amplitude constraint. The orbital design row is


$$F_j = (X_j\sin\psi_j, X_j\cos\psi_j, Y_j\sin\psi_j, Y_j\cos\psi_j). \tag{19}$$

Let $\beta$ contain the five astrometric parameters and $\mathbf{g}$ the four orbital coefficients. The positional residual is $r_j=y_j-H_j\beta-F_j\mathbf{g}$.
For transit uncertainty $\sigma_j$ and additional white noise $\sigma_{\mathrm{jit}}$, write $s_j^2=\sigma_j^2+\sigma_{\mathrm{jit}}^2$. We adopt a Gaussian likelihood and measure the gain from additional motion by $Q$,


$$\begin{aligned}
  -2\ln L &= \sum_{j=1}^{46}\Big[\tfrac{r_j^2}{s_j^2} + \ln(2\pi s_j^2)\Big],  \\
  Q &= 2\big(\ln\widehat{L}_{\mathrm{ext}} - \ln\widehat{L}_5\big).
\end{aligned} \tag{20}$$

We optimize the linear coefficients and $\sigma_{\mathrm{jit}}$ separately for the five-parameter model and each extension. Thus $Q$ is twice the gain in maximized log likelihood, with $\widehat L_5$ and $\widehat L_{\mathrm{ext}}$ the corresponding likelihood maxima.

CCDs in one transit may share errors in the spacecraft attitude. We fit each model twice, once treating the CCD errors as independent and once allowing a common component (Appendix C.1). The median transit uncertainties are 0.050 and 0.098 milliarcseconds (mas), respectively.

**Table 6.** Astrometric Fits to the 46 Field-of-view Transits of HD 79498

| Motion added | Independent $Q$ | Independent $\sigma_{\mathrm{jit}}$ (mas) | Independent $\chi^2$ | Shared $Q$ | Shared $\sigma_{\mathrm{jit}}$ (mas) | Shared $\chi^2$ |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| Five parameters only | 0.00 | 0.109 | 46.78 | 0.00 | 0.055 | 49.67 |
| M18, header epoch | 47.92 | 0.052 | 46.82 | 38.29 | 0.000 | 24.43 |
| M18, corrected epoch | 95.16 | 0.000 | 35.27 | 53.53 | 0.000 | 9.20 |
| 4500-day circular orbit | 94.05 | 0.000 | 36.38 | 53.39 | 0.000 | 9.34 |
| Quadratic and cubic drift in both coordinates | 95.50 | 0.000 | 34.92 | 53.74 | 0.000 | 8.99 |

*Note.* Counting only linear coefficients gives 41 nominal degrees of freedom for the five-parameter model and 37 after adding four coefficients.

At fixed M18 period and orbital shape, the change in maximized log likelihood from correcting the epoch, $(Q_{\mathrm{B}}-Q_{\mathrm{A}})/2$, is 23.62 for independent errors and 7.62 for shared errors (Table 6).
The corrected epoch gives the higher likelihood after any single transit is omitted (Figure 6(a)). Its reduced $\chi^2$ changes from 0.95 to 0.25, illustrating how strongly the assumed correlations affect goodness of fit.

The cubic drift model, however, differs from the corrected orbit by less than 0.35 in $Q$ under either error model. Even a 4500-day circular orbit differs by only 1.11 and 0.14.
The observations span roughly one M18 period, leaving little leverage to distinguish these motions with Gaia astrometry alone.

### 6.2  Mass from Radial Velocities and Astrometry

If the companion contributes negligible light, the photocenter follows the star about the barycenter. Let $a$ be the relative semimajor axis, $M_\star$ and $m_p$ the stellar and companion masses, and $i$ the inclination ($90^\circ$ for an edge-on orbit and $0^\circ$ or $180^\circ$ for a face-on orbit).
The stellar semimajor axis is $a_\star=m_p a/(M_\star+m_p)$. With Kepler's third law this gives the RV semiamplitude and mass function,


$$\begin{aligned}
  K &= \frac{2\pi a_\star\sin i}{P\sqrt{1 - e^2}},  \\
  \frac{(m_p\sin i)^3}{(M_\star + m_p)^2} &= \frac{P K^3(1 - e^2)^{3/2}}{2\pi G}.
\end{aligned} \tag{21}$$

The velocities constrain $a_\star\sin i$, giving a minimum mass of about $1.34\,M_{\mathrm{Jup}}$ in M18. Astrometry constrains the angular scale $\alpha=\varpi a_\star/\mathrm{au}$, where $\varpi$ is the parallax, and the shape of the projected orbit.
Rotate the coordinates into a frame whose first axis points toward the ascending node, with $U=X\cos\omega-Y\sin\omega$ and $V=X\sin\omega+Y\cos\omega$. For node position angle $\Omega$ the same orbit contributes


$$\Delta y_j = \alpha[U_j\cos(\psi_j - \Omega)\,+\,V_j\cos i\sin(\psi_j - \Omega)] \tag{22}$$

to the along-scan position. Substituting $a_\star$ from Equation (21) links the velocities to measurements at different scan angles. Together they constrain $i$ and $\Omega$ and hence the true mass $m_p$.

We combine both ground-based RV series, with an additional $5\,\mathrm{m\,s^{-1}}$ of noise per instrument, the 46 Gaia transit positions, and long-baseline constraints from the *Hipparcos*–Gaia Catalog of Accelerations (HGCA, [Brandt 2021](#bib-brandt)).
We let all orbital elements vary, assume isotropic orbital poles, and sample one- and two-companion models by sequential Monte Carlo (SMC, [Del Moral et al. 2006](#bib-delmoral)).
Appendix C describes the sampling, the frame correction from 143 reference stars, and the 12 posteriors for six sets of assumptions.

Our baseline one-companion fit with shared errors and the HGCA yields a median inclination of $164.3^\circ$ (central 95% credible interval $158.3^\circ$–$168.1^\circ$) and a median mass of $4.97\,M_{\mathrm{Jup}}$ ($3.50$–$6.65\,M_{\mathrm{Jup}}$).
For $m_p\ll M_\star$ the posterior median minimum mass is $m_p\sin i\simeq1.35\,M_{\mathrm{Jup}}$. Since $\sin164.3^\circ\simeq0.271$, the estimate $1.35/0.271=4.98\,M_{\mathrm{Jup}}$ closely reproduces the full posterior median (Figure 6(b)).
Across both companion models and all six choices of data and noise treatment, the medians span $4.53$–$5.05\,M_{\mathrm{Jup}}$ (Table C1). The mass varies little over the astrometric error models and instrumental offsets tested.

![Figure 6](figures/en-6.png)

**Figure 6.** Phase test and joint mass constraint for HD 79498 b. (a) Fits omitting each of the 46 field-of-view transits in turn. Horizontal dashed lines give the full-sample $Q_{\mathrm{B}}-Q_{\mathrm{A}}$. (b) Inclination and mass for 40,960 posterior samples from the baseline one-companion fit. The dashed curve shows the approximation $m_p\sin i=1.34\,M_{\mathrm{Jup}}$.

### 6.3  Comparison with Published Estimates and Model Dependence

The [SkyDex analysis](https://skydex.org/hd-22781-b-and-six-gaia-dr4-true-masses) lists HD 79498 among the targets that did not pass selection. It reports a template improvement of about 47.9 and a competing solution near 4500 days, close to our results with the header epoch in Table 6. The published selection details are insufficient to identify the epoch from this agreement alone.

In AS-033, [Russell (2026)](#bib-russell) inferred about $2.02\,M_{\mathrm{Jup}}$ from a catalog solution with acceleration constraints.
To test this lower mass against the individual measurements, we adopt the same stellar mass, $1.12228\,M_\odot$, and compare local optima with $m_p$ free and fixed at $2.022\,M_{\mathrm{Jup}}$ (Appendix C.3).
Fixing the mass increases $\chi^2$ from 61.08 to 91.96 for one companion and from 49.03 to 59.31 for two.

In both models the individual Gaia positions also favor the fit with a free mass. Allowing a second orbit eases the tension, but both two-companion optima lie close to the imposed minimum spacing of two mutual Hill radii. These fits establish neither the presence of an outer companion nor orbital stability.
Across all six settings the log evidence difference $\Delta\ln Z$ for two companions relative to one ranges from $-0.9$ to $-0.5$. The data provide no clear evidence for adding a second companion.

The epoch astrometry favors the corrected phase. The mass near $5\,M_{\mathrm{Jup}}$ comes from a joint fit under the dark-companion assumption and depends on the astrometric error model and long-baseline constraints. The difference between mass estimates cannot be attributed to the epoch alone.

## 7  Discussion and Conclusions

### 7.1  Use of the Epochs in Subsequent Work

OpenAlex returned 64 records citing M18. After setting aside official Gaia DR4 studies considered separately and theses whose full texts were unavailable, we examined 55 accessible works, comprising 50 journal articles and five preprints.
Of these, 25 used only phase-independent quantities, 17 refitted the phase, and nine cited M18 for background or methods. The remaining four involved a citation mismatch, a residual comment in public code, a change in an auxiliary variable, and a choice of orbital cycle.

In the [data reduction](https://github.com/salirafi/HiRes-Spectroscopy-Analysis/blob/88b49f5ea550bd86b985dd1816b6faf72c0238cb/data_reduction_original.ipynb) and [cross-correlation code](https://github.com/salirafi/HiRes-Spectroscopy-Analysis/blob/d65aaef622ff6dce40e6260194c65471b97144e6/cross_correlation.ipynb) for the atmospheric study of HD 149026 b by [Rafi et al. (2024)](#bib-rafi), changing the epoch shifts an auxiliary true anomaly by about $66.95^\circ$.
The main spectral cross-correlation uses a circular RV model with phase set independently by transits. The velocity difference is zero at all 56 exposure times. A search for direct citations will miss studies citing only the database as a whole.

Refitted epochs can differ by years at identical orbital phase. For example, the future inferior conjunction near JD 2463317 reported by [Morgan et al. (2025)](#bib-morgan) for HD 148164 b can be brought back to the observing era by subtracting whole periods from each posterior sample. Appendix D gives the 23-cycle calculation for 720,000 samples and a supplementary two-planet mass analysis for the outer planet.
To assess whether a later analysis inherited the offset, one must compare phases for the same type of orbital event using Equation (3).

### 7.2  Using the Revised Catalog

The accompanying `N2K_epoch_review.csv` is indexed by row in M18 Table 4. It lists $T_0$, $T_{\mathrm{A}}$, $T_{\mathrm{B}}$, the shortest phase distance, both profile residuals, single-point omission statistics, and flags for matches to public data products (Table 7).

**Table 7.** Recommendations for the 62 Entries in M18 Table 4

| Test with the public M18 velocities | Count | Recommendation |
| :--- | :--- | :--- |
| Correction favored after every omission | 59 | Use the corrected epoch (origin JD 2440000) with the other elements from the same row.  |
| One omission reverses the ranking | 2 | Smith/Tull velocities favor the correction for HD 79498 b. Check additional historical RVs for HD 219828 c.  |
| Common correction fails | 1 | For HD 207832 b we leave the recommended epoch blank. Check the phase against M18 Figure 41. |

Of the eight entries with $e=0$, the `phase_usage` field flags seven as circular orbits and HD 75898 c as stellar activity. In all eight cases the epoch must be paired with the listed $\omega$. For HD 75898 c it does not represent a planetary periastron. The remaining entries comprise 53 eccentric orbits and the exception HD 207832 b.

The Archive's [composite table](https://doi.org/10.26133/NEA13) lists 32 periastron times attributed to M18. Seven are paired with periods from other sources. In these cases the full set of elements should be taken from a single solution.
For known transiting planets recent photometric ephemerides are preferable. For all five planets in Table 4 the alternative photometric predictions flagged as most precise in our query fall within half a transit duration. Some may incorporate the same timing data.
For Gaia orbits constrained by the old phase, the corrected spectroscopic orbit must be fitted jointly with the epoch astrometry. Simply replacing the epoch leaves the projection parameters tied to the old phase.

Our comparisons refer to public data saved in December 2026. The original selection of velocities and the origin of the HD 207832 b epoch await clarification from the survey team.

### 7.3  Conclusions

The velocities of 49 systems and the model curves published by M18 indicate that the likely origin of the periastron times in Table 4 is JD 2440000, 10,000 days earlier than JD 2450000 in the heading. This origin improves the fit to 61 of 62 signals and the reconstruction of 17 of 18 curves. For HD 207832 b, the sole exception, the epoch inferred from the plotted orbit lies another 67.22 days earlier.

All 53 matching entries in the NASA ephemeris service use the header epochs. The common correction applies to 52.
For 43 TESS transits of five planets, every prediction from the header epochs misses by more than one transit duration. Correcting the epochs brings 38 within half a duration. Accumulated period error accounts for most of the remaining discrepancy in the five transits of HAT-P-4 b.

All 18 matching Gaia DR4 performance verification solutions for 11 systems use the header epochs as external constraints and retain phases close to those inputs.
Even after varying orbital elements within the bounds tested, the ground-based RV residuals for HD 55696 b, HD 148164 b, and HD 79498 b exceed twice those at the corrected phases.
These three systems merit priority in refitting epoch astrometry with corrected spectroscopic orbits.
The joint fit for HD 79498 b gives a mass near $5\,M_{\mathrm{Jup}}$, conditional on the astrometric error model and long-baseline constraints.

Among the 55 works citing M18 that we examined, we found no case in which the offset changed a published physical conclusion.
Before using catalog elements to predict transits or constrain astrometric orbits, we recommend checking the phase against the original velocities and verifying that the epoch, period, and argument of periastron belong to the same solution.

## Data and Code Availability

The file `N2K_epoch_review.csv` lists all 62 entries. The accompanying archive contains derived measurements, diagnostic tables, posterior samples, and code for offline checks. It identifies the original data products distributed separately by their providers.
We reconstructed the six sets of HD 79498 input matrices from archived measurements and catalogs. For the 12 fits in Table C1 we recompute the intervals from final mass samples and the evidences from batch estimates. For Appendix D we recompute the seven sets of outer-planet mass quantiles from saved marginal samples.
The accompanying documentation describes the sources, fields, and scope of these calculations.

## Acknowledgments

The author thanks the observing teams for making their measurements publicly available.
This research has made use of the NASA Exoplanet Archive, which is operated by the California Institute of Technology, under contract with the National Aeronautics and Space Administration under the Exoplanet Exploration Program.

This work has made use of data from the European Space Agency (ESA) mission [Gaia](https://www.cosmos.esa.int/gaia), processed by the Gaia Data Processing and Analysis Consortium ([DPAC](https://www.cosmos.esa.int/web/gaia/dpac/consortium)). Funding for the DPAC has been provided by national institutions, in particular the institutions participating in the Gaia Multilateral Agreement.

The author designed and directed an autonomous AI agent workflow in which GPT-6.3 Astra searched the literature, wrote code, analyzed the data, drafted the manuscript, and translated it into English. The author used Gemini 4 Neon for editorial revisions. The human author takes responsibility for the conclusions of this paper.

## Appendix A  Data Versions, Orbital Calculations, and Catalog Checks

### A.1  Source Tables and Single-point Omissions for HD 79498

We compared the journal versions of the machine-readable [Table 2](https://content.cld.iop.org/journals/1538-3881/156/5/213/revision1/ajaae1f5t2_mrt.txt) and [Table 4](https://content.cld.iop.org/journals/1538-3881/156/5/213/revision1/ajaae1f5t4_mrt.txt) of M18 row by row with CDS/VizieR catalog [J/AJ/156/213](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/AJ/156/213). The periods and epochs agree exactly for all 62 entries.
Of the 5008 measurements of 378 stars in Table 2, we use all 2286 for the 49 systems in Table 4. Although the counts in Tables 2 and 3 differ for 34 systems, we did not attempt to reconstruct the original selection.
Table 1 of [Robertson et al. (2012)](#bib-robertson) gives times as $\mathrm{BJD}-2450000$. We restore full dates using the origin specified for each RV series.

On 2026 December 30–31 we searched the journal record, the preprint, CDS, Crossref update relations, NASA notices, the Gaia known issues, and subsequent literature. We found no public erratum explicitly identifying the 10,000-day offset.

Omitting the Keck/HIRES observation of HD 79498 at JD 2453480.816 leaves rms residuals of 3.31 and $3.56\,\mathrm{m\,s^{-1}}$ for the header and corrected epochs, respectively, reversing their order. Omitting any of the other six observations leaves the corrected epoch preferred.

### A.2  Common Shift, Multiple Signals, and Curve Extraction

For the 40,001 trial shifts in Equation (9) we linearly interpolate each signal on 16,384 uniformly spaced phase points over one period. Direct solutions of Kepler's equation at $\delta=0$ and $+10000$ days agree to better than $2\times10^{-4}$ in relative terms.
The fixed-trend test uses $\ddot v(t-t_{\min})^2/2$ for curvature, with $t_{\min}$ the first observation of each star in M18 Table 2 and time differences in Julian years (365.25 days).
For the alternating subsets we exponentiate the median log residual ratio. This equals the ordinary median for 25 stars and the geometric mean of the middle two values for 24 stars.

For $k$ signals we enumerate all $2^k$ epoch combinations in Section 3.3, giving 128 models over the catalog. At each fixed target epoch we minimize the total residual over the other signals' epoch choices, refitting the offset, slope, and any quadratic term in each case.

We used the upper-panel date ticks and continuous vector paths in 18 time series from the M18 preprint (Section 3.4). Grid lines set the time scale. The file `author_figures.csv` lists pages, trend orders, and point counts.
The number of plotted measurements can differ from that in M18 Table 2. For HD 38801 the plot has 43 points and the table has 32. We correlate model curves only. Path vertices carry no independent observational weight.

### A.3  Activity Correction for HD 207832 and the Gaia RVS Sample

A Keplerian fit to 682 vertices of the model path in M18 Figure 41 yields $T_p=\mathrm{JD}\,2453209.68$.
For Table 2 we first regress the 64 velocities with Ca II H and K indices on $S_{\mathrm{HK}}$ with equal weights. We use the residual velocities to compute the rms for each orbit. In the free orbital fit we add the $4.03\,\mathrm{m\,s^{-1}}$ jitter from M18 Table 3 in quadrature to the individual errors and optimize from eight equally spaced initial phases.

In Section 3.6 we require a valid velocity flag, finite times and velocities, and positive uncertainties. We remove duplicate transit identifiers for each source.
Three of the 16 stars in Table A1 were also used in exploratory work, namely HD 16760, HD 214823, and HD 38801.

**Table A1.** Gaia RVS Tests for Systems with at Least One Signal of $K\ge150\,\mathrm{m\,s^{-1}}$

| Star | $N$ | $\chi^2$ (constant) | $\chi^2$ (header) | $\chi^2$ (corrected) |
| :--- | :--- | :--- | :--- | :--- |
| HD 3404 | 51 | 2564.48 | 7988.66 | 74.89 |
| HD 16760 | 26 | 68.71 | 133.96 | 53.55 |
| HD 17156 | 53 | 82.47 | 143.87 | 59.31 |
| HD 24505 | 37 | 3772.38 | 2791.73 | 252.67 |
| HD 37605 | 19 | 21.51 | 32.52 | 22.19 |
| HD 38801 | 45 | 61.17 | 108.27 | 47.53 |
| HD 86081 | 24 | 17.51 | 26.46 | 17.61 |
| HD 98630 | 41 | 72.39 | 414.17 | 58.86 |
| HD 103459 | 37 | 1319.00 | 3207.65 | 36.25 |
| HD 147506 | 35 | 80.93 | 54.25 | 25.93 |
| HD 148284 | 29 | 147.61 | 569.49 | 28.16 |
| HD 149143 | 45 | 30.76 | 38.15 | 35.86 |
| HD 214823 | 53 | 102.84 | 187.91 | 61.56 |
| HD 217850 | 42 | 47.07 | 67.84 | 36.23 |
| HD 219828 | 31 | 24.96 | 26.46 | 20.12 |
| HIP 14810 | 40 | 81.64 | 198.91 | 39.93 |

*Note.* We subtract the same M18 trend in all three models and fit only one zero point in each. All fits have $N-1$ degrees of freedom. We add no extra noise.

## Appendix B  Transit Times, Time Standards, and Ground-based Tests of Gaia Orbits

### B.1  Ephemeris Queries, Time Conversion, and the Period Error of HAT-P-4 b

We selected M18 entries by bibliographic code `2018AJ....156..213M` in PS snapshots saved on 2026 December 29–30.
The ephemeris service [query](https://exoplanetarchive.ipac.caltech.edu/docs/transit/transit_API.html) with `extended=conf_rv` and `nextTransit=1` returned 7866 rows for 2070 target names at 19:38 UTC on December 29. All 53 entries matched.
Equation (11) with the header epochs reproduces the 53 midpoints to a maximum numerical difference of 0.46 ms. This measures the agreement between calculations. The transit observations test the accuracy of the predictions.

For the five TESS planets we extended the queries at least 13 days beyond the first and last events in each series. We used the 43 times flagged as new measurements in the [timing table](https://github.com/transit-timing/tt/blob/master/3_database/table4.csv) of [Ivshina & Winn (2022)](#bib-ivshina).
Table 4 compares the reported service [field](https://exoplanetarchive.ipac.caltech.edu/docs/transit/transit_parameters.html) `midpointjd` directly with measured $\mathrm{BJD}_{\mathrm{TDB}}$. For HAT-P-3 b the corrected median difference of $-0.002$ hr falls well below our timing allowance and is shown as approximately zero.

For the time-standard check we interpret the service dates as geocentric UTC. To each prediction in both series we add 69.184 s (TT minus UTC in 2017–2020) and the light-time correction $\mathbf{r}_\oplus\cdot\hat{\mathbf{n}}/c$. Here $\mathbf{r}_\oplus$ is Earth's barycentric position from the ERFA routine `epv00`, $\hat{\mathbf{n}}$ is the unit vector toward the target, and $c$ is the speed of light in vacuum. We neglect the millisecond-scale difference between TT and TDB.
The total corrections range from $-247$ to $+386$ s, with no change to the classifications in Section 4.3.

For HAT-P-2 b the measured midpoint of transit 568 is $\mathrm{BJD}_{\mathrm{TDB}}\,2458956.23818$. For HAT-P-4 b we use the reference transit $t_0=\mathrm{BJD}_{\mathrm{TDB}}\,2455584.57238$ of [Kokori et al. (2023)](#bib-kokori). Table B1 separates the contributions to the five timing residuals.

**Table B1.** Contributions to the Timing Residuals of HAT-P-4 b

| Event | Cycle $n$ | $\Delta t_0$ (hr) | $n(P_{\mathrm{B}}-P_{\mathrm{phot}})$ (hr) | Photometric minus observed (hr) |
| :--- | :--- | :--- | :--- | :--- |
| 1203 | 1105 | $-0.562$ | $-5.172$ | $+0.019$ |
| 1204 | 1106 | $-0.562$ | $-5.176$ | $-0.007$ |
| 1207 | 1109 | $-0.562$ | $-5.190$ | $+0.015$ |
| 1208 | 1110 | $-0.562$ | $-5.195$ | $-0.023$ |
| 1209 | 1111 | $-0.562$ | $-5.200$ | $+0.014$ |

*Note.* The last three columns sum to the corrected prediction minus the measured midpoint.

### B.2  Sensitivity of the Ground-based RV Tests

The external-constraint snapshots used in Section 5 contain 546 single-system and 165 multiple-system rows.
Weighted fits use $w_i=(\sigma_i^2+25\,\mathrm{m^2\,s^{-2}})^{-1}$. All held-out errors are unweighted rms values.
A four-day gap threshold divides the 72 velocities of HD 79498 into 44 groups. For HD 207832 it gives 33 groups for all 68 velocities and 31 for the 64 with activity indices.

We tested seven gap thresholds (1, 4, 10, 20, 30, 60, and 90 days) with equal and inverse-variance weights, giving 14 settings for each of 18 solutions, or 252 tests.
The bounded search in Section 5.3 starts at all 27 combinations of lower bound, midpoint, and upper bound in the three dimensions. The lower and upper uncertainties come from the corresponding Gaia catalog fields.
Table B2 lists the six systems with $R_{\mathrm{cv}}\ge2$ for every solution under both weighting schemes at four days.

**Table B2.** Ground-based RV Residual Ratios for Six Systems

| Planet | Solutions | $R_{\mathrm{cv}}$ (4 days, equal) | $R_{\mathrm{cv}}$ (4 days, weighted) | Min. $R_{\mathrm{cv}}$ | $R_{\mathrm{fit}}$ |
| :--- | :--- | :--- | :--- | :--- | :--- |
| HD 55696 b | 3 | 6.91 | 7.03 | 6.86 | 4.75 |
| HD 148164 b | 2 | 3.26 | 3.26 | 3.05 | 2.65 |
| HD 79498 b | 2 | 2.50 | 2.53 | 2.39 | 2.09 |
| HIP 14810 c | 2 | 2.05 | 2.05 | 1.93 | 1.69 |
| HD 211810 b | 1 | 2.47 | 2.49 | 2.40 | 1.51 |
| HD 98736 b | 1 | 2.06 | 2.10 | 1.82 | 1.02 |

*Note.* Each ratio is the minimum over the matching solutions for that system. Column 5 also minimizes over all seven gaps and both weighting schemes.

## Appendix C  Joint Fits and Sensitivity Tests for HD 79498 b

### C.1  CCD Uncertainties and Reference Frame

For HD 79498 (Gaia source `686996756484129664`) we combine 406 along-scan CCD measurements into 46 field-of-view transits. We apply a barycentric correction to the weighted mean time of each transit and use barycentric coordinate time (TCB).
For CCD $k$ within a transit, let $\sigma_{{\mathrm{tot}},k}$ be the total position uncertainty and $\sigma_{{\mathrm{ipd}},k}$ the image parameter determination (IPD) uncertainty. With normalized weights $w_k=\sigma_{{\mathrm{tot}},k}^{-2}/\sum_l\sigma_{{\mathrm{tot}},l}^{-2}$, the two models give identical mean positions but different formal variances,


$$\begin{aligned}
  \sigma_{\mathrm{ind}}^2 &= \left(\sum_k \sigma_{{\mathrm{tot}}, k}^{-2}\right)^{-1},  \\
  \sigma_{\mathrm{shared}}^2 &= \max\!\left(0,\ \sum_k w_k\big(\sigma_{{\mathrm{tot}}, k}^2 - \sigma_{{\mathrm{ipd}}, k}^2\big)\right) + \sum_k w_k^2\sigma_{{\mathrm{ipd}}, k}^2.
\end{aligned} \tag{C1}$$

The shared model treats the variance in excess of the IPD contribution as fully common to all CCDs in a transit, so it does not average down.
In Table C1 we use $\sigma_{\mathrm{shared}}$ for the baseline fit and the fits with correlated noise, no *Hipparcos* data, individual *Hipparcos* scans, or separate Keck zero points. The remaining fit uses $\sqrt{\sigma_{\mathrm{ind}}^2+(0.03\,\mathrm{mas})^2}$.

We adopt $\varpi=20.55$ mas to convert to angular units and correct the local Gaia DR3–DR4 frame offset using median differences for 143 nearby stars with $7\le G<9$.
From the HGCA ([Brandt 2021](#bib-brandt)) proper motion derived from the position difference between missions, we reconstruct the *Hipparcos* position and fit it together with the *Hipparcos* proper motion. We add floors of 0.5 mas in position and $0.25\,\mathrm{mas\,yr^{-1}}$ in proper motion, neglecting correlations between the two covariance blocks.

For the RVs we fit one zero point per instrument and add $5\,\mathrm{m\,s^{-1}}$ in quadrature to the uncertainties. In one test we give Keck data before JD 2453200 a separate zero point.
The correlated-noise fit adds $A^2\exp(-|t_i-t_j|/\tau)\cos(\psi_i-\psi_j)$ to the astrometric covariance, with $A=0.055$ mas and $\tau=90$ days.
The individual-scan fit replaces the HGCA with the *Hipparcos* scans reduced by [van Leeuwen (2007)](#bib-vanleeuwen).

### C.2  Priors, Sequential Monte Carlo, and Results

We condition the mass analysis on the known spectroscopic signal.
For the inner orbit we adopt uniform priors on $P\in[1400,2300]$ days, $e\in[0,0.88]$, $T_p$ between JD 2452450 and 2454250, and $\omega\in[1.6,6.1]$ rad. We use a log-uniform prior on $K\in[7,60]\,\mathrm{m\,s^{-1}}$.
The stellar mass has a normal prior with mean $1.08\,M_\odot$ and standard deviation $0.15\,M_\odot$, truncated to $[0.64,1.56]\,M_\odot$. We take $\cos i$ uniform on $[-1,1]$ and $\Omega$ uniform on $[0,2\pi)$.

For two companions we sum the stellar motions of two Keplerian orbits in Jacobi coordinates. The outer period $P_2\in[3600,73000]$ days and mass $m_2\in[0.1,40]\,M_{\mathrm{Jup}}$ have log-uniform priors. The outer eccentricity is uniform on $[0,0.8]$. The argument of periastron and mean anomaly at J2017.5 are uniform, and the two orbital poles are independent.
We require the inner mass to be below $80\,M_{\mathrm{Jup}}$ and the outer periastron distance to exceed the inner apastron distance by at least two mutual Hill radii.

For each model we run five independent SMC batches of 8192 particles, increasing the likelihood exponent from zero to one. Except at the final step we adapt increments to an incremental effective sample fraction of 0.69. Each systematic resampling is followed by 32 particle updates.
Table C1 summarizes 40,960 final samples per fit for all 12 fits. We average the five evidence estimates before taking the natural logarithm.

**Table C1.** Mass of HD 79498 b and Relative Evidence for a Second Companion

| Data or noise model | One companion | Two companions | $\Delta\ln Z$ |
| :--- | :--- | :--- | :--- |
| Baseline (shared errors and HGCA) | $4.97\ [3.50,\,6.65]$ | $4.88\ [3.36,\,6.60]$ | $-0.7$ |
| Independent errors plus 0.03 mas | $5.01\ [3.87,\,6.28]$ | $4.99\ [3.83,\,6.26]$ | $-0.7$ |
| Correlations between transits | $4.84\ [3.12,\,6.81]$ | $4.75\ [2.97,\,6.74]$ | $-0.7$ |
| Separate early Keck zero point | $4.92\ [3.47,\,6.61]$ | $4.89\ [3.42,\,6.60]$ | $-0.9$ |
| RVs and Gaia astrometry | $4.56\ [3.06,\,6.35]$ | $4.53\ [3.02,\,6.35]$ | $-0.5$ |
| *Hipparcos* scans in place of HGCA | $5.05\ [3.57,\,6.73]$ | $4.93\ [3.41,\,6.65]$ | $-0.7$ |

*Note.* Both mass columns give the median and central 95% credible interval for planet b in $M_{\mathrm{Jup}}$. The last column gives $\ln Z_{\mathrm{two}}-\ln Z_{\mathrm{one}}$.

The five baseline one-companion medians span $4.955$–$4.982\,M_{\mathrm{Jup}}$ ($\ln Z$ from $-53.57$ to $-53.47$). For two companions they span $4.847$–$4.914\,M_{\mathrm{Jup}}$ ($\ln Z$ from $-54.43$ to $-53.87$).
The batch-to-batch variation in median mass is much smaller than the shift on removing *Hipparcos*.
Splitting the Keck zero point shifts the one-companion median period from 1826 to 1941 days, while the median mass changes from 4.97 to $4.92\,M_{\mathrm{Jup}}$. The period is more sensitive than the mass to the treatment of instrumental offsets.

### C.3  Local Fits at Fixed Mass

The comparison in Section 6.3 uses the baseline astrometric model, separate RV zero points for the two instruments, and $M_\star=1.12228\,M_\odot$. We restrict the inner period to 1440–2280 days, eccentricity to 0.02–0.88, and mass to $0.4$–$25\,M_{\mathrm{Jup}}$ or fix it at $2.021894\,M_{\mathrm{Jup}}$. The outer period ranges from 3600 to 40,000 days.

For semimajor axes $a_k$, eccentricities $e_k$, and companion masses $m_k$ ($k=1,2$), the mutual Hill radius is $R_{\mathrm{H}}=\tfrac12(a_1+a_2)[(m_1+m_2)/(3M_\star)]^{1/3}$.
In these units the radial gap is $h=[a_2(1-e_2)-a_1(1+e_1)]/R_{\mathrm{H}}$.
We append $32\min(0,h-2.02)$ to the bounded least-squares residual vector and reject solutions with $h<2$.

Of 150 fits, 119 converged and satisfied the constraints. We recomputed their residuals and restarted the optimization from the best point in each of the four cases.
The two-companion fits give $h=2.020$ with free mass and 2.018 with fixed mass. The reported $\chi^2$ includes only astrometric and RV residuals and excludes the spacing penalty.

## Appendix D  Subsequent Work on HD 148164 and Supplementary Tests

### D.1  Cycle Choice and Covariance for HD 148164 b

The refit of [Morgan et al. (2025)](#bib-morgan) gives an inferior conjunction time $T_c$ near JD 2463317.
Subtracting 23 periods from each of their 720,000 public [posterior samples](https://doi.org/10.5281/zenodo.17161694) gives a conjunction near the observations with median JD 2455761.66, preserving each sample's orbital phase.
For fixed integer $n$,


$$\mathrm{Var}(T_c - nP) = \mathrm{Var}(T_c) + n^2\mathrm{Var}(P) - 2n\,\mathrm{Cov}(T_c, P). \tag{D1}$$

The sample correlation of $T_c$ and $P$ is 0.984. Propagating the covariance gives a standard deviation of 0.47 days for the earlier date. Omitting it gives 3.19 days.

### D.2  Direct RV Test and Mass of the Outer Planet

Using both planets from M18 Table 4 and fitting only a common zero point to the 46 velocities in Table 2, we find that correcting both epochs reduces the equal-weight rms from 38.24 to $5.44\,\mathrm{m\,s^{-1}}$.
Both externally constrained Gaia matches in Section 5 refer to planet b. They give no direct measure of a change in the mass of planet c.

An earlier baseline two-planet fit used these 46 velocities, 70 Gaia positions, and 118 *Hipparcos* scan residuals.
The marginal samples in `pairh_masses.npz` give a median mass of $6.05\,M_{\mathrm{Jup}}$ for planet c, with a central 95% interval of $[4.32,8.23]\,M_{\mathrm{Jup}}$.
The central value is close to $6.0^{+1.4}_{-0.7}\,M_{\mathrm{Jup}}$ in Table A.3 of [Zhang et al. (2026)](#bib-zhang), who report a marginal mode and a 68% highest-density interval. The analyses share some observations.

The file `duo.csv` summarizes this fit and six sensitivity tests (`paircorr`, `pairg`, `pairh`, `pairrv`, `pairsoft`, `pairsolo`, and `pairtight`), each with 24,576 samples.
Median masses for planet c range from 5.51 to $6.17\,M_{\mathrm{Jup}}$. The RV-only fit (`pairrv`) leaves the inclination unconstrained and has a 95% upper endpoint of $22.59\,M_{\mathrm{Jup}}$. All intervals for fits including astrometry lie within $3.98$–$8.55\,M_{\mathrm{Jup}}$ at 95% credibility.
We supply marginal masses for all seven fits. The data favor a phase correction for planet b, while the mass of planet c remains consistent with the literature.

## References

<a id="bib-akeson"></a>
Akeson, R. L., Chen, X., Ciardi, D., et al. 2013, PASP, 125, 989, [doi:10.1086/672273](https://doi.org/10.1086/672273)

<a id="bib-blomme"></a>
Blomme, R., Frémat, Y., Marchal, O., et al. 2026, arXiv e-prints, [arXiv:2612.04042](https://arxiv.org/abs/2612.04042)

<a id="bib-brandt"></a>
Brandt, T. D. 2021, ApJS, 254, 42, [doi:10.3847/1538-4365/abf93c](https://doi.org/10.3847/1538-4365/abf93c)

<a id="bib-christiansen"></a>
Christiansen, J. L., McElroy, D. L., Harbut, M., et al. 2025, PSJ, 6, 186, [doi:10.3847/PSJ/ade3c2](https://doi.org/10.3847/PSJ/ade3c2)

<a id="bib-delmoral"></a>
Del Moral, P., Doucet, A., & Jasra, A. 2006, J. R. Stat. Soc. B, 68, 411, [doi:10.1111/j.1467-9868.2006.00553.x](https://doi.org/10.1111/j.1467-9868.2006.00553.x)

<a id="bib-eastman"></a>
Eastman, J., Siverd, R., & Gaudi, B. S. 2010, PASP, 122, 935, [doi:10.1086/655938](https://doi.org/10.1086/655938)

<a id="bib-gaia"></a>
Gaia Collaboration, Prusti, T., de Bruijne, J. H. J., et al. 2016, A&A, 595, A1, [doi:10.1051/0004-6361/201629272](https://doi.org/10.1051/0004-6361/201629272)

<a id="bib-gaiarel"></a>
Gaia Collaboration, Brown, A. G. A., Vallenari, A., Sahlmann, J., et al. 2026a, arXiv e-prints, [arXiv:2612.06191](https://arxiv.org/abs/2612.06191)

<a id="bib-gaiaexo"></a>
Gaia Collaboration, Sozzetti, A., Pinamonti, M., Abbas, U., et al. 2026b, arXiv e-prints, [arXiv:2612.15775](https://arxiv.org/abs/2612.15775)

<a id="bib-hernandez"></a>
Hernández, J., Lindegren, L., Klioner, S., et al. 2026, arXiv e-prints, [arXiv:2612.03167](https://arxiv.org/abs/2612.03167)

<a id="bib-ivshina"></a>
Ivshina, E. S., & Winn, J. N. 2022, ApJS, 259, 62, [doi:10.3847/1538-4365/ac545b](https://doi.org/10.3847/1538-4365/ac545b)

<a id="bib-kokori"></a>
Kokori, A., Tsiaras, A., Edwards, B., et al. 2023, ApJS, 265, 4, [doi:10.3847/1538-4365/ac9da4](https://doi.org/10.3847/1538-4365/ac9da4)

<a id="bib-ment"></a>
Ment, K., Fischer, D. A., Bakos, G., Howard, A. W., & Isaacson, H. 2018, AJ, 156, 213, [doi:10.3847/1538-3881/aae1f5](https://doi.org/10.3847/1538-3881/aae1f5)

<a id="bib-morgan"></a>
Morgan, M., Bowler, B. P., Tran, Q. H., et al. 2025, ApJS, 280, 76, [doi:10.3847/1538-4365/adf55d](https://doi.org/10.3847/1538-4365/adf55d)

<a id="bib-rafi"></a>
Rafi, S. A., Nugroho, S. K., Tamura, M., Nortmann, L., & Sánchez-López, A. 2024, AJ, 168, 106, [doi:10.3847/1538-3881/ad5be9](https://doi.org/10.3847/1538-3881/ad5be9)

<a id="bib-robertson"></a>
Robertson, P., Endl, M., Cochran, W. D., et al. 2012, ApJ, 749, 39, [doi:10.1088/0004-637X/749/1/39](https://doi.org/10.1088/0004-637X/749/1/39)

<a id="bib-russell"></a>
Russell, S. 2026, Audit of Gaia DR4 Radial-Velocity-Constrained Single-Planet Orbits: An Index-Shift Bug in the Converter, Negative-Mass Overflows, 3D Masses and Tentative Misalignments (AS-033), v1.1.0, Zenodo, [doi:10.5281/zenodo.25017552](https://doi.org/10.5281/zenodo.25017552)

<a id="bib-vanleeuwen"></a>
van Leeuwen, F. 2007, Hipparcos, the New Reduction of the Raw Data (Dordrecht: Springer), [doi:10.1007/978-1-4020-6342-8](https://doi.org/10.1007/978-1-4020-6342-8)

<a id="bib-zhang"></a>
Zhang, J., Thompson, W., Morgan, M., et al. 2026, arXiv e-prints, [arXiv:2612.36627v1](https://arxiv.org/abs/2612.36627v1)
