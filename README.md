# H0 Moving Block Bootstrap and Change-Point Tests for DSID over the Tropical Pacific

MATLAB code accompanying the manuscript

> **On the sensitivity of the instantaneous dimension of dynamical systems and its insights on sea surface temperature anomaly field over the tropical Pacific**
> Ming Shi et al., *Nonlinear Processes in Geophysics* (discussion preprint: egusphere-2026-1376).

The repository provides the null-hypothesis moving block bootstrap (H0 MBB) significance tests, the non-centred percentile interval version, a nonparametric change-point test, and the effect-size routine used to assess the pre-/post-2007 changes in the dynamical-system instantaneous dimension (DSID) over the four Niño regions (Niño 1+2, Niño 3, Niño 3.4, Niño 4).

## Main finding

The post-2007 decrease in DSID is statistically significant in the central and western Pacific (Niño 3, Niño 3.4, Niño 4) but **not** significant in the easternmost Niño 1+2 region at the 0.001 level, consistent with the visual impression in Fig. 1 of the paper.

## Repository layout

All MATLAB functions live in the root directory so they can be called directly from the working folder without a path setup.

```
.
├── README.md
├── LICENSE                       # MIT License
├── bstar_hhj.m                   # Hall–Horowitz–Jing (1995) optimal block length
├── mbb_resample.m                # Generic moving block bootstrap resampling
├── mbb_diff_ci.m                 # Non-centred percentile intervals (separate-segment MBB)
├── mbb_diff_ci_h0.m              # Centred H0 MBB tests (bootstrap p-values)
├── mbb_summary.m                 # Batch driver for all regional DSID columns
├── cohens_d.m                    # Cohen's d and Hedges' g effect sizes
├── pettitt_test.m                # Pettitt (1979) nonparametric change-point test
├── dsid_series_example.csv       # Synthetic example DSID series (same format as the real data)
├── verify_perc.py                # Python checks for the percentile routines
├── verify_perc2.py
├── verify_pettitt.py             # Python check for the Pettitt test
└── verify_var_diff.py            # Python check for the variance-difference statistic
```

## Requirements

- MATLAB (developed on R2020b or later; no toolbox is required for the core MBB routines).
- The Statistics and Machine Learning Toolbox is used only for the optional Mann–Whitney auxiliary check inside `mbb_summary.m`; the code degrades gracefully when it is absent.
- The `verify_*.py` scripts need Python 3 with NumPy.

## Quick start

Open MATLAB with this folder as the current working directory (all functions are in the root and will resolve automatically).

### 1. H0 moving block bootstrap test (the main result)

Centres each segment to its own mean (and, for the variance test, standardises each segment to unit variance), resamples the whole series under the null, and returns two-sided bootstrap p-values. The test level is `alpha = 1 - ci` (`ci = 0.999` gives `alpha = 0.001`).

```matlab
T = readtable('dsid_series_example.csv');
x = T.Nino3;                 % one regional DSID column
n1 = 9131;                   % number of observations before the breakpoint
B  = 10000;                  % bootstrap replicates

[hMean, hVar, blockLen, stats] = mbb_diff_ci_h0(x, n1, [], B, 0.999, 1);

hMean          % [h, H0 lower, H0 upper, observed mean difference]
hVar           % [h, H0 lower, H0 upper, observed variance difference]
stats.pMean    % bootstrap p-value for the mean difference
stats.pVar     % bootstrap p-value for the variance difference
```

### 2. Non-centred percentile intervals

For interval estimation rather than hypothesis testing. The two segments are resampled separately and a difference is flagged significant when its percentile interval excludes zero.

```matlab
[mean_sig, var_sig, blockLen, stats] = mbb_diff_ci(x, n1, [], B, 0.999, 1);
```

### 3. Batch summary for every region

```matlab
S = mbb_summary('dsid_series_example.csv', struct( ...
        'bpYear', 2007, 'ci', 0.999, 'nBoot', 10000, ...
        'outCsv', 'mbb_summary.csv'));
disp(S);
```

### 4. Change-point and effect-size checks

```matlab
[tau, K, p, h] = pettitt_test(x, 0.01);          % Pettitt change point
[d, g, sp]     = cohens_d(x(1:n1), x(n1+1:end)); % Cohen's d / Hedges' g
```

## Methods notes

- **Block length.** When no block length is supplied it is selected on the resampled series by the Hall–Horowitz–Jing (1995) rule (`bstar_hhj.m`). Under the null transformation the breakpoint-induced mean shift is removed first, so the block length reflects the genuine serial dependence rather than the non-stationarity.
- **Mean test.** Each segment is centred to its own mean; the whole series is then MBB-resampled and the after − before mean difference is recorded, giving `pMean = P(|d_H0| >= |d_obs|)`.
- **Variance test.** Each segment is standardised to zero mean and unit variance under H0. The observed variance difference is divided by the pooled standard deviation (`vp`) so it is compared on the same scale as the null statistics, giving `pVar = P(|dv_H0| >= |obsVarDiff / vp|)`.
- **Why H0 MBB.** Resampling under an explicitly imposed null, together with studentisation, calibrates the type-I error and avoids the under-dispersed reference distribution of an uncentred bootstrap (Hall and Wilson, 1991). Using 10,000 replicates at `alpha = 0.001` provides adequate p-value resolution.

## Data

The DSID series are computed from the daily NOAA Optimum Interpolation Sea Surface Temperature (OISST v2.1) analysis (Reynolds et al., 2007; Banzon et al., 2016), available from NOAA NCEI:

<https://www.ncei.noaa.gov/access/metadata/landing-page/bin/iso?id=gov.noaa.ncdc:C01606>

Data DOI: [10.25921/RE9P-PT57](https://doi.org/10.25921/RE9P-PT57).

The bundled `dsid_series_example.csv` is a **synthetic** series provided only to demonstrate the workflow and file format; it is not the observational data used in the paper.

## Citation

Please cite both the paper and this archived code repository. A Zenodo DOI for the code is generated after the first release and will be inserted here and in the reference list of the manuscript.

## License

The code is released under the [MIT License](LICENSE).

## References

- Hall, P., Horowitz, J. L., and Jing, B. Y. (1995). On blocking rules for the bootstrap with dependent data. *Biometrika*, 82, 561–574. https://doi.org/10.1093/biomet/82.3.561
- Hall, P., and Wilson, S. R. (1991). Bootstrap guidelines for bootstrap hypothesis testing. *Biometrics*, 47(2), 757–762. https://doi.org/10.2307/2532163
- Künsch, H. R. (1989). The jackknife and the bootstrap for general stationary observations. *Annals of Statistics*, 17, 1217–1241. https://doi.org/10.1214/aos/1176347265
- Pettitt, A. N. (1979). A non-parametric approach to the change-point problem. *Applied Statistics*, 28(2), 126–135.
- Banzon, V., Smith, T. M., Chin, T. M., Liu, C., and Hankins, W. (2016). A long-term record of blended satellite and in situ sea-surface temperature for climate monitoring, modeling and environmental studies. *Earth System Science Data*, 8, 165–176. https://doi.org/10.5194/essd-8-165-2016
- Reynolds, R. W., Smith, T. M., Liu, C., Chelton, D. B., Casey, K. S., and Schlax, M. G. (2007). Daily high-resolution-blended analyses for sea surface temperature. *Journal of Climate*, 20, 5473–5496. https://doi.org/10.1175/2007JCLI1824.1
