# Dynamical Systems Analysis and Statistical Tests for DSID over the Tropical Pacific

MATLAB code accompanying the manuscript

> **On the sensitivity of the instantaneous dimension of dynamical systems and its insights on sea surface temperature anomaly field over the tropical Pacific**
> Ming Shi et al., *Nonlinear Processes in Geophysics* (discussion preprint: egusphere-2026-1376).

The repository provides the dynamical systems (DS) routine that computes the instantaneous dimension (DSID) and instantaneous persistence, together with the null-hypothesis moving block bootstrap (H0 MBB) significance tests, the Hall–Horowitz–Jing block-length rule, and the moving t-test used to assess the pre-/post-2007 changes over the four Niño regions (Niño 1+2, Niño 3, Niño 3.4, Niño 4). The computed daily DSID series for all four regions are included.

## Main finding

The post-2007 decrease in DSID is statistically significant in the central and western Pacific (Niño 3, Niño 3.4, Niño 4) but **not** significant in the easternmost Niño 1+2 region at the 0.001 level, consistent with the visual impression in Fig. 1 of the paper.

## Repository layout

All functions are in the root directory and resolve directly from the working folder.

```
.
├── README.md
├── LICENSE                  # MIT License
├── dynamical_parameters.m   # DS method: instantaneous dimension (DSID) and persistence
├── mbb_h0_diff_ci.m         # H0 moving block bootstrap tests (mean and variance differences)
├── bstar_hhj.m              # Hall–Horowitz–Jing (1995) optimal MBB block length
├── MovingT_Tset.m           # Moving t-test for change-point detection
└── data_SSTA_d.mat          # Computed daily DSID series for the four Niño regions
```

### Contents of `data_SSTA_d.mat`

Four column vectors, each of length 13870 (daily values, 1982–2019):

| Variable | DSID series |
|---|---|
| `d1_SST_Nino12` | Niño 1+2 |
| `d1_SST_Nino3`  | Niño 3 |
| `d1_SST_Nino34` | Niño 3.4 |
| `d1_SST_Nino4`  | Niño 4 |

## Requirements

- MATLAB (developed on R2020b or later).
- The Statistics and Machine Learning Toolbox is used for `quantile`, `std`, `var` and `tinv`; these are standard MATLAB/Statistics Toolbox functions. The H0 MBB routine itself implements percentile interpolation internally and needs no extra toolbox.

## Quick start

Open MATLAB with this folder as the current working directory.

### 1. Compute DSID and persistence from a SSTA field

```matlab
% Field: lon-by-lat-by-time 3-D array (NaNs allowed); 0.98 = extremal quantile
[d, theta] = dynamical_parameters(Field, 0.98);
```

### 2. H0 moving block bootstrap test

```matlab
load('data_SSTA_d.mat');
x  = d1_SST_Nino3;     % one regional DSID column
n1 = 9131;             % number of observations before the 2007 breakpoint
B  = 10000;            % bootstrap replicates

[mean_sig, var_sig, blockLen, stats] = mbb_h0_diff_ci(x, n1, [], B, 0.999);

mean_sig               % [hMean, pMean, H0 lower, H0 upper, observed mean difference]
var_sig                % [hVar,  pVar,  H0 lower, H0 upper, observed variance difference]
stats.pMean            % bootstrap p-value for the mean difference
stats.pVar             % bootstrap p-value for the variance difference
```

A difference is flagged `h = 1` when its bootstrap p-value is below `alpha = 1 - ci` (`ci = 0.999` gives `alpha = 0.001`).

### 3. Block length and moving t-test

```matlab
L = bstar_hhj(x);                 % HHJ optimal block length for a stationary series

% Moving t-test on the annually averaged DSID with a 6-year window
[ t, tCrit ] = MovingT_Tset(annualDSID, 6);
```

## Methods notes

- **Dynamical systems method.** For every time point the negative log Euclidean distance to all other states is computed; the inverse scale parameter of the generalized Pareto fit to the upper tail gives the instantaneous dimension `d`, and the Sueveges extremal estimator gives the instantaneous persistence `theta` (Faranda et al., 2019).
- **H0 MBB.** Each segment is centred to its own mean (and, for the variance test, standardised to unit variance), the whole series is resampled under the null, and a two-sided bootstrap p-value is computed. The observed variance difference is divided by the pooled variance before being compared with the null statistics. Block length is selected on the null-transformed series so the breakpoint shift is not mistaken for long-range dependence.
- **Moving t-test.** A sliding two-sample t-statistic scans candidate breakpoints; a change point is identified where the absolute statistic peaks and exceeds the two-sided 0.01 critical value. In Niño 3, 3.4 and 4 the global extremum occurs at 2007, whereas Niño 1+2 shows no significant breakpoint.

## Data

The DSID series are computed from the daily NOAA Optimum Interpolation Sea Surface Temperature (OISST v2.1) analysis (Reynolds et al., 2007; Banzon et al., 2016), available from NOAA NCEI:

<https://www.ncei.noaa.gov/access/metadata/landing-page/bin/iso?id=gov.noaa.ncdc:C01606>

Data DOI: [10.25921/RE9P-PT57](https://doi.org/10.25921/RE9P-PT57).

## Citation

The first archived release is available on Zenodo (https://doi.org/10.5281/zenodo.24865390). A new release that matches this updated code set will be archived and its DOI added here.

## License

The code is released under the [MIT License](LICENSE).

## References

- Faranda, D., Messori, G., and Vannitsem, S. (2019). Attractor dimension of time-averaged climate observables: insights from a low-order ocean-atmosphere model. *Tellus A*, 71, 1554413. https://doi.org/10.1080/16000870.2018.1554413
- Hall, P., Horowitz, J. L., and Jing, B. Y. (1995). On blocking rules for the bootstrap with dependent data. *Biometrika*, 82, 561–574. https://doi.org/10.1093/biomet/82.3.561
- Künsch, H. R. (1989). The jackknife and the bootstrap for general stationary observations. *Annals of Statistics*, 17, 1217–1241. https://doi.org/10.1214/aos/1176347265
- Fu, C., and Wang, Q. (1992). The definition and detection of the abrupt climatic change. *Chinese Journal of Atmospheric Sciences*, 16, 482–493. https://doi.org/10.3878/j.issn.1006-9895.1992.04.11
- Xiao, D., and Li, J. (2007). Spatial and temporal characteristics of the decadal abrupt changes of the global atmosphere–ocean system in the 1970s. *Journal of Geophysical Research*, 112, D24S22. https://doi.org/10.1029/2007JD008956
- Banzon, V., Smith, T. M., Chin, T. M., Liu, C., and Hankins, W. (2016). A long-term record of blended satellite and in situ sea-surface temperature for climate monitoring, modeling and environmental studies. *Earth System Science Data*, 8, 165–176. https://doi.org/10.5194/essd-8-165-2016
- Reynolds, R. W., Smith, T. M., Liu, C., Chelton, D. B., Casey, K. S., and Schlax, M. G. (2007). Daily high-resolution-blended analyses for sea surface temperature. *Journal of Climate*, 20, 5473–5496. https://doi.org/10.1175/2007JCLI1824.1
