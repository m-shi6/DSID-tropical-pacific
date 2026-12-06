# Dynamical Systems Analysis and Statistical Tests for DSID over the Tropical Pacific

MATLAB code accompanying the manuscript

> **On the sensitivity of the instantaneous dimension of dynamical systems and its insights on sea surface temperature anomaly field over the tropical Pacific**
> Ming Shi et al., *Nonlinear Processes in Geophysics* (discussion preprint: egusphere-2026-1376).

The repository provides the dynamical systems (DS) routine that computes the instantaneous dimension (DSID) and instantaneous persistence, together with the null-hypothesis moving block bootstrap (H0 MBB) significance tests, the Hall–Horowitz–Jing block-length rule, and the moving t-test used to assess the pre-/post-2007 changes over the four Niño regions (Niño 1+2, Niño 3, Niño 3.4, Niño 4). The computed daily DSID series for all four regions are included.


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

Four column vectors, each of length 13870 (daily values, 1982–2019; 365-day calendar with leap days removed):

| Variable | DSID series |
|---|---|
| `d1_SST_Nino12` | Niño 1+2 |
| `d1_SST_Nino3`  | Niño 3 |
| `d1_SST_Nino34` | Niño 3.4 |
| `d1_SST_Nino4`  | Niño 4 |

## Quick start

### 1. Compute DSID and persistence from an SSTA field

```matlab
% Field: lon-by-lat-by-time 3-D array (NaNs allowed); 0.98 = extremal quantile
[d, theta] = dynamical_parameters(Field, 0.98);
```

### 2. H0 moving block bootstrap test

```matlab
load('data_SSTA_d.mat');
x  = d1_SST_Nino3;     % one regional DSID column
n1 = (2007-1982)*365;  % observations before the 2007 breakpoint (365-day calendar; leap days removed) = 9125
B  = 10000;            % bootstrap replicates
ci = 0.999;            % significance level (alpha = 1 - ci = 0.001)

[mean_sig, var_sig, blockLen, stats] = mbb_h0_diff_ci(x, n1, [], B, ci);

mean_sig               % [hMean, pMean, H0 lower, H0 upper, observed mean difference]
var_sig                % [hVar,  pVar,  H0 lower, H0 upper, observed variance difference]
stats.pMean            % bootstrap p-value for the mean difference
stats.pVar             % bootstrap p-value for the variance difference
```

A difference is flagged `h = 1` when its bootstrap p-value is below `alpha = 1 - ci` (`ci = 0.999` gives `alpha = 0.001`).

`mbb_h0_diff_ci` calls the separate `bstar_hhj` function: when no block length is supplied (`blockLen = []`), `bstar_hhj` is invoked on the H0 series to select the optimal block length by the Hall–Horowitz–Jing rule, separately for the mean and the variance tests. If a block length is supplied, it is used directly and `bstar_hhj` is not called.

### 3. Moving t-test

```matlab
% Moving t-test on the annually averaged DSID with a 6-year window
[ t, ttest ] = MovingT_Tset(annualDSID, 6);
```

## Data

The DSID series are computed from the daily NOAA Optimum Interpolation Sea Surface Temperature (OISST v2.1) analysis; the optimum-interpolation blending procedure is described in Reynolds et al. (2007) and Banzon et al. (2016). The dataset is publicly available from NOAA NCEI and is cited as Huang et al. (2020) through the persistent DOI:

[10.25921/RE9P-PT57](https://doi.org/10.25921/RE9P-PT57)


## License

The code is released under the [MIT License](LICENSE).

## References

- Faranda, D., Messori, G., and Vannitsem, S. (2019). Attractor dimension of time-averaged climate observables: insights from a low-order ocean-atmosphere model, Tellus A, 71, 1554413.
- Messori, G., Caballero, R., and Faranda, D. (2017). A dynamical systems approach to studying midlatitude weather extremes, Geophysical Research Letters, 44, 3346–3354.
- Künsch, H. R. (1989). The jackknife and the bootstrap for general stationary observations. Annals of Statistics, 17(3), 1217–1241.
- Hall, P., Horowitz, J. L., and Jing, B. Y. (1995). On blocking rules for the bootstrap with dependent data. Biometrika, 82, 561–574.
- Fu, C., and Wang, Q. (1992). The definition and detection of the abrupt climatic change, Chin. J. Atmos. Sci., 16, 482–493.
- Xiao, D., and Li, J. (2007). Spatial and temporal characteristics of the decadal abrupt changes of global atmosphere-ocean system in the 1970s, J. Geophys. Res., 112, D24S22.
- Banzon, V., Smith, T. M., Chin, T. M., Liu, C., and Hankins, W. (2016). A long-term record of blended satellite and in situ sea-surface temperature for climate monitoring, modeling and environmental studies. *Earth System Science Data*, 8, 165–176.
- Reynolds, R. W., Smith, T. M., Liu, C., Chelton, D. B., Casey, K. S., and Schlax, M. G. (2007). Daily high-resolution-blended analyses for sea surface temperature. *Journal of Climate*, 20, 5473–5496.
- Huang, B., Liu, C., Banzon, V. F., Freeman, E., Graham, G., Hankins, W., Smith, T. M., and Zhang, H.-M. (2020). NOAA 0.25-degree Daily Optimum Interpolation Sea Surface Temperature (OISST), Version 2.1. NOAA National Centers for Environmental Information. https://doi.org/10.25921/RE9P-PT57
