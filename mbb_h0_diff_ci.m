function [mean_sig, var_sig, blockLenUsed, stats] = mbb_h0_diff_ci(x, n1, blockLen, nBoot, ci, seed)
%MBB_H0_DIFF_CI  H0 moving-block-bootstrap tests of equal means and equal variances
%             befor and after a fixed breakpoint of time series; significance judged 
%             against the level ci.
%
%   Note:
%   Under H0 the two segments are exchangeable. H0 pseudo-series are generated
%   by the moving block bootstrap (Kunsch, 1989) after removing the segment
%   difference, and the after - before statistic is recorded on each replicate.
%   A two-sided bootstrap p-value is computed internally; the difference is
%   flagged significant (h = 1) when this p-value is below alpha = 1 - ci
%   (ci = 0.95 => alpha = 0.05; ci = 0.99 => alpha = 0.01).The output vectors 
%   contain the significance flag, the acceptance-region bounds under the null 
%   hypothesis (H0), and the observed differences of the original time series.
%
%   Mean test: H0 series centres each segment to its own mean (variance and
%   dependence kept); statistic = mean_after - mean_before.
%
%   Variance test: H0 series standardises each segment to zero mean and unit
%   variance; statistic = variance_after - variance_before (centred at 0
%   under H0). To keep the observed difference on the same scale as the H0
%   bootstrap distribution, the observed difference is divided by the pooled
%   variance when forming the bootstrap p-value; the raw variance difference
%   va - vb is still reported in var_sig for description.
%
%   Syntax:
%       [mean_sig, var_sig, blockLenUsed, stats] = mbb_h0_diff_ci(x, n1)
%       [...] = mbb_h0_diff_ci(x, n1, blockLen, nBoot, ci, seed)
%
%   Inputs:
%       x        - n-by-1 full observed series, ordered in time
%       n1       - number of before observations; breakpoint between n1 and n1+1
%       blockLen - optional fixed block length; empty = HHJ  method(1995) 
%       nBoot    - number of bootstrap replicates B (default 1000)
%       ci       - test level (default 0.95); alpha = 1 - ci
%       seed     - optional integer random seed for reproducibility
%
%   Outputs:
%       mean_sig     - [hMean, meanLo, meanHi, obsMeanDiff]
%       var_sig      - [hVar,  varLo,  varHi,  obsVarDiff]
%         hMean/hVar   - 1 if bootstrap p < alpha, else 0
%         meanLo/meanHi- H0 acceptance-region bounds for the mean difference
%                        (percentiles alpha/2 and 1-alpha/2 of the H0 distribution)
%         varLo/varHi  - H0 acceptance-region bounds for the variance difference
%         obsMeanDiff  - observed after - before mean difference
%         obsVarDiff   - observed after - before variance difference (descriptive)
%       blockLenUsed - block length used for the mean test (HHJ method)
%       stats        - struct (see below)
%
%   stats fields:
%       nBefore, nAfter
%       meanBefore, meanAfter, obsMeanDiff, bootMean, bootSE, pMean, sigMean
%       varBefore, varAfter, obsVarDiff, obsVarDiffNorm, bootVarMean, bootVarSE,
%       pVar, sigVar, blockLenMean, blockLenVar
%
%   References:
%       [1]Kunsch, H. R. (1989). The jackknife and the bootstrap for general
%           stationary observations. Annals of Statistics, 17(3), 1217-1241.
%       [2]Hall, P., Horowitz, J. L., & Jing, B. Y. (1995). On blocking rules for
%           the bootstrap with dependent data. Biometrika, 82, 561-574.

x = x(:);
n = length(x);
seed = [];
blockLen = [];
if nargin < 3 || isempty(blockLen), blockLen = []; end
if nargin < 4 || isempty(nBoot),    nBoot    = 1000; end
if nargin < 5 || isempty(ci),       ci       = 0.95;  end
if nargin < 6, seed = []; end
if ~isempty(seed), rng(seed); end

if n1 < 1 || n1 >= n
    error('n1 must be between 1 and n-1 (breakpoint inside the series).');
end
alpha = 1 - ci;

xb = x(1:n1);
xa = x(n1+1:n);
n2 = n - n1;
mb = mean(xb);  ma = mean(xa);
vb = var(xb);   va = var(xa);
obsMeanDiff = ma - mb;
obsVarDiff  = va - vb;

% Pooled variance: equal-variance reference scale for the variance-difference
% statistic. The observed difference is divided by this scale before being
% compared with the H0 bootstrap distribution.
vp = ((n1 - 1) * vb + (n2 - 1) * va) / (n1 + n2 - 2);
if vp < eps, vp = eps; end
obsVarDiffNorm = obsVarDiff / vp;

% ---------- Mean test: H0 series centred to each segment's own mean ----------
xH0m = x;
xH0m(1:n1)   = xH0m(1:n1)   - mb;
xH0m(n1+1:n) = xH0m(n1+1:n) - ma;

if isempty(blockLen)
    blockLenMean = bstar_hhj(xH0m);
else
    blockLenMean = blockLen;
end
blockLenMean = max(1, min(round(blockLenMean), n));
blockLenUsed = blockLenMean;

[dmH0, ~] = resample_h0(xH0m, n1, blockLenMean, nBoot);
rr = sum(abs(dmH0) >= abs(obsMeanDiff));
pMean = (rr+1)/(nBoot+1);
hMean = double(pMean < alpha);

meanLo = local_prctile(dmH0, 100 * alpha / 2);
meanHi = local_prctile(dmH0, 100 * (1 - alpha / 2));

% ---------- Variance test: H0 series standardised to unit scale ----------
sb = std(xb); sa = std(xa);
if sb < eps, sb = 1; end
if sa < eps, sa = 1; end
xH0v = [(xb - mb) / sb; (xa - ma) / sa];

if isempty(blockLen)
    blockLenVar = bstar_hhj(xH0v);
else
    blockLenVar = blockLen;
end
blockLenVar = max(1, min(round(blockLenVar), n));

[~, dvH0] = resample_h0(xH0v, n1, blockLenVar, nBoot);
rr2 = sum(mean(abs(dvH0) >= abs(obsVarDiffNorm)));
pVar = (rr2+1)/(nBoot+1);
hVar = double(pVar < alpha);

varLo = local_prctile(dvH0, 100 * alpha / 2);
varHi = local_prctile(dvH0, 100 * (1 - alpha / 2));

mean_sig = [hMean, pMean, meanLo, meanHi, obsMeanDiff];
var_sig  = [hVar, pVar, varLo,  varHi,  obsVarDiff];

stats = struct( ...
    'nBefore',        n1, ...
    'nAfter',         n2, ...
    'meanBefore',     mb, ...
    'meanAfter',      ma, ...
    'obsMeanDiff',    obsMeanDiff, ...
    'bootMean',       mean(dmH0), ...
    'bootSE',         std(dmH0), ...
    'pMean',          pMean, ...
    'sigMean',        hMean, ...
    'varBefore',      vb, ...
    'varAfter',       va, ...
    'obsVarDiff',     obsVarDiff, ...
    'obsVarDiffNorm', obsVarDiffNorm, ...
    'bootVarMean',    mean(dvH0), ...
    'bootVarSE',      std(dvH0), ...
    'pVar',           pVar, ...
    'sigVar',         hVar, ...
    'blockLenMean',   blockLenMean, ...
    'blockLenVar',    blockLenVar);

% end

% ===================== local functions =====================

function [dm, dv] = resample_h0(x, n1, L, nBoot)
% Whole-series MBB on an H0 series; per-replicate mean diff and variance diff.
n = length(x);
nBlocks = ceil(n / L);
nStart  = n - L + 1;

dm = zeros(nBoot, 1);
dv = zeros(nBoot, 1);

for b = 1:nBoot
    starts = randi(nStart, nBlocks, 1);
    blocks = zeros(nBlocks, L);
    for k = 1:nBlocks
        blocks(k, :) = x(starts(k):starts(k) + L - 1)';
    end
    pseudo = reshape(blocks', 1, []);
    pseudo = pseudo(1:n);

    pb = pseudo(1:n1);
    pa = pseudo(n1+1:n);
    dm(b) = mean(pa) - mean(pb);
    dv(b) = var(pa)  - var(pb);
end
end

function q = local_prctile(v, p)
% Percentile with linear interpolation (no Statistics Toolbox required).
v = v(~isnan(v));
v = sort(v(:));
m = numel(v);
if m == 0
    q = NaN;
    return;
end
if m == 1
    q = v(1);
    return;
end
idx = (p / 100) * (m - 1) + 1;
loIdx = floor(idx);
hiIdx = ceil(idx);
if loIdx == hiIdx
    q = v(loIdx);
else
    q = v(loIdx) + (idx - loIdx) * (v(hiIdx) - v(loIdx));
end
end
end
