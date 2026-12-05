function [mean_sig, var_sig, blockLenUsed, stats] = mbb_diff_ci(x, n1, blockLen, nBoot, ci, seed)
%MBB_DIFF_CI  Non-centred (percentile) block-bootstrap intervals for the
%             after - before differences in mean and in variance at a fixed
%             breakpoint; significance judged by whether the interval excludes 0.
%
%   No null transformation is applied, so the bootstrap distribution is
%   centred on the OBSERVED difference. Each of the two segments is resampled
%   SEPARATELY with the moving block bootstrap (Kunsch, 1989), within-segment
%   serial dependence is preserved, and the after - before difference is
%   recomputed on every replicate. The (1-ci) percentile interval of that
%   distribution is formed, and the difference is flagged significant (h = 1)
%   when the interval excludes zero.
%
%   Why the segments are resampled separately: resampling the whole series as
%   one unit shuffles blocks across the breakpoint, so the replicate no longer
%   contains the pre-2007 values before and the post-2007 values after. The
%   resulting distribution collapses onto zero regardless of the observed
%   difference, which makes a non-centred interval meaningless. The centred
%   null test does not have this problem (under H0 the two segments are
%   exchangeable), which is why mbb_diff_ci_h0.m can resample the whole series;
%   a percentile interval cannot.
%
%   Mean statistic     : after - before mean difference      (null value 0)
%   Variance statistic : after - before variance difference  (null value 0)
%
%   Note on the criterion: "interval excludes the null value" is the standard
%   duality between a (1-ci) confidence interval and a two-sided test at level
%   alpha = 1 - ci, exact when the bootstrap distribution is symmetric about
%   the observed difference. For strongly skewed distributions the percentile
%   interval can disagree with a test built on a centred null distribution;
%   mbb_diff_ci_h0.m implements that alternative.
%
%   Syntax:
%       [mean_sig, var_sig, blockLenUsed, stats] = mbb_diff_ci(x, n1)
%       [...] = mbb_diff_ci(x, n1, blockLen, nBoot, ci, seed)
%
%   Inputs:
%       x        - n-by-1 full observed series, ordered in time
%       n1       - number of before observations; breakpoint between n1 and n1+1
%       blockLen - optional fixed block length for BOTH segments; empty =
%                  Hall-Horowitz-Jing (1995) applied to each segment separately
%       nBoot    - number of bootstrap replicates B (default 1000)
%       ci       - interval level (default 0.95); alpha = 1 - ci
%       seed     - optional integer random seed for reproducibility
%
%   Outputs:
%       mean_sig     - [hMean, meanLo, meanHi, obsMeanDiff]
%       var_sig      - [hVar,  varLo,  varHi,  obsVarDiff]
%         hMean/hVar   - 1 if the percentile interval excludes 0, else 0
%         meanLo/meanHi- percentiles alpha/2 and 1-alpha/2 of the bootstrap
%                        distribution of the mean difference
%         varLo/varHi  - same for the variance difference
%         obsMeanDiff  - observed after - before mean difference
%         obsVarDiff   - observed after - before variance difference
%       blockLenUsed - block length used for the before segment
%       stats        - struct (see below)
%
%   stats fields:
%       nBefore, nAfter, meanBefore, meanAfter, obsMeanDiff
%       bootMean, bootSE, pMeanPerc, sigMean
%       varBefore, varAfter, obsVarDiff
%       bootVarMean, bootVarSE, pVarPerc, sigVar
%       blockLenBefore, blockLenAfter, centred
%
%   References:
%       Kunsch, H. R. (1989). The jackknife and the bootstrap for general
%           stationary observations. Annals of Statistics, 17(3), 1217-1241.
%       Hall, P., Horowitz, J. L., & Jing, B. Y. (1995). On blocking rules for
%           the bootstrap with dependent data. Biometrika, 82, 561-574.
%       Efron, B., & Tibshirani, R. J. (1993). An Introduction to the Bootstrap.

x = x(:);
n = length(x);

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

% ---------- block lengths, one per segment (no centring) ----------
if isempty(blockLen)
    L1 = bstar_hhj(xb);
    L2 = bstar_hhj(xa);
else
    L1 = blockLen;
    L2 = blockLen;
end
L1 = max(1, min(round(L1), n1));
L2 = max(1, min(round(L2), n2));
blockLenUsed = L1;

% ---------- resample each segment separately ----------
[dm, dv] = resample_segments(xb, xa, L1, L2, nBoot);

% ---------- percentile intervals ----------
meanLo = local_prctile(dm, 100 * alpha / 2);
meanHi = local_prctile(dm, 100 * (1 - alpha / 2));

varLo = local_prctile(dv, 100 * alpha / 2);
varHi = local_prctile(dv, 100 * (1 - alpha / 2));

% ---------- significance: interval excludes the null value 0 ----------
hMean = double(meanLo > 0 || meanHi < 0);
hVar  = double(varLo  > 0 || varHi  < 0);

% Diagnostic only: twice the smaller tail mass on either side of zero;
% equals the interval level at which the interval would first touch zero.
pMeanPerc = 2 * min(mean(dm <= 0), mean(dm >= 0));
pVarPerc  = 2 * min(mean(dv <= 0), mean(dv >= 0));

mean_sig = [hMean, meanLo, meanHi, obsMeanDiff];
var_sig  = [hVar,  varLo,  varHi,  obsVarDiff];

stats = struct( ...
    'nBefore',       n1, ...
    'nAfter',        n2, ...
    'meanBefore',    mb, ...
    'meanAfter',     ma, ...
    'obsMeanDiff',   obsMeanDiff, ...
    'bootMean',      mean(dm), ...
    'bootSE',        std(dm), ...
    'pMeanPerc',     pMeanPerc, ...
    'sigMean',       hMean, ...
    'varBefore',     vb, ...
    'varAfter',      va, ...
    'obsVarDiff',    obsVarDiff, ...
    'bootVarMean',   mean(dv), ...
    'bootVarSE',     std(dv), ...
    'pVarPerc',      pVarPerc, ...
    'sigVar',        hVar, ...
    'blockLenBefore', L1, ...
    'blockLenAfter',  L2, ...
    'centred',       false);

end

% ===================== local functions =====================

function [dm, dv] = resample_segments(xb, xa, L1, L2, nBoot)
% Independent MBB on each segment; per-replicate after - before differences.
n1 = numel(xb);
n2 = numel(xa);

dm = zeros(nBoot, 1);
dv = zeros(nBoot, 1);

for b = 1:nBoot
    pb = mbb_one(xb, L1, n1);
    pa = mbb_one(xa, L2, n2);
    dm(b) = mean(pa) - mean(pb);
    dv(b) = var(pa)  - var(pb);
end
end

function ps = mbb_one(s, L, nOut)
% Moving block bootstrap replicate of length nOut from segment s.
n = numel(s);
L = max(1, min(round(L), n));
nBlocks = ceil(nOut / L);
nStart  = n - L + 1;

starts = randi(nStart, nBlocks, 1);
blocks = zeros(nBlocks, L);
for k = 1:nBlocks
    blocks(k, :) = s(starts(k):starts(k) + L - 1)';
end
ps = reshape(blocks', 1, []);
ps = ps(1:nOut);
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
