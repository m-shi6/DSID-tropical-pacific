function [bootSeries, bootStat, blockLenUsed] = mbb_resample(x, blockLen, nBoot, bootFun, seed)
%MBB_RESAMPLE Moving block bootstrap (MBB) resampling for a dependent series.
%
%   The MBB (Kunsch, 1989) resamples overlapping consecutive blocks of a
%   weakly dependent stationary time series, preserving the within-block
%   autocorrelation. Blocks are drawn with replacement and concatenated to
%   form pseudo-series of the same length as x.
%
%   Syntax:
%       [bootSeries, bootStat, blockLenUsed] = mbb_resample(x)
%       [bootSeries, bootStat, blockLenUsed] = mbb_resample(x, blockLen, nBoot, bootFun, seed)
%
%   Inputs:
%       x        - n-by-1 observed time series (numeric vector)
%       blockLen - block length L (positive integer). If empty/omitted, the
%                  optimal length is chosen by the Hall–Horowitz–Jing (1995)
%                  rule via bstar_hhj(x); pass an integer to override.
%       nBoot    - number of bootstrap replicates B (default 1000)
%       bootFun  - optional function handle applied to each pseudo-series,
%                  e.g. @mean, @std, @var; if omitted, bootStat is empty
%       seed     - optional integer random seed for reproducibility
%
%   Outputs:
%       bootSeries   - B-by-n matrix, one pseudo-series per row
%       bootStat     - B-by-1 vector of bootFun results (empty if bootFun omitted)
%       blockLenUsed - block length actually used (useful to record the HHJ choice)
%
%   References:
%       Kunsch, H. R. (1989). The jackknife and the bootstrap for general
%           stationary observations. Annals of Statistics, 17(3), 1217-1241.
%       Hall, P., Horowitz, J. L., & Jing, B. Y. (1995). On blocking rules
%           for the bootstrap with dependent data. Biometrika, 82, 561-574.

x = x(:);
n = length(x);

if nargin < 2 || isempty(blockLen)
    % Optimal block length by Hall–Horowitz–Jing (1995);
    % relies on bstar_hhj.m in the same folder (or on the MATLAB path).
    blockLen = bstar_hhj(x);
end
if nargin < 3 || isempty(nBoot)
    nBoot = 1000;
end
if nargin < 4
    bootFun = [];
end
if nargin >= 5 && ~isempty(seed)
    rng(seed);
end

blockLen = max(1, min(round(blockLen), n));
blockLenUsed = blockLen;

nBlocks = ceil(n / blockLen);   % number of blocks needed
nStart  = n - blockLen + 1;    % valid block starting positions

bootSeries = zeros(nBoot, n);
bootStat   = zeros(nBoot, 1);

for b = 1:nBoot
    % Draw block starting positions with replacement
    starts = randi(nStart, nBlocks, 1);
    blocks = zeros(nBlocks, blockLen);
    for k = 1:nBlocks
        blocks(k, :) = x(starts(k):starts(k) + blockLen - 1)';
    end
    % Concatenate blocks and truncate to original length n
    pseudo = reshape(blocks', 1, []);
    pseudo = pseudo(1:n);
    bootSeries(b, :) = pseudo;
    if ~isempty(bootFun)
        bootStat(b) = bootFun(pseudo);
    end
end

if isempty(bootFun)
    bootStat = [];
end

end
