function [tau, K, p, h, stats] = pettitt_test(x, alpha)
%PETTITT_TEST  Pettitt (1979) nonparametric single change-point test.
%
%   Tests the null hypothesis of no change point against a step-like shift
%   in location. For every candidate split t (1 <= t < n) the statistic is
%
%       U_t = sum_{i=1}^{t} sum_{j=t+1}^{n} sgn(x_i - x_j)
%
%   Using the average ranks R_i of x_i in the full sample, the antisymmetry
%   of sgn inside each segment gives the equivalent, O(n log n) form
%
%       U_t = 2 * sum_{i=1}^{t} R_i - t*(n+1)
%
%   The change point is the split with the largest absolute statistic:
%
%       K   = max_t |U_t|,   tau = argmax_t |U_t|
%
%   and the asymptotic two-sided p-value (Pettitt, 1979) is
%
%       p = 2 * exp( -6 * K^2 / (n^3 + n^2) )
%
%   capped at 1. The shift is flagged significant (h = 1) when p < alpha.
%   Tied observations are handled with average ranks, which makes the sign
%   sum count ties as zero, consistent with the definition.
%
%   Syntax:
%       [tau, K, p, h] = pettitt_test(x)
%       [tau, K, p, h, stats] = pettitt_test(x, alpha)
%
%   Inputs:
%       x     - n-by-1 time series in chronological order; NaN removed
%       alpha - significance level (default 0.05)
%
%   Outputs:
%       tau - change-point index; the shift lies between tau and tau+1
%       K   - test statistic, max |U_t|
%       p   - asymptotic two-sided p-value
%       h   - 1 if p < alpha, else 0
%       stats - struct: n, alpha, U (all n-1 values), ranks,
%               meanBefore, meanAfter, direction
%
%   Assumptions and caveats:
%   The asymptotic p-value assumes independent observations. For a serially
%   dependent series (e.g. daily DSID) it is anti-conservative, so this test
%   should be reported as a change-point LOCATION tool together with the
%   moving-block-bootstrap result; a block-bootstrap p-value for Pettitt can
%   be built separately if that comparison is needed.
%
%   Reference:
%       Pettitt, A. N. (1979). A non-parametric approach to the change-point
%       problem. Applied Statistics, 28(2), 126-135.

if nargin < 2 || isempty(alpha), alpha = 0.05; end

x = x(:);
x = x(~isnan(x));
n = numel(x);
if n < 3
    error('Series needs at least three finite observations.');
end

% Average ranks with ties (no Statistics Toolbox required).
r = local_tiedrank(x);

% U_t = 2 cumulative rank sum - t(n+1), for t = 1 ... n-1.
t = (1:n-1)';
cumRank = cumsum(r(1:n-1));
U = 2 * cumRank - t * (n + 1);

[K, idx] = max(abs(U));
tau = idx;

p = 2 * exp(-6 * K^2 / (n^3 + n^2));
p = min(p, 1);
h = double(p < alpha);

xb = x(1:tau);
xa = x(tau+1:n);
if mean(xa) >= mean(xb)
    direction = 'upward shift';
else
    direction = 'downward shift';
end

stats = struct( ...
    'n',          n, ...
    'alpha',      alpha, ...
    'U',          U, ...
    'ranks',      r, ...
    'meanBefore', mean(xb), ...
    'meanAfter',  mean(xa), ...
    'direction',  direction);

end

% ===================== local functions =====================

function r = local_tiedrank(x)
% Average ranks, 1..n; tied values share the mean rank.
n = numel(x);
[sx, ord] = sort(x);
rs = zeros(n, 1);

i = 1;
while i <= n
    j = i;
    while j < n && sx(j + 1) == sx(i)
        j = j + 1;
    end
    rs(i:j) = (i + j) / 2;
    i = j + 1;
end

r = zeros(n, 1);
r(ord) = rs;
end
