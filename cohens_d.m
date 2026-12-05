function [d, g, sp, stats] = cohens_d(x1, x2, ci)
%COHENS_D  Standardized mean difference (Cohen's d) for two samples.
%
%   d = (mean(x2) - mean(x1)) / sp
%
%   sp is the POOLED standard deviation weighted by degrees of freedom:
%       sp = sqrt( ((n1-1)*var(x1) + (n2-1)*var(x2)) / (n1+n2-2) )
%   Use this form whenever n1 ~= n2. The unweighted variant
%   sqrt((var(x1)+var(x2))/2) is only equivalent when n1 = n2; with
%   n1 = 9131 and n2 = 4748 (the DSID case) it inflates |d| by up to 8%.
%
%   Sign convention: positive d means x2 has the larger mean. For the
%   DSID application pass x1 = before (pre-2007), x2 = after (post-2007),
%   so a decrease after 2007 gives negative d.
%
%   Hedges' g applies the small-sample bias correction
%       J = 1 - 3 / (4*df - 1),   g = J * d
%   With df ~ 14000 the correction is negligible (~5e-5); it matters only
%   for small samples and is returned for completeness.
%
%   Syntax:
%       [d, g, sp] = cohens_d(x1, x2)
%       [d, g, sp, stats] = cohens_d(x1, x2, ci)
%
%   Inputs:
%       x1 - first sample (vector); NaN entries are ignored
%       x2 - second sample (vector); NaN entries are ignored
%       ci - optional confidence level for the analytic interval
%            (default 0.95). Only used to fill stats.ci.
%
%   Outputs:
%       d     - Cohen's d
%       g     - Hedges' corrected d
%       sp    - pooled standard deviation (df-weighted)
%       stats - struct with means, variances, n, df, se, ci, interpretation
%
%   IMPORTANT - use of the analytic CI:
%   stats.ci is the Hedges-Olkin large-sample interval, which assumes
%   INDEPENDENT observations. Daily DSID series are autocorrelated, so this
%   interval is too narrow and must NOT be quoted for significance. Report
%   d together with the moving-block-bootstrap interval from mbb_diff_ci.m
%   (or normalize the observed mean difference by the pooled SD and place
%   it against the bootstrap null distribution). d itself is a descriptive
%   effect size and is unaffected by this issue.
%
%   Reference:
%       Cohen, J. (1988). Statistical Power Analysis for the Behavioral
%           Sciences, 2nd ed. Lawrence Erlbaum.
%       Hedges, L. V., & Olkin, I. (1985). Statistical Methods for
%           Meta-Analysis. Academic Press.

if nargin < 3 || isempty(ci), ci = 0.95; end

x1 = x1(:); x2 = x2(:);
x1 = x1(~isnan(x1));
x2 = x2(~isnan(x2));

n1 = numel(x1);
n2 = numel(x2);
if n1 < 2 || n2 < 2
    error('Each sample needs at least two finite values.');
end

m1 = mean(x1);
m2 = mean(x2);
v1 = var(x1);
v2 = var(x2);

df = n1 + n2 - 2;
sp = sqrt(((n1 - 1) * v1 + (n2 - 1) * v2) / df);
if sp < eps
    error('Pooled standard deviation is zero: both samples are constant.');
end

d = (m2 - m1) / sp;

J = 1 - 3 / (4 * df - 1);
g = J * d;

% Hedges-Olkin large-sample standard error (independent observations only)
se = sqrt((n1 + n2) / (n1 * n2) + d^2 / (2 * (n1 + n2)));
z  = sqrt(2) * erfinv(ci);            % two-sided normal quantile, z_{1-alpha/2}
cio = d + [-1, 1] * z * se;

if abs(d) < 0.2
    mag = 'negligible';
elseif abs(d) < 0.5
    mag = 'small';
elseif abs(d) < 0.8
    mag = 'medium';
else
    mag = 'large';
end

stats = struct( ...
    'n1',        n1, ...
    'n2',        n2, ...
    'mean1',     m1, ...
    'mean2',     m2, ...
    'var1',      v1, ...
    'var2',      v2, ...
    'df',        df, ...
    'pooledSD',  sp, ...
    'd',         d, ...
    'g',         g, ...
    'se',        se, ...
    'ci',        cio, ...
    'ciLevel',   ci, ...
    'magnitude', mag);

end
