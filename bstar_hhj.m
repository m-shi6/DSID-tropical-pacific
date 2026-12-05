function l_opt = bstar_hhj(x, iter)
%BSTAR_HHJ Optimal block length for the moving block bootstrap (MBB) (Hall–Horowitz–Jing, 1995)
%   l_opt = bstar_hhj(x) returns the optimal block length l_opt (rounded to an integer)
%   l_opt = bstar_hhj(x, iter) specifies the number of iterations (iter = 1 by
%   default: initial estimate plus one refinement)
%
%   Reference: Hall, P., Horowitz, J. L., & Jing, B. Y. (1995).
%   On blocking rules for the bootstrap with dependent data. Biometrika, 82, 561-574.
%   The implementation follows the b.star function in the R boot package.

    if nargin < 2
        iter = 1;          % one refinement iteration by default
    end

    n = length(x);
    x = x(:);
    x = x - mean(x);      % center before computing the biased autocovariance

    % initial pilot block length: n^{1/3}
    m = round(n^(1/3));
    if m < 1
        m = 1;
    end

    for i = 1:(iter + 1)
        maxlag = min(m, n-1);

        % biased autocovariance gamma(k) = (1/n) sum_{t=1}^{n-k} x_t x_{t+k}
        gamma = zeros(maxlag + 1, 1);
        for k = 0:maxlag
            gamma(k+1) = sum(x(1:n-k) .* x(k+1:n)) / n;
        end
        gamma0    = gamma(1);              % gamma(0)
        gamma_pos = gamma(2:end);          % gamma(1) ... gamma(maxlag)
        lags_pos  = (1:maxlag)';           % lags 1 ... maxlag

        % a1 = sum_{j=-m}^{m} gamma(j)
        a1 = gamma0 + 2 * sum(gamma_pos);
        % a2 = sum_{j=-m}^{m} |j| * gamma(j) (element-wise product; do not use gamma_pos')
        a2 = 2 * sum(lags_pos .* gamma_pos);

        if a1 == 0 || a2 == 0
            l_opt = m;
            return;
        end

        % optimal block length: l = (6 * a2^2 / a1^2)^{1/3} * n^{1/3}
        l_new = (6 * (a2^2) / (a1^2))^(1/3) * n^(1/3);
        l_new = round(l_new);
        if l_new < 1
            l_new = 1;
        end
        m = l_new;           % use this block length as the pilot for the next iteration
    end
    l_opt = m;
end
