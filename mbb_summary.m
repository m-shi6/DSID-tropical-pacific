function summary = mbb_summary(csvFile, opts)
%MBB_SUMMARY  Summarize per-region MBB mean/variance differences, percentile
%             CIs and significance flags for DSID series.
%
%   summary = mbb_summary(csvFile)
%   summary = mbb_summary(csvFile, opts)
%
%   Reads a csv with one date column and several regional DSID columns. For each
%   region the FULL ordered series is split at the fixed breakpoint year, and an
%   H0 moving block bootstrap (Kunsch, 1989) test is run for the after - before
%   mean difference and variance difference via mbb_diff_ci. A difference is flagged
%   h=1 when its bootstrap p is below alpha = 1 - ci. Cohen's d, Mann-Whitney p
%   (if the Statistics Toolbox is available) and a permutation-test p are added
%   as auxiliary checks.
%
%   Inputs (opts struct; all fields optional):
%       dateCol    - date column name; empty = auto-detect a column containing date/time
%       regionCols - cell of region column names; empty = all numeric columns except the date
%       bpYear     - breakpoint year (default 2007); without a date column it is a row threshold
%       nBoot      - number of bootstrap / permutation replicates (default 1000)
%       ci         - test level (default 0.95); alpha = 1 - ci (0.95 => 0.05, 0.99 => 0.01)
%       seed       - random seed (default 1)
%       outCsv     - if non-empty, export the summary table to this csv path
%
%   Output table columns:
%       Region, nBefore, nAfter, meanBefore, meanAfter, meanDiff,
%       CIlo, CIhi, hMean,
%       varBefore, varAfter, varDiff, varCIlo, varCIhi, hVar,
%       cohensD, MWU_p, perm_p
%
%   Significance notes:
%       hMean - 1 if the percentile interval of the mean difference excludes 0.
%       hVar  - 1 if the percentile interval of the variance difference excludes 0.
%               CIlo/CIhi are the percentile bounds at level ci;
%               varCIlo/varHi are on the variance-difference scale (centred at 0).
%       MWU_p  - Mann-Whitney U two-sided p (non-parametric; no autocorrelation).
%       perm_p - permutation two-sided p (pooled random grouping; no autocorrelation).
%
%   Dependencies: bstar_hhj.m, mbb_resample.m, mbb_diff_ci.m in the same folder.
%
%   Example:
%       S = mbb_summary('dsid_series.csv', struct( ...
%               'bpYear', 2007, 'ci', 0.95, 'nBoot', 1000, ...
%               'outCsv', 'mbb_summary.csv'));
%       disp(S);

if nargin < 2, opts = struct(); end
if ~isfield(opts, 'dateCol'),    opts.dateCol    = '';   end
if ~isfield(opts, 'regionCols'), opts.regionCols = {};   end
if ~isfield(opts, 'bpYear'),     opts.bpYear     = 2007; end
if ~isfield(opts, 'nBoot'),      opts.nBoot      = 1000; end
if ~isfield(opts, 'ci'),         opts.ci         = 0.95; end
if ~isfield(opts, 'seed'),       opts.seed       = 1;    end
if ~isfield(opts, 'outCsv'),     opts.outCsv     = '';   end

rng(opts.seed);   % reproducibility

T = readtable(csvFile);
varNames = T.Properties.VariableNames;

% --- locate the date column and derive years ---
if ~isempty(opts.dateCol)
    dateCol = opts.dateCol;
else
    dateCol = findDateCol(T, varNames);
end
hasDate = ~isempty(dateCol);
if hasDate
    T.(dateCol) = datetime(T.(dateCol));
    years = year(T.(dateCol));
    % keep rows in chronological order so the first n1 entries are the before period
    [years, ord] = sort(years);
    T = T(ord, :);
else
    years = (1:height(T))';   % no date column: rows used as a positional threshold
end

% --- determine region columns ---
if ~isempty(opts.regionCols)
    regionCols = cellstr(opts.regionCols);
else
    if hasDate
        regionCols = setdiff(varNames, {char(dateCol)});
    else
        regionCols = varNames;
    end
end

nReg = numel(regionCols);
rows = cell(nReg, 1);

for i = 1:nReg
    col = regionCols{i};
    s = T.(col);
    if ~isnumeric(s)
        s = str2double(string(s));   % tolerate text-form numeric columns
    end

    maskBefore = years <  opts.bpYear;
    maskAfter  = years >= opts.bpYear;
    before = s(maskBefore); before = before(~isnan(before));
    after  = s(maskAfter);  after  = after(~isnan(after));

    n1    = numel(before);
    n2    = numel(after);
    mb    = mean(before);
    ma    = mean(after);
    md    = ma - mb;
    vb    = var(before);
    va    = var(after);
    vd    = va - vb;

    % ordered full series (finite only), before segment followed by after segment,
    % so the fixed breakpoint n1 aligns exactly with the before/after split
    full = [before; after];

    % Percentile MBB intervals and significance flags:
    %   mean_sig = [hMean, meanLo, meanHi, obsMeanDiff]
    %   var_sig  = [hVar,  varLo,  varHi,  obsVarDiff]
    [mean_sig, var_sig, ~, ~] = mbb_diff_ci( ...
        full, n1, [], opts.nBoot, opts.ci, opts.seed);

    hMean  = mean_sig(1);
    meanLo = mean_sig(2);
    meanHi = mean_sig(3);
    hVar   = var_sig(1);
    varLo  = var_sig(2);
    varHi  = var_sig(3);

    sp = sqrt((vb + va) / 2);
    d  = md / sp;                      % Cohen's d (pooled SD)

    % Mann-Whitney U test (NaN if the Statistics Toolbox is unavailable)
    mwuP = NaN;
    if exist('ranksum', 'file')
        [~, mwuP] = ranksum(before, after);
    end

    % Two-sided permutation p: pooled random grouping, P(|permDiff| >= |obsDiff|)
    yAll = [before; after];
    nAll = numel(yAll);
    permDiff = zeros(opts.nBoot, 1);
    for b = 1:opts.nBoot
        idx = randperm(nAll);
        permDiff(b) = mean(yAll(idx(n1+1:end))) - mean(yAll(idx(1:n1)));
    end
    permP = mean(abs(permDiff) >= abs(md));

    rows{i} = {col, n1, n2, mb, ma, md, ...
               meanLo, meanHi, hMean, ...
               vb, va, vd, varLo, varHi, hVar, ...
               d, mwuP, permP};
end

summary = cell2table(rows, 'VariableNames', { ...
    'Region', 'nBefore', 'nAfter', 'meanBefore', 'meanAfter', 'meanDiff', ...
    'CIlo', 'CIhi', 'hMean', ...
    'varBefore', 'varAfter', 'varDiff', 'varCIlo', 'varCIhi', 'hVar', ...
    'cohensD', 'MWU_p', 'perm_p'});

% --- command-line display ---
fprintf('\n=== MBB summary (breakpoint year %d, ci=%.2f, nBoot=%d) ===\n', ...
    opts.bpYear, opts.ci, opts.nBoot);
disp(summary);

% --- optional export ---
if ~isempty(opts.outCsv)
    writetable(summary, opts.outCsv);
    fprintf('Summary written to: %s\n', opts.outCsv);
end

end

% ===================== local functions =====================

function dateCol = findDateCol(T, varNames)
% Auto-detect the date column: name contains date/time, or it converts to datetime.
dateCol = '';
for k = 1:numel(varNames)
    v = varNames{k};
    if contains(lower(v), {'date', 'time'})
        dateCol = v;
        return;
    end
end
for k = 1:numel(varNames)
    v = varNames{k};
    try
        datetime(T.(v));
        dateCol = v;
        return;
    catch
        % keep searching
    end
end
end
