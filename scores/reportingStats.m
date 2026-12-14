function S = reportingStats(scores, net)
%REPORTINGSTATS  Lens changes by the reporting rule of D27, absolute differences first.
%
%   S = REPORTINGSTATS(scores, net) summarizes the change from the isolated
%   (I) to the connected (C) station order for comments 2 and
%   5 (tracker row 30), replacing the paper-number block at the end of
%   bosWashMain.m (means of per-system percentage changes). For every
%   performance measure of scores (resilienceScores.m), phase (recovery
%   rho_r, failure D_f), scope (corridor G, local S{k}), metric (each of
%   the run's metrics, the six in a full run, and "All", those pooled as
%   Rev1's scale means pooled them) and scale group ("All", "Urban",
%   "Regional", "Intercity") it gives, over the system-metric cases of the
%   group with finite scores (nCases):
%     I, C          the mean scores under each order (both baselines)
%     diff          C - I, the absolute difference, reported first
%     ratioOfMeans  100*(C/I - 1), the headline relative change (D27)
%     median, min, max   the median and range of the per-case changes
%                   100*(C_i/I_i - 1)
%     meanOfRatios  the mean of the per-case changes, Rev1's statistic,
%                   kept for continuity only: small isolated baselines
%                   dominate it (PATH, CT Rail, VRE, Baltimore)
%   and the same means, differences and ratios of means weighted by the
%   stations of each layer (node weights N_k: an interchange counts in
%   each of its layers) and by each system's ridership (R_k, the sum of
%   its stations' values in the configured graph's layer column, the
%   FY2019 system totals of the harmonized graphs), as comment 5 asks.
%   Weighted means pool the metrics with equal weight; the per-case
%   median, range and mean of ratios are unweighted. A case whose
%   isolated score is zero has no ratio and is left out of the ratio
%   statistics (nNoRatio).
%
%   A net.rshpLayer without one entry per layer is the error
%   reportingStats:weights; an FR with another number of layers, the error
%   reportingStats:layers.
%
% INPUT
%   scores  the scores step of a run (R.scores): FR of each measure,
%           K-by-4-by-6-by-2 (G_C, G_I, S_C, S_I; six metrics; rho_r, D_f),
%           or with fewer metrics, those of scores.metrics (the runner's
%           RWBC-only gravity runs, tracker row 35); "All" then pools those.
%           Without scores.metrics, FR holds the six (Rev1's FRmatAll)
%   net     the network step (R.net): layers (name, scaleLabel, nStations)
%           and rshpLayer (each layer's ridership at its stations)
%
% OUTPUT
%   S  table, one row per measure x phase x scope x metric x scale group:
%        measure, phase, score ("rho_r" or "D_f"), scope ("corridor" or
%        "local"), metric, scaleGroup, nCases, nNoRatio,
%        I, C, diff, ratioOfMeans, median, min, max, meanOfRatios,
%        I_node, C_node, diff_node, ratioOfMeans_node,
%        I_ridership, C_ridership, diff_ridership, ratioOfMeans_ridership
%      Relative changes are in percent. S.Properties.UserData holds weights,
%      a table of each layer's system, scale, nStations (N_k) and ridership
%      (R_k), and a note on the units and the pooling.
%
% EXAMPLES (Rev1 values of the plan, run A of the Rev1 reference)
%   S = reportingStats(R.scores, R.net);
%   S(S.measure == "efficiency" & S.phase == "failure" ...
%       & S.scope == "corridor" & S.metric == "All" ...
%       & S.scaleGroup == "Urban", ["I", "C", "diff", "ratioOfMeans", ...
%       "median", "meanOfRatios"])
%   % 0.204 -> 0.292: +0.088, 42.9%, 24.3%, 159.6%
%   S(S.measure == "efficiency" & S.phase == "recovery" ...
%       & S.scope == "corridor" & S.metric == "RWBC" ...
%       & S.scaleGroup == "All", ["I", "C", "I_node", "C_node"])
%   % unweighted 0.772 -> 0.920; node-weighted 0.702 -> 0.880
%
% See also RESILIENCESCORES, COMPARELENSES, QUADRANTCOUNTS, AGGREGATEBYSYSTEM.

% The run's metrics (D43; tracker row 35) and their places in FR
nm = necNames();
M = nm.metrics;
have = M.name.';                        % FR of the six metrics (Rev1's FRmatAll)
if isfield(scores, "metrics")
    have = string(scores.metrics);
end
M = M(ismember(M.name, have), :);       % the run's metrics, in necNames order
jx = arrayfun(@(x) find(have == x, 1), M.name);   % their places in FR
% Weights of each layer: stations N_k and ridership R_k (comment 5)
L = net.layers;
K = height(L);
measures = string(scores.measures);
wN = double(L.nStations(:));
wR = cellfun(@(v) sum(double(v), "omitnan"), net.rshpLayer(:));
if numel(wR) ~= K || numel(wN) ~= K
    error("reportingStats:weights", "The network's layers and ridership do not match its %d layers.", K);
end
scale = string(L.scaleLabel(:));

% One row per measure, phase, scope, metric ("All" first) and scale group
phases = ["recovery", "failure"];
scoreName = ["rho_r", "D_f"];
scopes = ["corridor", "local"];
cols = [1 2; 3 4];                        % C and I columns of FR, by scope
metrics = ["All", M.abbrev.'];
groups = ["All", "Urban", "Regional", "Intercity"];

nR = numel(measures) * 2 * 2 * numel(metrics) * numel(groups);
[cMe, cPh, cSn, cSc, cMt, cGr] = deal(strings(nR, 1));
V = nan(nR, 2 + 8 + 4 + 4);
r = 0;
for m = measures
    FR = scores.(m).FR;
    if size(FR, 1) ~= K
        error("reportingStats:layers", "%s: %d layers in FR, %d in the network.", m, size(FR, 1), K);
    end
    for p = 1:2
        for s = 1:2
            Cm = reshape(FR(:, cols(s, 1), :, p), K, []);    % K-by-M, FR's metrics
            Im = reshape(FR(:, cols(s, 2), :, p), K, []);
            for mt = metrics
                if mt == "All"
                    jj = jx(:).';
                else
                    jj = jx(M.abbrev == mt);
                end
                for g = groups
                    if g == "All"
                        kk = (1:K).';
                    else
                        kk = find(scale == g);
                    end
                    r = r + 1;
                    cMe(r) = m; cPh(r) = phases(p); cSn(r) = scoreName(p);
                    cSc(r) = scopes(s); cMt(r) = mt; cGr(r) = g;
                    c = Cm(kk, jj);
                    i = Im(kk, jj);
                    wn = repmat(wN(kk), 1, numel(jj));
                    wr = repmat(wR(kk), 1, numel(jj));
                    V(r, :) = local_stats(c(:), i(:), wn(:), wr(:));
                end
            end
        end
    end
end

% Output table; the weights go to UserData
S = [table(cMe, cPh, cSn, cSc, cMt, cGr, VariableNames=["measure", "phase", "score", ...
    "scope", "metric", "scaleGroup"]), array2table(V, VariableNames=["nCases", "nNoRatio", ...
    "I", "C", "diff", "ratioOfMeans", "median", "min", "max", "meanOfRatios", ...
    "I_node", "C_node", "diff_node", "ratioOfMeans_node", ...
    "I_ridership", "C_ridership", "diff_ridership", "ratioOfMeans_ridership"])];
S.Properties.UserData = struct("weights", table(string(L.name(:)), scale, wN, wR, ...
    VariableNames=["system", "scale", "nStations", "ridership"]), ...
    "note", "Relative changes in percent; weighted means pool the metrics with equal weight.");
end


function v = local_stats(c, i, wn, wr)
%LOCAL_STATS  Unweighted and weighted statistics of one group of cases.
%   v = LOCAL_STATS(c, i, wn, wr) takes the connected and isolated scores
%   c and i of the cases and their node and ridership weights wn and wr
%   (columns of one length) and returns the 1-by-18 row [nCases nNoRatio
%   I C diff ratioOfMeans median min max meanOfRatios], then I C diff
%   ratioOfMeans with node weights and with ridership weights, over the
%   cases with finite scores; a statistic without a qualifying case is NaN.
ok = isfinite(c) & isfinite(i);
c = c(ok); i = i(ok); wn = wn(ok); wr = wr(ok);
n = numel(c);
rel = 100 * (c ./ i - 1);
hasRatio = isfinite(rel);
v = nan(1, 18);
v(1) = n;
v(2) = nnz(~hasRatio);
if n == 0
    return
end
mI = mean(i);
mC = mean(c);
v(3:6) = [mI, mC, mC - mI, 100 * (mC / mI - 1)];
if any(hasRatio)
    rr = rel(hasRatio);
    v(7:10) = [median(rr), min(rr), max(rr), mean(rr)];
end
v(11:14) = local_weighted(c, i, wn);
v(15:18) = local_weighted(c, i, wr);
end


function v = local_weighted(c, i, w)
%LOCAL_WEIGHTED  Weighted means of i and c, their difference and the ratio
%   of the weighted means, over cases with a finite positive weight.
%   c, i and w are columns of one length; v is [I C diff ratioOfMeans],
%   NaN if no case has such a weight.
use = isfinite(w) & w > 0;
v = nan(1, 4);
if ~any(use)
    return
end
wI = sum(w(use) .* i(use)) / sum(w(use));
wC = sum(w(use) .* c(use)) / sum(w(use));
v = [wI, wC, wC - wI, 100 * (wC / wI - 1)];
end
