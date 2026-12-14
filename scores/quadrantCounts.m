function Q = quadrantCounts(scores, layers, epsilon)
%QUADRANTCOUNTS  Corridor and local changes compared by sign, with an indifference band.
%
%   Q = QUADRANTCOUNTS(scores, layers, epsilon) answers
%   comment 6 without putting corridor and local outcomes on one scale. For
%   every performance measure of scores (resilienceScores.m), phase,
%   layer k and metric h it takes the two within-scope differences of the
%   connected (C) over the isolated (I) station order,
%       dG = score(G_C) - score(G_I)     on the corridor graph
%       dS = score(S_C) - score(S_I)     on the layer's own subgraph S{k}
%   each on its own fixed evaluation network, and classifies their signs:
%   a difference above epsilon is a gain, one below -epsilon a loss, and
%   one within [-epsilon, epsilon] no change (decision D28), as is a NaN
%   difference. The scores are rho_r in the recovery phase and D_f in the
%   failure phase; in both a higher value is the better ranking (faster
%   restoration; removals that degrade performance sooner, i.e. better
%   criticality screening), so a gain is an improvement in either phase.
%   The four quadrants are
%       both improve                 dG > eps  and dS > eps
%       corridor gain, local loss    dG > eps  and dS < -eps
%       local gain, corridor loss    dG < -eps and dS > eps
%       both decline                 dG < -eps and dS < -eps
%   and every other case lies within the band on at least one axis
%   ("within band"; at epsilon = 0, a difference exactly zero). Magnitudes
%   are never compared across the two scopes.
%
%   An epsilon that is not one or two finite values >= 0 is the error
%   quadrantCounts:epsilon; an FR with another number of layers than the
%   layer table, the error quadrantCounts:layers.
%
% INPUT
%   scores   the scores step of a run (R.scores): one FR array per measure,
%            K-by-4-by-6-by-2 (G_C, G_I, S_C, S_I; six metrics; rho_r, D_f),
%            or with fewer metrics, those of scores.metrics (the runner's
%            RWBC-only gravity runs, tracker row 35), whose cases and
%            counts it then holds; without scores.metrics, the six
%   layers   table of the layers in the order of FR: name and scaleLabel
%            (loadNetwork.m's net.layers)
%   epsilon  the band: a scalar for both scopes, or [epsG epsS], one per
%            scope; 0 classifies by exact signs. D28 sets it to twice the
%            largest gravity-run change against the baseline, computed on
%            the corrected graph in tracker row 45; which change (of a
%            system mean, as the plan's 0.005 on Rev1, or of single cases)
%            is open for row 45 (ledger, open items).
%
% OUTPUT
%   Q  struct:
%     epsilon   [epsG epsS]
%     cases     the system-level table, one row per measure x phase x
%               layer x metric: measure, phase, score ("rho_r" or "D_f"),
%               system, scale, metric, G_I, G_C, dG, relG (100*dG/G_I),
%               S_I, S_C, dS, relS (100*dS/S_I), corridor and local ("gain",
%               "no change", "loss") and quadrant
%     counts    one row per measure x phase x metric ("All", then each
%               metric) x scale group ("All", "Urban", "Regional",
%               "Intercity"): measure, phase, metric, scaleGroup, nCases,
%               the four quadrants (bothImprove, corridorGainLocalLoss,
%               localGainCorridorLoss, bothDecline) and withinBand, then the
%               nine cells of corridor x local outcome (gain_gain,
%               gain_none, gain_loss, none_gain, ..., loss_loss)
%
% EXAMPLE (the Rev1 counts of the plan, recovery by efficiency: 18, 71, 1, 0)
%   Q = quadrantCounts(R.scores, R.net.layers, 0);
%   c = Q.counts;
%   c(c.measure == "efficiency" & c.metric == "All" & c.scaleGroup == "All", :)
%
% See also RESILIENCESCORES, COMPARELENSES, REPORTINGSTATS,
%          ACCESSIBILITYDECOMPOSITION.

% The band, one value per scope (corridor, local)
epsilon = double(epsilon(:)).';
if isscalar(epsilon)
    epsilon = [epsilon, epsilon];
end
if numel(epsilon) ~= 2 || any(~isfinite(epsilon)) || any(epsilon < 0)
    error("quadrantCounts:epsilon", ...
        "epsilon must be one finite value >= 0, or two (corridor, local).");
end
% The run's metrics (D43; tracker row 35) and their places in FR
nm = necNames();
M = nm.metrics;
have = M.name.';                        % FR of the six metrics (Rev1's FRmatAll)
if isfield(scores, "metrics")
    have = string(scores.metrics);
end
M = M(ismember(M.name, have), :);       % the run's metrics, in necNames order
jx = arrayfun(@(x) find(have == x, 1), M.name);   % their places in FR
measures = string(scores.measures);
K = height(layers);
phases = ["recovery", "failure"];
scoreName = ["rho_r", "D_f"];
quads = ["both improve", "corridor gain, local loss", "local gain, corridor loss", "both decline"];
outcome = ["gain", "no change", "loss"];

% --- Cases: the system-level table -------------------------------------------
nC = numel(measures) * 2 * K * height(M);
[meCol, phCol, scCol, syCol, slCol, mtCol, cO, lO, qCol] = deal(strings(nC, 1));
X = zeros(nC, 6);                       % G_I, G_C, dG, S_I, S_C, dS
r = 0;
for m = measures
    FR = scores.(m).FR;
    if size(FR, 1) ~= K
        error("quadrantCounts:layers", "%s: %d layers in FR, %d in the layer table.", m, size(FR, 1), K);
    end
    for p = 1:2
        for k = 1:K
            for j = 1:height(M)
                r = r + 1;
                meCol(r) = m;
                phCol(r) = phases(p);
                scCol(r) = scoreName(p);
                syCol(r) = layers.name(k);
                slCol(r) = layers.scaleLabel(k);
                mtCol(r) = M.abbrev(j);
                gC = FR(k, 1, jx(j), p); gI = FR(k, 2, jx(j), p);
                sC = FR(k, 3, jx(j), p); sI = FR(k, 4, jx(j), p);
                X(r, :) = [gI, gC, gC - gI, sI, sC, sC - sI];
            end
        end
    end
end
% Outcome of each scope (D28), then the quadrant of the pair
[og, ig] = local_outcome(X(:, 3), epsilon(1));
[os, is] = local_outcome(X(:, 6), epsilon(2));
cO(:) = outcome(ig);
lO(:) = outcome(is);
qCol(:) = "within band";
qCol(og == 1 & os == 1) = quads(1);
qCol(og == 1 & os == -1) = quads(2);
qCol(og == -1 & os == 1) = quads(3);
qCol(og == -1 & os == -1) = quads(4);
cases = table(meCol, phCol, scCol, syCol, slCol, mtCol, X(:, 1), X(:, 2), X(:, 3), ...
    100 * X(:, 3) ./ X(:, 1), X(:, 4), X(:, 5), X(:, 6), 100 * X(:, 6) ./ X(:, 4), cO, lO, qCol, ...
    VariableNames=["measure", "phase", "score", "system", "scale", "metric", "G_I", "G_C", "dG", ...
    "relG", "S_I", "S_C", "dS", "relS", "corridor", "local", "quadrant"]);

% --- Counts ----------------------------------------------------------------
% Cases of each measure, phase, metric and scale group by quadrant and by
% the nine combinations of corridor and local outcome
metrics = ["All", M.abbrev.'];
scales = ["All", "Urban", "Regional", "Intercity"];
cellNames = strings(1, 9);
short = ["gain", "none", "loss"];
for a = 1:3
    for b = 1:3
        cellNames(3 * (a - 1) + b) = short(a) + "_" + short(b);
    end
end
nR = numel(measures) * 2 * numel(metrics) * numel(scales);
[cMe, cPh, cMt, cSc] = deal(strings(nR, 1));
N = zeros(nR, 1 + 5 + 9);
r = 0;
for m = measures
    for p = 1:2
        for mt = metrics
            for sc = scales
                r = r + 1;
                cMe(r) = m; cPh(r) = phases(p); cMt(r) = mt; cSc(r) = sc;
                use = meCol == m & phCol == phases(p);
                if mt ~= "All"
                    use = use & mtCol == mt;
                end
                if sc ~= "All"
                    use = use & slCol == sc;
                end
                q = qCol(use);
                N(r, 1) = nnz(use);
                N(r, 2:6) = [arrayfun(@(x) nnz(q == x), quads), nnz(q == "within band")];
                gi = ig(use);
                si = is(use);
                for a = 1:3
                    for b = 1:3
                        N(r, 6 + 3 * (a - 1) + b) = nnz(gi == a & si == b);
                    end
                end
            end
        end
    end
end
counts = [table(cMe, cPh, cMt, cSc, VariableNames=["measure", "phase", "metric", "scaleGroup"]), ...
    array2table(N, VariableNames=["nCases", "bothImprove", "corridorGainLocalLoss", ...
    "localGainCorridorLoss", "bothDecline", "withinBand", cellNames])];

Q = struct("epsilon", epsilon, "cases", cases, "counts", counts);
end


function [sgn, idx] = local_outcome(d, eps)
%LOCAL_OUTCOME  Sign of each change d against the band eps: sgn is +1 for
%   a gain (d > eps), 0 for no change (|d| <= eps, or NaN) and -1 for a
%   loss (d < -eps); idx is the index into ["gain", "no change", "loss"].
sgn = zeros(size(d));
sgn(d > eps) = 1;
sgn(d < -eps) = -1;
idx = 2 - sgn;
end
