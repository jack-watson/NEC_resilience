function out = supplementaryTable3(S, opts)
%SUPPLEMENTARYTABLE3  Supplementary Table 3: first stage of the 22 gravity models.
%
%   out = SUPPLEMENTARYTABLE3(S) summarizes the corridor's first stage (the
%   doubly constrained gravity model, gravityOD.m) of every run of the
%   gravity set S (runSet.m: the baseline and the gravity runs, tracker row
%   45), one row per gravity model, power-law models first, each by its
%   exponent theta (Rev1 Supplement S4.1):
%     Model, theta        the deterrence function and its parameter
%     iterations, converged   the balancing iterations and convergence flag
%     demandRelErr, rowRelL1Err, colRelL1Err   the residuals of the trip
%                         total and of the row and column sums, relative to
%                         the total
%     meanCost, medianCost, p10Cost, p90Cost   the trip-weighted mean and
%                         percentiles of the trip cost (network-cost units)
%     within, cross       shares of the corridor's modeled trips between
%                         stations that share a system and between stations
%                         that share none (percent; the reported rule, D21)
%     tldL1, tldKS        the trip-length distribution's distance from the
%                         baseline's: the sum of the absolute differences of
%                         the binned trip shares, and the largest absolute
%                         difference of their cumulative shares
%   The values are those each run stored (R.od.corridor.diagnostics and
%   R.compare.crossSystem); the trip-length bins are the runs' own, which
%   must be the same in every run. A run of the baseline's gravity model
%   other than the baseline (grav_power_1.50, which takes the baseline's
%   tasks) is left out, so each model appears once.
%
%   out = SUPPLEMENTARYTABLE3(S, Folder=folder, Name=name) also writes
%   <folder>/<name>.csv, _display.csv and .tex (writeTableFiles.m; default
%   name "SuppTable3_gravityFirstStage").
%
%   Errors: supplementaryTable3:baseline (no baseline run in S) and
%   supplementaryTable3:bins (trip-length bins that differ between runs).
%
% OUTPUT  out, a struct:
%   table    the columns above at full precision, with the run id
%   display  as printed: Model, theta, mean and median cost to two
%            decimals, the within and cross shares to one, the two
%            distances to three
%   files    the paths written (empty without Folder)
%
% See also SUPPLEMENTARYFIGURE5, SUPPLEMENTARYTABLE4, GRAVITYOD, RUNSET,
%          MAKEDISPLAYITEMS.

arguments
    S (1,:) struct
    opts.Folder (1,1) string = ""
    opts.Name (1,1) string = "SuppTable3_gravityFirstStage"
end

% The baseline and one run per gravity model
b = find([S.isBaseline], 1);
if isempty(b)
    error("supplementaryTable3:baseline", "The set has no baseline run.");
end
ids = string([S.id]);
gb = local_model(S(b).R.cfg.gravity);
keep = true(1, numel(S));
for i = 1:numel(S)
    if i ~= b && isequal(local_model(S(i).R.cfg.gravity), gb)
        keep(i) = false;     % the baseline's model run again (grav_power_1.50)
    end
end
S = S(keep);
ids = ids(keep);
b = find([S.isBaseline], 1);
D0 = S(b).R.od.corridor.diagnostics;

% One row per run: the model, the solver's outcome, the costs, the shares
% and the distances of the trip-length distribution from the baseline's
n = numel(S);
[theta, it, conv, dRel, rRel, cRel, mc, md, p10, p90, within, cross, L1, KS] = deal(zeros(n, 1));
form = strings(n, 1);
for i = 1:n
    g = S(i).R.cfg.gravity;
    od = S(i).R.od.corridor;
    Di = od.diagnostics;
    if ~isequal(Di.tripLengthEdges, D0.tripLengthEdges)
        error("supplementaryTable3:bins", "Run %s bins its trip lengths differently.", ids(i));
    end
    form(i) = string(g.form);
    theta(i) = g.alpha;
    it(i) = od.info.iters;
    conv(i) = od.info.converged;
    dRel(i) = Di.demandRelErr;
    rRel(i) = Di.rowRelL1Err;
    cRel(i) = Di.colRelL1Err;
    mc(i) = Di.meanTripLength;
    md(i) = Di.p50TripLength;
    p10(i) = Di.p10TripLength;
    p90(i) = Di.p90TripLength;
    within(i) = 100 * S(i).R.compare.crossSystem.withinShare;
    cross(i) = 100 * S(i).R.compare.crossSystem.crossShare;
    s = Di.tripLengthShare(:);
    s0 = D0.tripLengthShare(:);
    L1(i) = sum(abs(s - s0));
    KS(i) = max(abs(cumsum(s) - cumsum(s0)));
end
model = replace(replace(form, "power", "Power"), "exponential", "Exponential");
T = table(model, theta, ids(:), it, logical(conv), dRel, rRel, cRel, mc, md, p10, p90, within, cross, L1, KS, ...
    VariableNames=["Model", "theta", "id", "iterations", "converged", "demandRelErr", "rowRelL1Err", ...
    "colRelL1Err", "meanCost", "medianCost", "p10Cost", "p90Cost", "within", "cross", "tldL1", "tldKS"]);
% Power-law models first, each by theta
T.order = double(T.Model ~= "Power");
T = sortrows(T, ["order", "theta"]);
T.order = [];
T.Properties.Description = sprintf("First stage of %d gravity models; baseline %s", height(T), S(b).id);
% As printed
D = table(T.Model, compose("%.2f", T.theta), compose("%.2f", T.meanCost), compose("%.2f", T.medianCost), ...
    compose("%.1f", T.within), compose("%.1f", T.cross), compose("%.3f", T.tldL1), compose("%.3f", T.tldKS), ...
    VariableNames=["Model", "theta", "Mean cost", "Median cost", "Within (%)", "Cross (%)", "TLD L1", "TLD KS"]);
note = sprintf("Supplementary Table 3 (supplementaryTable3.m): %d gravity models, baseline %s; " + ...
    "shares by the shared-system rule (D21); all runs converged: %s", height(T), S(b).id, string(all(T.converged)));
out = struct("table", T, "display", D, "files", writeTableFiles(T, D, opts.Folder, opts.Name, note));
end


function m = local_model(g)
%LOCAL_MODEL  A gravity model's identity: its form and parameter.
m = {string(g.form), g.alpha};
end
