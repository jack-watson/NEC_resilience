function out = supplementaryTable4(C, opts)
%SUPPLEMENTARYTABLE4  Supplementary Table 4: downstream sensitivity to the gravity model.
%
%   out = SUPPLEMENTARYTABLE4(C) summarizes, for each gravity model, the
%   RWBC rankings and corridor scores of the gravity set compared by
%   compareConfigurations.m (the baseline and the 22 gravity runs, tracker
%   row 45), each value the mean over the 15 systems, in the columns of
%   Rev1's Supplementary Table 4 (Supplement S4.2-S4.3):
%     Model, theta    the deterrence function and its parameter
%     rsC0, rsI0      Spearman correlation of the connected and isolated
%                     rankings with the baseline's (r_s, D57)
%     OC0, OI0        top-K overlap with the baseline's lists (percent;
%                     tied stations in node order in both runs, D63)
%     rsIC, OIC       the run's own isolated-connected agreement: Spearman
%                     and top-K overlap (tie-aware, D19)
%     rhoC, rhoI      corridor recovery score rho_r under the connected and
%                     isolated orders
%     DfC, DfI        corridor criticality-screening score D_f (D56)
%   for one performance measure (default "efficiency", as Rev1). A run of
%   the baseline's gravity model other than the baseline (grav_power_1.50)
%   is left out, so each model appears once.
%
%   out = SUPPLEMENTARYTABLE4(C, Name=Value) sets
%     Metric   metric label (default "RWBC", the one metric whose ranking
%              uses the gravity model)
%     Measure  performance measure (default "efficiency")
%     Folder, Name   write <Folder>/<Name>.csv, _display.csv and .tex
%              (writeTableFiles.m; default name
%              "SuppTable4_gravityDownstream")
%
%   Errors: supplementaryTable4:gravity (a run whose gravity label is not
%   "<form> <parameter>").
%
% OUTPUT  out, a struct:
%   table    the columns above at full precision, with the run id
%   display  as printed: correlations to three decimals, overlaps to one,
%            scores to four
%   files    the paths written (empty without Folder)
%
% See also COMPARECONFIGURATIONS, TABLESENSITIVITY, SUPPLEMENTARYTABLE3,
%          SUPPLEMENTARYFIGURE6, MAKEDISPLAYITEMS.

arguments
    C (1,1) struct
    opts.Metric (1,1) string = "RWBC"
    opts.Measure (1,1) string = "efficiency"
    opts.Folder (1,1) string = ""
    opts.Name (1,1) string = "SuppTable4_gravityDownstream"
end

% The runs, one per gravity model (the baseline kept, its model's other
% run left out)
runs = C.runs;
parts = split(runs.gravity, " ");
if size(parts, 2) ~= 2
    error("supplementaryTable4:gravity", "Gravity labels must read ""<form> <parameter>"".");
end
form = parts(:, 1);
theta = str2double(parts(:, 2));
base = runs.isBaseline;
dup = ~base & form == form(base) & theta == theta(base);
runs = runs(~dup, :);
form = form(~dup);
theta = theta(~dup);

% Means over the systems of each run: rankings against the baseline's,
% the run's own agreement, and the corridor scores of each phase
rk = C.rankings(C.rankings.metric == opts.Metric, :);
sc = C.scores(C.scores.metric == opts.Metric & C.scores.measure == opts.Measure, :);
n = height(runs);
V = nan(n, 10);
for i = 1:n
    r = rk(rk.id == runs.id(i), :);
    rec = sc(sc.id == runs.id(i) & sc.phase == "recovery", :);
    fail = sc(sc.id == runs.id(i) & sc.phase == "failure", :);
    V(i, :) = [mean(r.spearmanC0), mean(r.spearmanI0), 100 * mean(r.overlapC0), 100 * mean(r.overlapI0), ...
        mean(r.spearmanIC), 100 * mean(r.overlapIC), mean(rec.G_C), mean(rec.G_I), ...
        mean(fail.G_C), mean(fail.G_I)];
end
model = replace(replace(form, "power", "Power"), "exponential", "Exponential");
T = [table(model, theta, runs.id, VariableNames=["Model", "theta", "id"]), ...
    array2table(V, VariableNames=["rsC0", "rsI0", "OC0", "OI0", "rsIC", "OIC", "rhoC", "rhoI", "DfC", "DfI"])];
T.order = double(T.Model ~= "Power");
T = sortrows(T, ["order", "theta"]);
T.order = [];
T.Properties.Description = sprintf("%s, %s; means over 15 systems; baseline %s", opts.Metric, ...
    opts.Measure, C.baseline);
% As printed
D = table(T.Model, compose("%.2f", T.theta), compose("%.3f", T.rsC0), compose("%.3f", T.rsI0), ...
    compose("%.1f", T.OC0), compose("%.1f", T.OI0), compose("%.3f", T.rsIC), compose("%.1f", T.OIC), ...
    compose("%.4f", T.rhoC), compose("%.4f", T.rhoI), compose("%.4f", T.DfC), compose("%.4f", T.DfI), ...
    VariableNames=["Model", "theta", "r_s C0", "r_s I0", "O C0", "O I0", "r_s IC", "O IC", ...
    "rho_r C", "rho_r I", "D_f C", "D_f I"]);
note = sprintf("Supplementary Table 4 (supplementaryTable4.m): %s, %s, means over 15 systems; %d models; baseline %s", ...
    opts.Metric, opts.Measure, height(T), C.baseline);
out = struct("table", T, "display", D, "files", writeTableFiles(T, D, opts.Folder, opts.Name, note));
end
