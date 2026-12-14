function out = inspectGravityModels(C, opts)
%INSPECTGRAVITYMODELS  Trip demand, RWBC's rankings, lens agreement and scores under the 22 gravity models (comments 5 and 6).
%
%   out = INSPECTGRAVITYMODELS(C) draws the gravity runs of tracker row 45
%   against the baseline, from compareConfigurations.m's result C for the
%   baseline and the gravity runs, for RWBC (the one metric whose ranking
%   uses the gravity model; the runs held RWBC alone under decision D43 and
%   hold all six since D78).
%   Each gravity model is one point on the x axis: the exponential family
%   at theta = 0.5, 0.75, ..., 3 on the left and the power family on the
%   right, the baseline's model (power 1.5) marked by a dotted line; a run
%   other than the baseline with the baseline's model (grav_power_1.50 in
%   the rev2 set) is left out. The values are means over the 15 systems:
%     a  the share of the modeled corridor trips between stations that
%        share no system (D21), and under Rev1's rule
%     b  the Spearman correlation of RWBC's connected and isolated rankings
%        with the baseline's
%     c  agreement of RWBC's isolated and connected rankings: Spearman,
%        top-10 overlap and kappa (tie-aware, as the comparison step
%        reports them)
%     d  RWBC's corridor change dG = score(G_C) - score(G_I) by measure,
%        recovery (rho_r, solid) and failure (D_f, dashed)
%     e  RWBC's local change dS = score(S_C) - score(S_I), likewise
%     f  RWBC's cases (15 systems, both phases) whose dG or dS has another
%        sign than in the baseline, by measure
%   The theta values of the two families are not comparable: each is the
%   parameter of its own distance decay. Inspection figure (D40) of tracker
%   row 45.
%
%   out = INSPECTGRAVITYMODELS(C, Name=Value) sets
%     Metric  ["RWBC"] the metric the gravity runs rerun (necNames
%             abbreviation)
%     Folder  [""] folder of the files <Folder>/<Name>.fig and .png
%             (saveFigureFiles.m); "" saves none
%     Name    ["Insp5d_gravityModels"] file name without extension
%
% INPUT
%   C  compareConfigurations.m's result for the baseline and the gravity
%      runs (or the same tables read from Gravity_runs.csv, _rankings.csv
%      and _scores.csv): runs (id, gravity as "<family> <theta>",
%      isBaseline, crossShare, crossShareRev1), rankings (id, metric,
%      spearmanC0, spearmanI0, spearmanIC, overlapIC, kappaIC) and scores
%      (id, measure, phase, metric, dG, dS, dG0, dS0)
%
% OUTPUT
%   out  struct: figure; data, one row per run drawn in x order (id,
%        family, theta, x and the plotted means); files, the two saved
%        paths or an empty string array
%
% See also COMPARECONFIGURATIONS, INSPECTSIGNROBUSTNESS, MAKEANALYSISOUTPUTS.

arguments
    C (1,1) struct
    opts.Metric (1,1) string = "RWBC"
    opts.Folder (1,1) string = ""
    opts.Name (1,1) string = "Insp5d_gravityModels"
end

nm = necNames();
st = necStyle();
% The runs, one per gravity model: the family and theta of each, the
% baseline's model once
runTbl = C.runs;
runTbl.id = string(runTbl.id);
runTbl.gravity = string(runTbl.gravity);
runTbl.isBaseline = logical(runTbl.isBaseline);
isDup = ~runTbl.isBaseline & runTbl.gravity == runTbl.gravity(find(runTbl.isBaseline, 1));
runTbl = runTbl(~isDup, :);
famName = extractBefore(runTbl.gravity, " ");
thetaVal = str2double(extractAfter(runTbl.gravity, " "));
families = ["exponential", "power"];
thetaAll = unique(thetaVal).';
xPos = nan(height(runTbl), 1);
for f = 1:numel(families)
    k = famName == families(f);
    [~, at] = ismember(thetaVal(k), thetaAll);
    xPos(k) = at + (f - 1) * (numel(thetaAll) + 1);
end
[xPos, o] = sort(xPos);
runTbl = runTbl(o, :);
famName = famName(o);
thetaVal = thetaVal(o);
xBase = xPos(runTbl.isBaseline);

% Means over the systems of the metric's rankings and scores, per run
rk = C.rankings(string(C.rankings.metric) == opts.Metric, :);
rk.id = string(rk.id);
sc = C.scores(string(C.scores.metric) == opts.Metric, :);
sc.id = string(sc.id);
sc.measure = string(sc.measure);
sc.phase = string(sc.phase);
perRun = @(T, v, keep) arrayfun(@(k) mean(T.(v)(T.id == runTbl.id(k) & keep), "omitnan"), (1:height(runTbl)).');
allRows = @(T) true(height(T), 1);
measures = intersect(nm.measures.name, unique(sc.measure), "stable").';
mc = st.measureColors;
phases = ["recovery", "failure"];
lineSpec = ["-", "--"];

fig = figure("Name", "Gravity models", "Color", "w", "Units", "centimeters", "Position", [2 2 30 16]);
tl = tiledlayout(fig, 2, 3, "TileSpacing", "compact", "Padding", "compact");
data = table(runTbl.id, famName, thetaVal, xPos, VariableNames=["id", "family", "theta", "x"]);

% a  Cross-system trips under both rules
ax = nexttile(tl);
hold(ax, "on")
data.crossShare = 100 * runTbl.crossShare;
data.crossShareRev1 = 100 * runTbl.crossShareRev1;
h1 = local_lines(ax, xPos, data.crossShare, famName, st.ink, "-", "o", true);
h2 = local_lines(ax, xPos, data.crossShareRev1, famName, st.grey, "-", "square", true);
local_axes(ax, xPos, thetaVal, famName, xBase);
ylabel(ax, "Cross-system trips (%)")
legend(ax, [h1 h2], ["Shared-system rule (D21)", "Rev1 rule"], "Location", "southwest", "Box", "off", "FontSize", 7)
title(ax, "a  Modeled trips between systems", "FontWeight", "normal", "FontSize", 9)

% b  Rankings against the baseline's
ax = nexttile(tl);
hold(ax, "on")
data.spearmanC0 = perRun(rk, "spearmanC0", allRows(rk));
data.spearmanI0 = perRun(rk, "spearmanI0", allRows(rk));
h1 = local_lines(ax, xPos, data.spearmanC0, famName, st.groupColors(1, :), "-", "o", true);
h2 = local_lines(ax, xPos, data.spearmanI0, famName, st.groupColors(2, :), "-", "o", false);
local_axes(ax, xPos, thetaVal, famName, xBase);
ylabel(ax, "Spearman with the baseline")
legend(ax, [h1 h2], ["Connected ranking", "Isolated ranking"], "Location", "southwest", "Box", "off", "FontSize", 7)
title(ax, "b  " + opts.Metric + " rankings against the baseline's", "FontWeight", "normal", "FontSize", 9)

% c  Isolated against connected ranking
ax = nexttile(tl);
hold(ax, "on")
data.spearmanIC = perRun(rk, "spearmanIC", allRows(rk));
data.overlapIC = perRun(rk, "overlapIC", allRows(rk));
data.kappaIC = perRun(rk, "kappaIC", allRows(rk));
h1 = local_lines(ax, xPos, data.spearmanIC, famName, st.groupColors(1, :), "-", "o", true);
h2 = local_lines(ax, xPos, data.overlapIC, famName, st.groupColors(2, :), "-", "square", true);
h3 = local_lines(ax, xPos, data.kappaIC, famName, st.grey, "-", "diamond", true);
local_axes(ax, xPos, thetaVal, famName, xBase);
ylabel(ax, "Isolated-connected agreement")
legend(ax, [h1 h2 h3], ["Spearman", "Top-10 overlap", "\kappa"], "Location", "southwest", "Box", "off", ...
    "FontSize", 7, "NumColumns", 3)
title(ax, "c  " + opts.Metric + ": isolated against connected ranking", "FontWeight", "normal", "FontSize", 9)

% d, e  Corridor and local differences by measure and phase
diffs = ["dG", "dS"];
labels = ["d  " + opts.Metric + ": corridor change dG", "e  " + opts.Metric + ": local change dS"];
for d = 1:2
    ax = nexttile(tl);
    hold(ax, "on")
    yline(ax, 0, "Color", st.ink);
    hm = gobjects(numel(measures), 1);
    for i = 1:numel(measures)
        for p = 1:2
            keep = sc.measure == measures(i) & sc.phase == phases(p);
            y = perRun(sc, diffs(d), keep);
            data.(diffs(d) + "_" + measures(i) + "_" + phases(p)) = y;
            hp = local_lines(ax, xPos, y, famName, mc(i, :), lineSpec(p), "o", p == 1);
            if p == 1
                hm(i) = hp;
            end
        end
    end
    local_axes(ax, xPos, thetaVal, famName, xBase);
    ylabel(ax, "Mean over the systems")
    if d == 1
        legend(ax, hm, nm.measures.label(ismember(nm.measures.name, measures)), "Location", "best", ...
            "Box", "off", "FontSize", 7)
    end
    title(ax, labels(d), "FontWeight", "normal", "FontSize", 9)
end

% f  Cases whose sign differs from the baseline's, by measure
ax = nexttile(tl);
hold(ax, "on")
for i = 1:numel(measures)
    keep = sc.measure == measures(i);
    isFlip = sign(sc.dG) ~= sign(sc.dG0) | sign(sc.dS) ~= sign(sc.dS0);
    nFlip = arrayfun(@(k) nnz(isFlip & keep & sc.id == runTbl.id(k)), (1:height(runTbl)).');
    data.("signChanges_" + measures(i)) = nFlip;
    local_lines(ax, xPos, nFlip, famName, mc(i, :), "-", "o", true);
end
local_axes(ax, xPos, thetaVal, famName, xBase);
ylabel(ax, "Cases with another sign (of 30)")
title(ax, "f  " + opts.Metric + ": dG or dS changes sign", "FontWeight", "normal", "FontSize", 9)
title(tl, "Gravity models against the baseline (power 1.5, dotted); left: exponential, right: power; " + ...
    opts.Metric + "; d-e solid: recovery, dashed: failure", "FontSize", 10)

out = struct("figure", fig, "data", data, "files", saveFigureFiles(fig, opts.Folder, opts.Name));
end


function h = local_lines(ax, xPos, y, famName, col, style, marker, filled)
%LOCAL_LINES  One line per family of gravity models, broken between them.
%   h = LOCAL_LINES(ax, xPos, y, famName, col, style, marker, filled) plots
%   y at xPos with line style style and marker marker in colour col, one
%   line per family of famName, filled markers when filled, and returns
%   the last line drawn (for a legend).
face = col;
if ~filled
    face = [1 1 1];
end
h = gobjects(1);
for f = unique(famName, "stable").'
    k = famName == f;
    h = plot(ax, xPos(k), y(k), style, "Color", col, "Marker", marker, "MarkerFaceColor", face, ...
        "MarkerSize", 4, "LineWidth", 1.3);
end
end

function local_axes(ax, xPos, thetaVal, famName, xBase)
%LOCAL_AXES  Theta axis: ticks at theta = 0.5, 1, ..., 3 of each family,
%   a light line between the families and a dotted line at the baseline.
tick = abs(thetaVal * 2 - round(thetaVal * 2)) < 1e-9;
xline(ax, xBase, ":", "Color", [0 0 0], "LineWidth", 1);
if numel(unique(famName)) > 1
    xGap = mean([max(xPos(famName == famName(1))), min(xPos(famName ~= famName(1)))]);
    xline(ax, xGap, "-", "Color", [0.8 0.8 0.8]);
end
set(ax, "XTick", xPos(tick), "XTickLabel", compose("%g", thetaVal(tick)), ...
    "XLim", [min(xPos) - 0.6, max(xPos) + 0.6], "FontSize", 8, "Box", "off", "YGrid", "on", ...
    "GridColor", [0.88 0.88 0.88], "GridAlpha", 1)
xlabel(ax, "\theta: exponential (left), power (right)")
end
