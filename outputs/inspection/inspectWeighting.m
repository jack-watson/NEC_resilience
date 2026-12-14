function out = inspectWeighting(R, opts)
%INSPECTWEIGHTING  System weights, weighted means and the reporting rule's statistics (comments 2 and 5).
%
%   out = INSPECTWEIGHTING(R) draws three panels from the comparison step's
%   reporting table (reportingStats.m, tracker row 30; R.compare.reporting)
%   and system-level table (quadrantCounts.m;
%   R.compare.quadrants.exact.cases), for one performance measure
%   (default "efficiency"):
%     a  each system's weight: its share of the stations (N_k) and of the
%        ridership (R_k) of the 15 systems (the reporting table's weights,
%        R.compare.reporting.Properties.UserData.weights)
%     b  the means of rho_r and D_f over all systems, by phase, scope and
%        lens, for the run's metrics pooled (six in a full run):
%        unweighted, node-weighted and ridership-weighted
%     c  the per-case ratios C/I of corridor D_f (one point per system and
%        metric, log scale) by scale, with the three relative statistics of
%        decision D27 as ticks: the ratio of means (headline), the median
%        and the mean of ratios, which small isolated baselines inflate;
%        reportingStats.m's percent changes x are drawn as ratios 1 + x/100
%   The points of c are jittered vertically by a random stream of their own
%   (threefry4x64_20, seed 1), so the figure repeats and the global random
%   stream is untouched. Inspection figure (D40) of tracker row 34.
%
%   out = INSPECTWEIGHTING(R, Name=Value) sets
%     Measure  ["efficiency"] the performance measure
%     Folder   [""] folder of the files <Folder>/<Name>.fig and .png
%              (saveFigureFiles.m); "" saves none
%     Name     ["Insp5c_weighting"] file name without extension
%
% INPUT
%   R    a run state with the Rev2 tables of the comparison step
%        (cfg.reporting = "absoluteFirst", the rev2 preset):
%        R.compare.reporting and R.compare.quadrants
%
% OUTPUT
%   out  struct: figure; data, with weights (the weights table, Table 1
%        order), shares (15-by-2: stations, ridership), means (the eight
%        rows of b: row, unweighted, node, ridership) and cases (the
%        failure-phase cases of the measure); files, the two saved paths or
%        an empty string array
%
% See also REPORTINGSTATS, QUADRANTCOUNTS, TABLEWEIGHTEDMEANS,
%          INSPECTIONFIGURES.

arguments
    R (1,1) struct
    opts.Measure (1,1) string = "efficiency"
    opts.Folder (1,1) string = ""
    opts.Name (1,1) string = "Insp5c_weighting"
end

nm = necNames();
st = necStyle();
% The reporting table and its system weights, in Table 1 order
Rp = R.compare.reporting;
W = Rp.Properties.UserData.weights;
o = nm.order.table1;
sys = nm.layers.name(o);
[~, loc] = ismember(sys, W.system);
W = W(loc, :);
% Each system's share of the stations and of the ridership
shares = [W.nStations / sum(W.nStations), W.ridership / sum(W.ridership)];

fig = figure("Name", "Weighting and reporting", "Color", "w", "Units", "centimeters", "Position", [2 2 30 13]);
tl = tiledlayout(fig, 1, 3, "TileSpacing", "compact", "Padding", "compact");

% a  Weights: shares of the stations (grey) and of the ridership (blue)
ax = nexttile(tl);
b = barh(ax, 1:numel(sys), 100 * shares, "grouped", "BarWidth", 0.8, "EdgeColor", "none");
b(1).FaceColor = st.grey; b(2).FaceColor = st.groupColors(1, :);
set(ax, "YDir", "reverse", "YTick", 1:numel(sys), "YTickLabel", sys, "FontSize", 8, "Box", "off", ...
    "XGrid", "on", "GridColor", [0.88 0.88 0.88], "GridAlpha", 1)
xlabel(ax, "Share of the 15 systems (%)")
legend(ax, ["Stations N_k", "Ridership R_k"], "Location", "southeast", "Box", "off", "FontSize", 8)
title(ax, "a  System weights", "FontWeight", "normal", "FontSize", 10)

% b  Means of the pooled metrics over all systems, unweighted and
% weighted, for each phase, scope and lens
ax = nexttile(tl);
hold(ax, "on")
S = Rp(Rp.measure == opts.Measure & Rp.metric == "All" & Rp.scaleGroup == "All", :);
rows = strings(0, 1); V = zeros(0, 3);
for ph = ["recovery", "failure"]
    for sc = ["corridor", "local"]
        % The C and I rows of this phase and scope: unweighted, node-weighted
        % and ridership-weighted means
        r = S(S.phase == ph & S.scope == sc, :);
        sym = "rho_r"; if ph == "failure", sym = "D_f"; end
        rows = [rows; sym + " " + sc + ", C"; sym + " " + sc + ", I"]; %#ok<AGROW>
        V = [V; r.C, r.C_node, r.C_ridership; r.I, r.I_node, r.I_ridership]; %#ok<AGROW>
    end
end
% One marker style per weighting (the columns of V)
y = 1:numel(rows);
mk = ["o", "s", "d"];
cols = [st.grey; st.metricColors(2, :); st.groupColors(1, :)];
h = gobjects(1, 3);
for c = 1:3
    h(c) = plot(ax, V(:, c), y, "LineStyle", "none", "Marker", mk(c), "MarkerSize", 6, ...
        "MarkerFaceColor", cols(c, :), "MarkerEdgeColor", "w");
end
set(ax, "YDir", "reverse", "YTick", y, "YTickLabel", rows, "YLim", [0.5, numel(rows) + 0.5], ...
    "FontSize", 8, "Box", "off", "XGrid", "on", "GridColor", [0.88 0.88 0.88], "GridAlpha", 1, ...
    "TickLabelInterpreter", "none")
xlabel(ax, "Mean score, six metrics pooled")
legend(ax, h, ["Unweighted", "Node-weighted", "Ridership-weighted"], "Location", "southeast", ...
    "Box", "off", "FontSize", 8)
title(ax, "b  Weighted means (" + nm.measures.label(nm.measures.name == opts.Measure) + ")", ...
    "FontWeight", "normal", "FontSize", 10)

% c  Per-case ratios C/I of corridor D_f by scale, with the reporting
% statistics of D27
ax = nexttile(tl);
hold(ax, "on")
cases = R.compare.quadrants.exact.cases;
cases = cases(cases.measure == opts.Measure & cases.phase == "failure", :);
scales = ["Urban", "Regional", "Intercity"];
% Vertical jitter from a random stream of its own (seed 1): the figure
% repeats, and the global stream is left untouched
rng = RandStream("threefry4x64_20", "Seed", 1);
for s = 1:3
    r = cases(cases.scale == scales(s), :);
    ratio = r.G_C ./ r.G_I;
    yj = s + 0.28 * (rand(rng, numel(ratio), 1) - 0.5);
    scatter(ax, ratio, yj, 14, st.scaleColors(s, :), "filled", "MarkerFaceAlpha", 0.55);
    % The scale's D27 statistics, percent changes, as ratios: ratio of means
    % thick, median thin, mean of ratios dotted
    q = Rp(Rp.measure == opts.Measure & Rp.phase == "failure" & Rp.scope == "corridor" & ...
        Rp.metric == "All" & Rp.scaleGroup == scales(s), :);
    stats = 1 + [q.ratioOfMeans, q.median, q.meanOfRatios] / 100;
    plot(ax, stats(1) * [1 1], s + [-0.3 0.3], "-", "Color", "k", "LineWidth", 2);
    plot(ax, stats(2) * [1 1], s + [-0.3 0.3], "-", "Color", st.ink, "LineWidth", 1);
    plot(ax, stats(3) * [1 1], s + [-0.3 0.3], ":", "Color", st.ink, "LineWidth", 1.5);
end
xline(ax, 1, "Color", st.grey);
% Log axis over all the ratios (from 0.9 or lower), with the ticks inside
allRatio = cases.G_C ./ cases.G_I;
ticks = [0.5 0.8 1 1.25 1.5 2 3 5 10 20 50];
xl = [min(0.9, 0.95 * min(allRatio)), 1.08 * max(allRatio)];
ticks = ticks(ticks >= xl(1) & ticks <= xl(2));
set(ax, "XScale", "log", "XLim", xl, "XTick", ticks, "XTickLabel", string(ticks), ...
    "YDir", "reverse", "YTick", 1:3, "YTickLabel", scales, "YLim", [0.5 3.5], ...
    "FontSize", 8, "Box", "off", "XGrid", "on", "GridColor", [0.88 0.88 0.88], "GridAlpha", 1)
xlabel(ax, "Corridor D_f ratio, connected / isolated (log scale)")
% Legend entries for the three ticks
hh = [plot(ax, nan, nan, "-k", "LineWidth", 2), plot(ax, nan, nan, "-", "Color", st.ink), ...
    plot(ax, nan, nan, ":", "Color", st.ink, "LineWidth", 1.5)];
legend(ax, hh, ["Ratio of means", "Median ratio", "Mean of ratios"], "Location", "southeast", ...
    "Box", "off", "FontSize", 8)
title(ax, "c  Per-case ratios and the reporting rule (D27)", "FontWeight", "normal", "FontSize", 10)

data = struct("weights", W, "shares", shares, "means", table(rows, V(:, 1), V(:, 2), V(:, 3), ...
    VariableNames=["row", "unweighted", "node", "ridership"]), "cases", cases);
out = struct("figure", fig, "data", data, "files", saveFigureFiles(fig, opts.Folder, opts.Name));
end
