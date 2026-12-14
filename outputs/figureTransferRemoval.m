function out = figureTransferRemoval(C, opts)
%FIGURETRANSFERREMOVAL  Comment 3-4 figure: rankings and corridor gains against tau.
%
%   out = FIGURETRANSFERREMOVAL(C) draws the comment 3-4 figure from the
%   comparison of compareConfigurations.m, in four panels against the
%   transfer penalty tau, one line per metric, each point the mean over the
%   15 systems:
%     a  Spearman correlation of the connected rankings with the baseline's
%        (tau = 0): how far transfer costs move the connected priorities
%     b  overlap of each run's isolated and connected top-10 lists
%        (percent; lists of C.K stations, which the y label takes to be
%        10, compareConfigurations.m's default): whether the two lenses
%        still disagree
%     c  corridor recovery gain, rho_r(G_C) - rho_r(G_I)
%     d  corridor criticality gain, D_f(G_C) - D_f(G_I)
%   Solid lines with filled markers are whole-station removal with summed
%   ridership; hollow markers, set slightly to the right, are the
%   complete-overlap ridership runs (D17) at their tau; dashed lines with
%   open markers are layer-only removal (comment 4) in c and d, the only
%   panels it can change, since rankings do not depend on the removal mode.
%   Isolated rankings do not depend on tau or on the ridership rule. The
%   tau axis is evenly spaced over the tau values of the whole-station runs
%   with summed ridership (0, 1, 2, 4, 8 in the design, ledger D4); another
%   tau is placed by linear interpolation of the positions.
%
%   Runs are told apart by ridership rule and removal mode only (C.runs),
%   so C must compare runs that differ from the baseline in nothing else,
%   as makeConfigurationOutputs.m passes them (runSet.m's comparable runs,
%   tracker row 40): a run of another gravity model or DomiRank adjacency
%   would join the solid lines, and a run of some metrics only (D43) stops
%   the figure with an error from arrayfun. Runs with complete-overlap
%   ridership and layer-only removal are not drawn.
%
%   out = FIGURETRANSFERREMOVAL(C, Name=Value) sets
%     Measure  performance measure of c and d (default "efficiency")
%     Print    true to draw at print size (decision D65;
%              necStyle().print, necTypeset.m), 183 by 116 mm, in the
%              visual language of Figs. 3, 4 and 6 (decision D88): each
%              metric a wide translucent line with solid markers in its
%              colour of necStyle().metricLineColors, a header block with
%              the panel's letter over each panel (necBanner.m; grey over
%              a and b, the phases' colours over c and d), shorter axis
%              labels, the two failure modes named in the first panel of
%              gains, and one key below the panels (necKeyRow.m). Default
%              false: the figure as drawn for inspection, thin lines in
%              necStyle().metricColors with a legend at the right
%     Focal    the metric drawn heaviest and last at print size, one of
%              necNames().metrics.abbrev (default "RWBC")
%     Folder   save the figure as <Folder>/<Name>.fig and .png
%              (saveFigureFiles.m; default "", nothing saved)
%     Name     file name (default "FigTransferRemoval")
%
%   Errors: figureTransferRemoval:runs when the set has no whole-station
%   run with summed ridership.
%
% OUTPUT  out, a struct:
%   figure  the figure
%   data    table, one row per point drawn: panel ("a" to "d"), metric,
%           id, label, tau, ridership, removal and value (the plotted mean)
%   files   the paths written
%
% See also COMPARECONFIGURATIONS, RUNSET, TABLESENSITIVITY,
%          MAKECONFIGURATIONOUTPUTS, NECNAMES, NECSTYLE, NECBANNER,
%          NECKEYROW.

arguments
    C (1,1) struct
    opts.Measure (1,1) string = "efficiency"
    opts.Print (1,1) logical = false
    opts.Focal (1,1) string = "RWBC"
    opts.Folder (1,1) string = ""
    opts.Name (1,1) string = "FigTransferRemoval"
end

% The metrics and the runs; the tau axis is that of the whole-station runs
% with summed ridership
M = necNames().metrics;
runs = C.runs;
main = runs.ridership == "sum" & runs.removal == "station";
taus = unique(runs.tau(main)).';
if isempty(taus)
    error("figureTransferRemoval:runs", "No whole-station run with summed ridership in the set.");
end
% Position of each tau on the axis (local_pos)
xpos = @(t) arrayfun(@(v) local_pos(taus, v), t);

% Means over the systems, by run and metric
rk = groupsummary(C.rankings, ["id", "metric"], "mean", ["spearmanC0", "overlapIC"]);
sc = C.scores(C.scores.measure == opts.Measure, :);
scR = groupsummary(sc(sc.phase == "recovery", :), ["id", "metric"], "mean", "dG");
scF = groupsummary(sc(sc.phase == "failure", :), ["id", "metric"], "mean", "dG");
% The value of one run and metric in one of these tables
pick = @(G, var, id, met) G.(var)(G.id == id & G.metric == met);

% The four panels: table, variable, scale, layer-only lines or not, letter
panels = struct("G", {rk, rk, scR, scF}, "var", {"mean_spearmanC0", "mean_overlapIC", "mean_dG", "mean_dG"}, ...
    "scale", {1, 100, 1, 1}, "layer", {false, false, true, true}, "tag", {"a", "b", "c", "d"});
% The three kinds of run drawn: whole station with summed ridership,
% complete-overlap ridership, and layer-only removal
kinds = {main, runs.ridership == "largest" & runs.removal == "station", ...
    runs.ridership == "sum" & runs.removal == "layer"};
% The values drawn (out.data), a few hundred rows (AGROW suppressed below):
% by panel and metric, the whole-station runs in the order of tau, the
% complete-overlap runs and, in c and d, the layer-only runs in the order
% of tau
data = table();
for q = 1:4
    pn = panels(q);
    for j = 1:height(M)
        for kd = 1:3
            sel = kinds{kd};
            if ~any(sel) || (kd == 3 && ~pn.layer)
                continue
            end
            y = arrayfun(@(id) pn.scale * pick(pn.G, pn.var, id, M.abbrev(j)), runs.id(sel));
            o = (1:nnz(sel)).';
            if kd ~= 2
                [~, o] = sort(xpos(runs.tau(sel)));
            end
            data = [data; local_rows(pn.tag, M.abbrev(j), runs(sel, :), y(o), o)]; %#ok<AGROW>
        end
    end
end

% The figure: at print size in the language of Figs. 3, 4 and 6 (D88), or
% as drawn for inspection; then the output
if opts.Print
    fig = local_print(data, taus, xpos, opts.Focal);
else
    fig = local_screen(data, taus, xpos);
end
out = struct("figure", fig, "data", data, "files", saveFigureFiles(fig, opts.Folder, opts.Name));
end


function fig = local_print(data, taus, xpos, focal)
%LOCAL_PRINT  The figure at print size (D65), in the visual language of Figs. 3, 4 and 6 (D88).
%   data is out.data, taus the tau axis (1-by-n), xpos the handle that
%   gives a tau's position on it, and focal the abbreviation of the metric
%   drawn heaviest and last. Each metric is a wide translucent line with
%   solid markers (necStyle().markers) in its colour of
%   necStyle().metricLineColors; open markers set to the right are the
%   complete-overlap runs, thin dashed lines with open markers layer-only
%   removal. Each panel carries a header block (necBanner.m), grey over a
%   and b and in the phases' colours over c and d, with its letter. The
%   two failure modes are named once, in the first panel of gains that has
%   layer-only runs: "Layer-specific failure" beside their last points and
%   "Whole-station failure" in a gap between the solid lines to the right
%   of those points (local_gap). One key lies below the panels
%   (necKeyRow.m): the metrics, then the kinds of run drawn. 183 by 116 mm.
nm = necNames();
st = necStyle();
P = st.print;
M = nm.metrics;
nM = height(M);
col = st.metricLineColors;
% The metrics' names in the key: the manuscript calls the efficiency
% metric efficiency loss
label = M.abbrev;
label(label == "Efficiency") = "Efficiency loss";
% The focal metric is drawn last, over the others
isFocal = M.abbrev == focal;
order = [find(~isFocal); find(isFocal)].';
tags = ["a", "b", "c", "d"];
ylab = ["$r_s$ with baseline", "Top-10 overlap (\%)", ...
    "Corridor " + nm.display.rhoR + "(C) $-$ " + nm.display.rhoR + "(I)", ...
    "Corridor " + nm.display.Df + "(C) $-$ " + nm.display.Df + "(I)"];
head = ["Connected rankings against baseline", "Isolated" + char(8211) + "connected agreement", ...
    "Recovery", "Failure"];
hcol = [st.phaseColors.neutral; st.phaseColors.neutral; st.phaseColors.recovery; st.phaseColors.failure];

% Geometry in centimetres: two rows of two plot boxes, a header block over
% each, and the key below
W = P.double / 10;
H = 11.6;
left = 1.42; right = 0.25; gap = 1.55; bottom = 2.02; bh = 0.44; bgap = 0.07; top = 0.14; rowgap = 0.62;
w = (W - left - right - gap) / 2;
h = (H - top - 2 * (bh + bgap) - rowgap - bottom) / 2;
x0 = [left, left + w + gap, left, left + w + gap];
y0 = bottom + [1 1 0 0] * (h + rowgap + bh + bgap);
% Lines and markers, points: the metrics' lines and the focal one's, solid
% and open markers; opacity of the wide lines
lwWide = 2.3; lwFocal = 3.2; ms = 3.6; msOpen = 4.0; alphaLine = 0.42;
fig = figure("Name", "Transfer penalty and removal mode", "Color", "w", "Units", "centimeters", ...
    "Position", [2 2 W H]);
noted = false;
for q = 1:4
    gains = q > 2;
    ax = axes(fig, "Units", "centimeters", "Position", [x0(q), y0(q), w, h]);
    hold(ax, "on")
    % Of each metric: the last layer-only point, and the range of its
    % solid line from that tau on (for the notes)
    xl = nan(nM, 1); yl = nan(nM, 1); lo = nan(nM, 1); hi = nan(nM, 1);
    for j = order
        c = col(j, :);
        mk = st.markers(j);
        % whole station, summed ridership: a wide translucent line with
        % solid markers
        [x, y] = local_points(data, tags(q), M.abbrev(j), "sum", "station", xpos);
        lw = lwWide;
        if isFocal(j)
            lw = lwFocal;
        end
        pl = plot(ax, x, y, "-", "LineWidth", lw);
        pl.Color = [c, alphaLine];
        plot(ax, x, y, "LineStyle", "none", "Marker", mk, "MarkerSize", ms, "Color", c, ...
            "MarkerFaceColor", c, "LineWidth", 0.9);
        % complete-overlap ridership: open markers, set to the right
        [xo, yo] = local_points(data, tags(q), M.abbrev(j), "largest", "station", xpos);
        if ~isempty(xo)
            plot(ax, xo + 0.13, yo, "LineStyle", "none", "Marker", mk, "MarkerSize", msOpen, ...
                "Color", c, "MarkerFaceColor", "w", "LineWidth", 0.8);
        end
        % layer-only removal (c, d): a thin dashed line with open markers
        [xd, yd] = local_points(data, tags(q), M.abbrev(j), "sum", "layer", xpos);
        if ~isempty(xd)
            plot(ax, xd, yd, "--", "Color", c, "LineWidth", 0.7, "Marker", mk, "MarkerSize", ms, ...
                "MarkerFaceColor", "w");
            [xl(j), i] = max(xd);
            yl(j) = yd(i);
            after = x >= xl(j);
            if any(after)
                lo(j) = min(y(after));
                hi(j) = max(y(after));
            end
        end
    end
    % The zero line of the gains; limits around the values drawn (and zero
    % in c and d) with a margin of 7%, and a few ticks
    if gains
        yline(ax, 0, "Color", st.ink, "LineWidth", P.thin);
    end
    lim = local_limits(data.value(data.panel == tags(q)), gains, 0.07);
    set(ax, "XTick", 1:numel(taus), "XTickLabel", string(taus), "XLim", [0.7, numel(taus) + 0.45], ...
        "YLim", lim, "YTick", local_ticks(lim, 6), "Box", "off", "YGrid", "on", "GridColor", P.grid, ...
        "GridAlpha", 1, "GridLineWidth", P.hair, "Layer", "bottom");
    if gains
        xlabel(ax, "Transfer penalty " + nm.display.tau + " (cost units)", "Interpreter", "latex");
    else
        ax.XTickLabel = [];
    end
    ylabel(ax, ylab(q), "Interpreter", "latex");
    % The two failure modes, named once
    if gains && ~noted && any(isfinite(xl))
        noted = true;
        % Height of a line of the notes in the panel's y units
        th = P.small / (h / 2.54 * 72) * diff(lim);
        xn = max(xl) + 0.18;
        % Beside the last layer-only points, at the middle of their
        % values, and clear of the zero line
        yn = mean([min(yl), max(yl)]);
        if abs(yn) < 0.6 * th
            yn = 0.6 * th;
        end
        text(ax, xn, yn, "Layer-specific failure", "Color", st.ink, "HorizontalAlignment", "left", ...
            "VerticalAlignment", "middle", "Interpreter", "none");
        % In a gap between the solid lines that holds a line and a half
        yn = local_gap(lo, hi, 1.5 * th);
        if isfinite(yn)
            text(ax, xn, yn, "Whole-station failure", "Color", st.ink, "HorizontalAlignment", "left", ...
                "VerticalAlignment", "middle", "Interpreter", "none");
        end
    end
end
necTypeset(fig);

% Header blocks and panel letters
for q = 1:4
    necBanner(fig, [x0(q), y0(q) + h + bgap, w, bh], head(q), hcol(q, :), Letter=tags(q));
end

% The key, in two rows: the metrics, then the kinds of run drawn
axK = necPointAxes(fig, [0, 0.10, W, 0.92]);
yy = axK.YLim(2) * [0.74, 0.24];
items = struct("label", cell(1, nM), "sample", cell(1, nM));
for j = 1:nM
    lw = lwWide;
    if isFocal(j)
        lw = lwFocal;
    end
    items(j).label = label(j);
    items(j).sample = @(ax, x, y, wd) local_sample(ax, x, y, wd, col(j, :), st.markers(j), "-", lw, ...
        alphaLine, ms, col(j, :), 0.9);
end
necKeyRow(axK, yy(1), items, Sample=16, Space=13);
ink = st.ink;
items = struct("label", "Whole-station failure, summed ridership", ...
    "sample", @(ax, x, y, wd) local_sample(ax, x, y, wd, ink, "o", "-", lwWide, alphaLine, ms, ink, 0.5));
if any(data.ridership == "largest")
    items(end + 1) = struct("label", "Complete-overlap ridership", ...
        "sample", @(ax, x, y, wd) local_sample(ax, x, y, wd, ink, "o", "none", 0, 1, msOpen, "w", 0.8));
end
if any(data.removal == "layer")
    items(end + 1) = struct("label", "Layer-specific failure", ...
        "sample", @(ax, x, y, wd) local_sample(ax, x, y, wd, ink, "o", "--", 0.7, 1, ms, "w", 0.7));
end
necKeyRow(axK, yy(2), items, Sample=16, Space=13);
end


function fig = local_screen(data, taus, xpos)
%LOCAL_SCREEN  The figure as drawn for inspection: thin lines in the metrics' colours, a legend at the right.
%   data is out.data, taus the tau axis (1-by-n) and xpos the handle that
%   gives a tau's position on it. Colours are necStyle().metricColors.
nm = necNames();
st = necStyle();
M = nm.metrics;
% Lines (solid, complete overlap, layer only, zero) and markers
lw = [1.4 1 1.1 0.5];
ms = [5 6 5];
tags = ["a", "b", "c", "d"];
ylab = ["$r_s$ with baseline (connected)", "Isolated--connected top-10 overlap (\%)", ...
    "Corridor " + nm.display.rhoR + "(C) $-$ " + nm.display.rhoR + "(I)", ...
    "Corridor " + nm.display.Df + "(C) $-$ " + nm.display.Df + "(I)"];
fig = figure("Name", "Transfer penalty and removal mode", "Color", "w", "Units", "centimeters", ...
    "Position", [2 2 21 15]);
tl = tiledlayout(fig, 2, 2, "TileSpacing", "compact", "Padding", "compact");
% hm holds a line of each metric for the legend
hm = gobjects(1, height(M));
for q = 1:4
    gains = q > 2;
    ax = nexttile(tl);
    hold(ax, "on")
    for j = 1:height(M)
        c = st.metricColors(j, :);
        mk = st.markers(j);
        % whole station, summed ridership: a line in the order of tau
        [x, y] = local_points(data, tags(q), M.abbrev(j), "sum", "station", xpos);
        hm(j) = plot(ax, x, y, "-", "Color", c, "LineWidth", lw(1), "Marker", mk, ...
            "MarkerSize", ms(1), "MarkerFaceColor", c);
        % complete-overlap ridership: hollow markers, set to the right
        [x, y] = local_points(data, tags(q), M.abbrev(j), "largest", "station", xpos);
        if ~isempty(x)
            plot(ax, x + 0.12, y, "LineStyle", "none", "Marker", mk, "MarkerSize", ms(2), ...
                "Color", c, "MarkerFaceColor", "w", "LineWidth", lw(2));
        end
        % layer-only removal (c, d): a dashed line in the order of tau
        [x, y] = local_points(data, tags(q), M.abbrev(j), "sum", "layer", xpos);
        if ~isempty(x)
            plot(ax, x, y, "--", "Color", c, "LineWidth", lw(3), "Marker", mk, ...
                "MarkerSize", ms(3), "MarkerFaceColor", "w");
        end
    end
    % The zero line of the gains (c, d); axes, labels and the panel's
    % letter as a title at the upper left (tracker row 55)
    if gains
        yline(ax, 0, "Color", st.ink, "LineWidth", lw(4));
    end
    set(ax, "XTick", 1:numel(taus), "XTickLabel", string(taus), "XLim", [0.7, numel(taus) + 0.4], ...
        "FontSize", 9, "Box", "off", "YGrid", "on", "GridColor", [0.88 0.88 0.88], "GridAlpha", 1)
    ylabel(ax, ylab(q), "Interpreter", "latex", "FontSize", 10)
    if gains
        xlabel(ax, "Transfer penalty " + nm.display.tau + " (cost units, about one hop each)", ...
            "Interpreter", "latex", "FontSize", 10)
    end
    % y limits around the values drawn (and zero in c and d), so that no
    % marker sits on the edge of the plot box (local_limits)
    ax.YLim = local_limits(data.value(data.panel == tags(q)), gains, 0.04);
    title(ax, tags(q), "FontWeight", "bold", "FontSize", 11, "Interpreter", "none")
    ax.TitleHorizontalAlignment = "left";
end
% Legend at the right: the metrics, and proxies (NaN, not drawn) of the
% three line styles
hs = [plot(nan, nan, "-", "Color", st.ink, "Marker", "o", "MarkerFaceColor", st.ink), ...
    plot(nan, nan, "LineStyle", "none", "Color", st.ink, "Marker", "o", "MarkerFaceColor", "w"), ...
    plot(nan, nan, "--", "Color", st.ink, "Marker", "o", "MarkerFaceColor", "w")];
lg = legend([hm, hs], [M.abbrev.', "Whole station, summed", "Complete overlap", "Layer only"], ...
    "FontSize", 9, "NumColumns", 1);
lg.Layout.Tile = "east";
lg.Box = "off";
end


function [x, y] = local_points(data, tag, metric, ridership, removal, xpos)
%LOCAL_POINTS  Positions on the tau axis (xpos) and values of one metric's
%   points of one kind of run (ridership rule and removal mode) in the
%   panel tag, in the order of the rows of data (out.data); empty when the
%   set has no such run.
r = data(data.panel == tag & data.metric == metric & data.ridership == ridership & ...
    data.removal == removal, :);
x = xpos(r.tau);
y = r.value;
end


function local_sample(ax, x, y, wd, c, mk, ls, lw, alpha, ms, face, mlw)
%LOCAL_SAMPLE  A sample of the key: a line of style ls, width lw and
%   opacity alpha in the colour c across the wd points right of x at the
%   height y (no line for ls "none"), and at its middle the marker mk of
%   size ms, face colour face and edge width mlw.
if ls ~= "none"
    pl = plot(ax, [x, x + wd], [y y], ls, "LineWidth", lw);
    pl.Color = [c, alpha];
end
plot(ax, x + wd / 2, y, "LineStyle", "none", "Marker", mk, "MarkerSize", ms, "Color", c, ...
    "MarkerFaceColor", face, "LineWidth", mlw);
end


function y = local_gap(lo, hi, need)
%LOCAL_GAP  Middle of a gap between ranges of values, for a note.
%   lo and hi are the ends of the ranges (NaN entries are left out) and
%   need a width. The ranges that meet are merged; y is the middle of the
%   highest gap between them that is at least need wide, else of the
%   widest gap, and NaN when they leave no gap.
B = sortrows([lo(:), hi(:)]);
B = B(all(isfinite(B), 2), :);
y = NaN;
if isempty(B)
    return
end
R = B(1, :);
for i = 2:size(B, 1)
    if B(i, 1) <= R(end, 2)
        R(end, 2) = max(R(end, 2), B(i, 2));
    else
        R(end + 1, :) = B(i, :); %#ok<AGROW>
    end
end
g = [R(1:end - 1, 2), R(2:end, 1)];
if isempty(g)
    return
end
wd = g(:, 2) - g(:, 1);
k = find(wd >= need, 1, "last");
if isempty(k)
    [~, k] = max(wd);
end
y = mean(g(k, :));
end


function t = local_ticks(lim, n)
%LOCAL_TICKS  Tick values within lim (1-by-2, ascending) at the smallest
%   step of 1, 2 or 5 times a power of ten that gives at most n of them.
k = floor(log10(diff(lim))) - 1;
for s = [1 2 5 10 20 50 100] * 10 ^ k
    t = (ceil(lim(1) / s - 1e-9):floor(lim(2) / s + 1e-9)) * s;
    if numel(t) <= n
        break
    end
end
end


function lim = local_limits(v, withZero, margin)
%LOCAL_LIMITS  Axis limits around the finite values v, and zero if
%   withZero, with a margin of the share margin of their range on each
%   side. Equal values (a panel whose runs all agree, as in a small test
%   set) get a margin of that share of their size, at least of 1; no
%   finite value gives [-1, 1].
v = v(isfinite(v));
if withZero
    v = [v(:); 0];
end
if isempty(v)
    lim = [-1, 1];
    return
end
lim = [min(v), max(v)];
pad = margin * diff(lim);
if pad <= 0
    pad = margin * max(abs(lim(2)), 1);
end
lim = lim + [-1, 1] * pad;
end


function p = local_pos(taus, v)
%LOCAL_POS  Position of a tau value on the evenly spaced tau axis.
%   taus holds the axis's tau values (1-by-n, ascending) and v one tau; p
%   is the index of v in taus or, for a tau not on the axis, the position
%   that linear interpolation (extrapolation outside) of the indices gives.
p = find(taus == v, 1);
if isempty(p)          % a tau without a whole-station run: interpolate on the axis
    p = interp1(taus, 1:numel(taus), v, "linear", "extrap");
end
end


function T = local_rows(tag, metric, runs, y, o)
%LOCAL_ROWS  Rows of out.data for the points of one line or marker set.
%   tag is the panel ("a" to "d"), metric the metric's abbreviation, runs
%   the rows of C.runs drawn, y the values plotted and o the order of runs
%   in which y was plotted; T has one row per point: panel, metric, id,
%   label, tau, ridership, removal, value.
r = runs(o, :);
T = table(repmat(string(tag), numel(y), 1), repmat(metric, numel(y), 1), r.id, r.label, r.tau, ...
    r.ridership, r.removal, y, VariableNames=["panel", "metric", "id", "label", "tau", ...
    "ridership", "removal", "value"]);
end
