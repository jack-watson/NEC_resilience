function out = figureDecomposition(R, opts)
%FIGUREDECOMPOSITION  Corridor accessibility change by user group, per system (comment 6).
%
%   out = FIGUREDECOMPOSITION(R) draws the common-unit decomposition of
%   comment 6 (Rev2 Revision Plan; accessibilityDecomposition.m, tracker
%   row 28) from R.compare.decomposition, for one metric (default "RWBC"):
%   for each system, bars about zero for the change from the isolated to
%   the connected order of the phase-mean demand-weighted accessibility of
%     own trips    both ends at the system's stations (W_k)
%     cross trips  one end at its stations (X_k)
%     other trips  neither end (Y_k)
%   with the net change, their sum (the corridor change), as a diamond.
%   All are percent of the intact corridor accessibility A_G(0), so they
%   share one unit and one baseline. Left, recovery: the change in rho_r
%   (positive = the connected order restores accessibility faster). Right,
%   failure: the change in D_f, which is minus the change in accessibility
%   (positive = the connected order removes accessibility faster, the
%   higher criticality score). Systems in the order of Table 1.
%
%   out = FIGUREDECOMPOSITION(R, Name=Value) sets
%     Metric  the metric whose orders are compared, one of
%             necNames().metrics.abbrev (default "RWBC")
%     Display "inspection" (default): the figure's title above the
%             panels and the systems' short names (necNames name); or
%             "manuscript", Fig. 5 of the Rev2 manuscript (D58; tracker
%             row 55): no title, the panel letters a (recovery) and b
%             (failure), and the names of Table 1 (tableName)
%     Print   true to draw at print size (decision D65; necStyle().print,
%             necTypeset.m), 183 by 96 mm, in the visual language of
%             Figs. 3, 4 and 6 (decision D88): the bars in a dark shade,
%             the colour and a pale tint of the focal system's scale
%             colour (necStyle().scaleInk), the net change in the
%             corridor gold, pale bands of the scales behind the rows, a
%             header block in each phase's colour (necBanner.m) in place
%             of the titles, one x range for both panels and one key
%             below them (necKeyRow.m). Default false: the figure as
%             drawn for inspection, in the groups' colours
%             (necStyle().groupColors), each panel with its own x range
%     Folder  save the figure as <Folder>/<Name>.fig and .png
%             (saveFigureFiles.m; default "", nothing saved)
%     Name    file name (default "FigDecomposition")
%
%   Errors: figureDecomposition:missing when the run did not measure
%   accessibility (no R.compare.decomposition); figureDecomposition:systems
%   when a system has no row of the metric in a phase, as for a metric the
%   run did not compute.
%
% OUTPUT  out, a struct:
%   figure  the figure
%   data    recovery and failure, tables of the values drawn (system, own,
%           cross, other and net, percent of A_G(0)); metric; baseline,
%           A_G(0) (R.compare.decompositionInfo.baseline)
%   files   the paths written
%
% See also ACCESSIBILITYDECOMPOSITION, COMPARELENSES, MAKEOUTPUTS, NECNAMES,
%          NECSTYLE, NECBANNER, NECKEYROW.

arguments
    R (1,1) struct
    opts.Metric (1,1) string = "RWBC"
    opts.Display (1,1) string {mustBeMember(opts.Display, ["inspection", "manuscript"])} = "inspection"
    opts.Print (1,1) logical = false
    opts.Folder (1,1) string = ""
    opts.Name (1,1) string = "FigDecomposition"
end
manuscript = opts.Display == "manuscript";

% The decomposition exists only where the run measured accessibility
if ~isfield(R.compare, "decomposition")
    error("figureDecomposition:missing", "The run did not measure accessibility (tracker row 28).");
end
% The metric's rows; the systems in the order of Table 1; the groups
nm = necNames();
Dt = R.compare.decomposition;
Dt = Dt(Dt.metric == opts.Metric, :);
o = nm.order.table1;
names = nm.layers.name(o);
labels = names;
if manuscript
    labels = nm.layers.tableName(o);
end
phases = ["recovery", "failure"];
grp = nm.groups;

% The values drawn, percent of A_G(0): in each phase the change of each
% group and the net change of the corridor, the systems in order. Recovery
% is the change in rho_r, failure the change in D_f
data = struct();
V = cell(1, 2);
net = cell(1, 2);
for p = 1:2
    % The phase's rows in the order of the systems
    rows = Dt(Dt.phase == phases(p), :);
    [tf, loc] = ismember(names, rows.system);
    if ~all(tf)
        error("figureDecomposition:systems", "Missing systems in the %s rows.", phases(p));
    end
    rows = rows(loc, :);
    if p == 1
        V{p} = 100 * [rows.dA_own, rows.dA_cross, rows.dA_other];
        net{p} = 100 * rows.dA_total;
    else
        V{p} = 100 * [rows.dDf_own, rows.dDf_cross, rows.dDf_other];
        net{p} = 100 * rows.dDf_total;
    end
    data.(phases(p)) = table(names, V{p}(:, 1), V{p}(:, 2), V{p}(:, 3), net{p}, ...
        VariableNames=["system", "own", "cross", "other", "net"]);
end
data.metric = opts.Metric;
data.baseline = R.compare.decompositionInfo.baseline;

% The figure: at print size in the language of Figs. 3, 4 and 6 (D88), or
% as drawn for inspection; then the output
sym = [nm.display.rhoR, nm.display.Df];
scale = nm.layers.scaleLabel(o);
if opts.Print
    fig = local_print(V, net, labels, scale, sym, grp, manuscript);
else
    fig = local_screen(V, net, labels, scale, sym, grp, manuscript, opts.Metric);
end
out = struct("figure", fig, "data", data, "files", saveFigureFiles(fig, opts.Folder, opts.Name));
end


function fig = local_print(V, net, labels, scale, sym, grp, letters)
%LOCAL_PRINT  The figure at print size (D65), in the visual language of Figs. 3, 4 and 6 (D88).
%   V and net are 1-by-2 cells (recovery, failure) of the K-by-3 values of
%   the groups (own, cross, other) and the K-by-1 net changes, percent of
%   A_G(0); labels and scale the systems' names and scale labels (K-by-1
%   strings, the scale labels fields of necStyle().scaleInk); sym the two
%   phases' symbols (LaTeX); grp necNames().groups; letters true to set
%   the panel letters a and b. Hue is the scale of the focal system: its
%   own, cross and other trips are three bars from zero in a dark shade,
%   the colour and a pale tint of the scale's colour. The net change is a
%   diamond in the corridor gold. Pale bands of the scales lie behind the
%   rows, each panel carries a header block in its phase's colour
%   (necBanner.m), the panels share one x range, both being percent of
%   A_G(0), and one key lies below them (necKeyRow.m): the groups as grey
%   shades, the net change, then the scales. 183 by 96 mm.
st = necStyle();
P = st.print;
K = numel(labels);
phase = ["Recovery", "Failure"];
phaseCol = [st.phaseColors.recovery; st.phaseColors.failure];
% Shades of a colour: own trips (dark), cross trips (the colour) and other
% trips (pale)
shade = @(c) [0.60 * c; c; 0.34 * c + 0.66];

% Geometry in centimetres: two plot boxes, a header block over each, the
% systems' names left of the first and the key below
W = P.double / 10;
H = 9.6;
left = 3.55; right = 0.30; gap = 0.60; bottom = 1.72; bh = 0.46; top = 0.14; bgap = 0.07;
w = (W - left - right - gap) / 2;
h = H - top - bh - bgap - bottom;
fig = figure("Name", "Accessibility decomposition", "Color", "w", "Units", "centimeters", ...
    "Position", [2 2 W H]);

% One x range for both panels, with a margin so that no diamond sits on
% the edge of a plot box (a margin of 0.04 when every value is zero)
vals = [V{1}, net{1}; V{2}, net{2}];
lim = [min([vals(:); 0]), max([vals(:); 0])];
pad = 0.045 * diff(lim);
if pad <= 0
    pad = 0.04;
end
lim = lim + [-1, 1] * pad;
xt = local_ticks(lim, 6);
% First and last row of each run of systems of one scale, for the bands
first = [1; find(scale(2:end) ~= scale(1:end - 1)) + 1];
last = [first(2:end) - 1; K];
% Offsets of the three bars about a system's row, and their half-height
off = [-0.25, 0, 0.25];
hb = 0.115;
for p = 1:2
    ax = axes(fig, "Units", "centimeters", "Position", [left + (p - 1) * (w + gap), bottom, w, h]);
    hold(ax, "on")
    % Pale bands of the scales behind the rows, and grid lines over them
    for r = 1:numel(first)
        patch(ax, lim([1 2 2 1]), [first(r) - 0.5, first(r) - 0.5, last(r) + 0.5, last(r) + 0.5], ...
            st.scaleInk.(scale(first(r))), "FaceAlpha", 0.07, "EdgeColor", "none");
    end
    for x = xt
        line(ax, [x x], [0.5, K + 0.5], "Color", [0.80 0.80 0.80], "LineWidth", P.hair);
    end
    % The groups' bars from zero (none for a value of zero)
    for i = 1:K
        cols = shade(st.scaleInk.(scale(i)));
        for g = 1:3
            v = V{p}(i, g);
            if isfinite(v) && v ~= 0
                rectangle(ax, "Position", [min(0, v), i + off(g) - hb, abs(v), 2 * hb], ...
                    "FaceColor", cols(g, :), "EdgeColor", "none");
            end
        end
    end
    % The zero line, and the net change of the corridor as gold diamonds
    line(ax, [0 0], [0.5, K + 0.5], "Color", st.ink, "LineWidth", P.thin);
    plot(ax, net{p}, 1:K, "d", "MarkerSize", 4.3, "MarkerFaceColor", st.corridor, ...
        "MarkerEdgeColor", [0.15 0.15 0.15], "LineWidth", 0.4);
    % No y axis; the systems' names as texts left of the first panel
    set(ax, "YDir", "reverse", "YLim", [0.5, K + 0.5], "XLim", lim, "XTick", xt, "YTick", [], ...
        "Box", "off", "YColor", "none", "Layer", "top", "TickLabelInterpreter", "none", "Color", "none");
    if p == 1
        dx = 0.12 / w * diff(lim);
        for i = 1:K
            text(ax, lim(1) - dx, i, labels(i), "HorizontalAlignment", "right", ...
                "VerticalAlignment", "middle", "Interpreter", "none", "Clipping", "off");
        end
    end
    xlabel(ax, sym(p) + "(C) $-$ " + sym(p) + "(I) (\% of $A_G(0)$)", "Interpreter", "latex");
end
necTypeset(fig);

% Header blocks, with the panel letters of the manuscript display
for p = 1:2
    letter = "";
    if letters
        letter = string(char('a' + p - 1));
    end
    necBanner(fig, [left + (p - 1) * (w + gap), bottom + h + bgap, w, bh], phase(p), phaseCol(p, :), ...
        Letter=letter);
end

% The key: the groups as grey shades, the net change, then the scales
axK = necPointAxes(fig, [0, 0.10, W, 0.50]);
greys = shade([0.45 0.45 0.45]);
swatch = @(c) @(ax, x, y, wd) rectangle(ax, "Position", [x, y - 3, wd, 6], "FaceColor", c, ...
    "EdgeColor", "none");
diamond = @(ax, x, y, wd) plot(ax, x + wd / 2, y, "d", "MarkerSize", 4.3, "MarkerFaceColor", st.corridor, ...
    "MarkerEdgeColor", [0.15 0.15 0.15], "LineWidth", 0.4);
lab = grp.label + " ($" + grp.symbol + "$)";
items = struct("label", {lab(1), lab(2), lab(3), "Net (corridor)", "", "Urban", "Regional", "Intercity"}, ...
    "sample", {swatch(greys(1, :)), swatch(greys(2, :)), swatch(greys(3, :)), diamond, [], ...
    swatch(st.scaleInk.Urban), swatch(st.scaleInk.Regional), swatch(st.scaleInk.Intercity)});
necKeyRow(axK, axK.YLim(2) / 2, items);
end


function fig = local_screen(V, net, labels, scale, sym, grp, manuscript, metric)
%LOCAL_SCREEN  The figure as drawn for inspection: grouped bars in the groups' colours, a title on each panel.
%   V, net, labels, scale, sym and grp as in local_print; manuscript true
%   for the manuscript display (panel letters, no title of the figure);
%   metric names the orders in the figure's title.
st = necStyle();
K = numel(labels);
phase = ["Recovery", "Failure"];
fig = figure("Name", "Accessibility decomposition", "Color", "w", "Units", "centimeters", ...
    "Position", [2 2 19 12.5]);
tl = tiledlayout(fig, 1, 2, "TileSpacing", "compact", "Padding", "compact");
for p = 1:2
    % The groups as grouped horizontal bars, the net change as diamonds
    ax = nexttile(tl);
    hold(ax, "on")
    y = 1:K;
    b = barh(ax, y, V{p}, "grouped", "BarWidth", 0.82, "EdgeColor", "none");
    for g = 1:3
        b(g).FaceColor = st.groupColors(g, :);
    end
    hn = scatter(ax, net{p}, y, 30, "k", "filled", "Marker", "d");
    % The zero line, and rules between Amtrak, the urban and the regional
    % systems
    xline(ax, 0, "Color", st.ink, "LineWidth", 0.75);
    sep = [1.5, 1.5 + nnz(scale == "Urban")];
    for s = sep
        yline(ax, s, "Color", st.grey, "LineWidth", 0.5);
    end
    % Axes, the system names on the left panel only, labels and title
    set(ax, "YDir", "reverse", "YTick", y, "YLim", [0.4, K + 0.6], "TickLabelInterpreter", "tex", ...
        "FontSize", 9, "Box", "off", "XGrid", "on", "GridColor", [0.85 0.85 0.85], "GridAlpha", 1)
    % x limits with a margin of 4% of the range, so that no diamond sits
    % on the edge of the plot box (a margin of 0.04 when every value is
    % zero)
    lim = [min([V{p}(:); net{p}; 0]), max([V{p}(:); net{p}; 0])];
    pad = 0.04 * diff(lim);
    if pad <= 0
        pad = 0.04;
    end
    ax.XLim = lim + [-1, 1] * pad;
    if p == 1
        ax.YTickLabel = labels;
    else
        ax.YTickLabel = [];
    end
    xlabel(ax, "Change in " + sym(p) + " (\% of $A_G(0)$)", "Interpreter", "latex", "FontSize", 10)
    title(ax, phase(p) + ": " + sym(p) + "(C) $-$ " + sym(p) + "(I)", "Interpreter", "latex", ...
        "FontSize", 11, "FontWeight", "normal")
    if manuscript
        % The panel letter, outside the plot box at its upper left, at
        % the height of the title, which the layout leaves room for
        text(ax, -0.02, 1.005, char('a' + p - 1), "Units", "normalized", "FontWeight", "bold", ...
            "FontSize", 12, "HorizontalAlignment", "right", "VerticalAlignment", "bottom");
    end
end
% One legend below the panels, and the title of the figure
lg = legend([b, hn], [grp.label + " ($" + grp.symbol + "$)"; "Net (corridor)"], ...
    "Interpreter", "latex", "Orientation", "horizontal", "FontSize", 9);
lg.Layout.Tile = "south";
lg.Box = "off";
if ~manuscript
    title(tl, "Demand-weighted accessibility by user group, " + metric + " orders", ...
        "FontSize", 11, "FontWeight", "normal")
end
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
