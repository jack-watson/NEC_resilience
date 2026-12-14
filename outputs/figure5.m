function out = figure5(R, opts)
%FIGURE5  Fig. 6 (Rev1's Fig. 5): local against corridor scores, isolated and connected, for closeness and RWBC.
%
%   out = FIGURE5(R) draws, for closeness and RWBC, each layer's local
%   score (x) against its corridor score (y) under the isolated (hollow
%   marker) and the connected order (filled), joined by a line
%   (displacementPlot.m): recovery rho_r on the top row and failure-phase
%   criticality D_f = 1 - rho_f on the bottom row. The right column shows
%   the means by scale (regional, urban, Amtrak) for closeness, betweenness
%   and RWBC (bosWashMain.m Section 14), with Amtrak's failure-phase means
%   in an inset at the lower right. The scores are R.scores.<measure>.FR
%   (resilienceScores.m), whose metrics are taken to be the six of
%   necNames().metrics in their order (makeOutputs.m refuses a run of some
%   metrics only).
%
%   out = FIGURE5(R, Measure=m, Folder=folder) draws performance measure m
%   (default: the first of the run) and saves the figure as
%   <folder>/Fig5_displacement.fig and .png; Name=name names the files
%   instead (default "Fig5_displacement"). For a run of the rev1 preset
%   the figure is Rev1's: its axis limits, set by hand for network
%   efficiency, its labels (1 - rho_f) and its legends inside the panels.
%   For any other run it is Fig. 6 of the Rev2 manuscript (D58; tracker
%   rows 54-55): the limits follow the data (shared by the panels of a
%   row, in steps of 0.05), the failure axes are labelled D_f, the
%   criticality-screening score (D56), the metrics by their abbreviations
%   (RWBC), the right column titled, and the figure 25 by 18 cm. The two
%   panels of the right column are square, with equal x and y ranges, so
%   that their plot boxes are of one size and, as in Rev1, as tall as
%   those of the first two columns where the figure is wide enough; the
%   three columns of panels share the width in proportion to what their
%   plot boxes need at that height (local_spans). The legends sit below
%   the panels (scales and orders) and at their right (the metrics of the
%   scale means). Amtrak's failure-phase means are, as in Rev1, an inset
%   of the failure means' panel: at the corner where the panel's limits
%   need the least extension to keep its marks clear of the inset
%   (local_insetRoom; the lower left for the baseline run), with its tick
%   labels on the sides that face the panel's inside. The inset is an
%   axes of the figure (tag "inset"), placed by the panel's plot box once
%   the layout is final (local_placeInset): a figure resized afterwards
%   needs it placed again. Print=true draws that figure at print size in
%   the style of the display items (decision D65; necStyle().print,
%   necTypeset.m): 183 by 132 mm, the markers and lines scaled to it,
%   Arial words and LaTeX math; the rev1 preset ignores it.
%
% OUTPUT  out, a struct:
%   figure  the figure
%   data    measure, and FR, the scores drawn (R.scores.<m>.FR)
%   files   the paths written
%
% See also DISPLACEMENTALLMETRICS, DISPLACEMENTPLOT, RESILIENCESCORES,
%          SAVEFIGUREFILES.

arguments
    R (1,1) struct
    opts.Measure (1,1) string = string(R.scores.measures(1))
    opts.Folder (1,1) string = ""
    opts.Name (1,1) string = "Fig5_displacement"
    opts.Print (1,1) logical = false
end

% Scores, metric labels, layer colours and the metrics' markers
st = necStyle();
nm = necNames();
FRmatAll = R.scores.(opts.Measure).FR;
E_lbls_all = nm.metrics.label.';
scCols = st.layerColors;
mStyles = st.markers;
% Rev1's figure for the rev1 preset; Rev2's labels and limits otherwise
rev1 = isfield(R, "cfg") && isfield(R.cfg, "preset") && R.cfg.preset == "rev1";
if ~rev1
    E_lbls_all = nm.metrics.abbrev.';
end
[lblR, lblF, lblRhat, lblFhat] = local_labels(rev1);
% Rev2: limits shared by the panels of a row, from closeness and RWBC
limR = local_lim(FRmatAll(:, :, [2 5], 1));
limF = local_lim(FRmatAll(:, :, [2 5], 2));
% Rev2: the grid columns that each column of panels spans; and the inset
% of Amtrak's failure-phase means, in shares of the side of its panel's
% plot box: the largest size of its own plot box, its gap from the panel's
% axes and the least clearance of the panel's marks
span = local_spans(limR, limF);
ins = struct("size", [0.36 0.30], "gap", 0.03, "clear", 0.04);

% Left two columns: closeness (2) and RWBC (5), recovery on the top row
% and failure below; axList keeps their axes
fcbd2 = figure("Name", "Displacement scatter plot, cls/btw/diff, fail + recov");
pIdx = [2,5];
if rev1
    tiledlayout(2,3,'TileSpacing','compact','Padding','compact')
else
    % Rev2: a grid of sixty columns, shared by the three columns of
    % panels (local_spans)
    fcbd2.Units = "centimeters";
    fcbd2.Position = [2 2 25 18];
    if opts.Print
        fcbd2.Position = [2 2 st.print.double / 10, 13.2];
    end
    tiledlayout(2,sum(span),'TileSpacing','compact','Padding','compact')
end
axList = gobjects(2,3);

for ii = 1:2
    % FR columns: 1 corridor connected, 2 corridor isolated, 3 layer
    % connected, 4 layer isolated; last index 1 recovery, 2 failure
    GsNoNR = FRmatAll(:, 1, pIdx(ii), 1); GsNoNF = FRmatAll(:, 1, pIdx(ii), 2);
    GsIndvR = FRmatAll(:, 2, pIdx(ii), 1); GsIndvF = FRmatAll(:, 2, pIdx(ii), 2);
    SsNoNR = FRmatAll(:, 3, pIdx(ii), 1); SsNoNF = FRmatAll(:, 3, pIdx(ii), 2);
    SsIndvR = FRmatAll(:, 4, pIdx(ii), 1); SsIndvF = FRmatAll(:, 4, pIdx(ii), 2);

    % Recovery: local (x) against corridor (y); y label on the first column
    spii = local_tile(rev1, 1, ii, span); hold on
    axLbls = [lblR(1), ""];
    if ii == 1, axLbls(2) = lblR(2); end
    displacementPlot(SsNoNR, GsNoNR, SsIndvR, GsIndvR, scCols, E_lbls_all(pIdx(ii)) + local_sep(rev1) + "Recovery", axLbls, mStyles(pIdx(ii)));

    % Legend on the second panel: the lines of layers 15 (urban), 3
    % (regional) and 9 (Amtrak) for the scales, and proxy markers outside
    % the axes for the orders; no y tick labels there
    if ii > 1
        sc3 = scatter(1000, 1000, 40, [0.3 0.3 0.3], MarkerFaceAlpha=0.8, LineWidth=1);
        sc4 = scatter(1000, 1000, 50, [0.3 0.3 0.3], "filled", MarkerFaceAlpha=0.8);
        if rev1
            l1 = legend([spii.Children(5), spii.Children(17), spii.Children(11), sc4, sc3],...
                [ "Urban", "Regional", "Intercity", "Global $(G)$", "Local ($S$)"], Interpreter="latex", Location="southeast", FontSize=12);
            l1.NumColumns = 2; l1.Title.String = "$\quad \quad$ System scale $\quad \quad$    Prioritization strategy $\quad$";
        else
            % Rev2: the scales and the two orders, below the panels
            l1 = legend([spii.Children(5), spii.Children(17), spii.Children(11), sc4, sc3],...
                ["Urban", "Regional", "Intercity", "Connected order ($C$)", "Isolated order ($I$)"], ...
                Interpreter="latex", FontSize=12, NumColumns=5, Box="off");
            l1.Layout.Tile = "south";
        end
        spii.YTickLabel = [];
    end
    % Square axes with Rev1's limits, or the data's (Rev2)
    axis(spii,'tight'); squareAxes(spii); daspect([1 1 1])
    if rev1
        xlim([0.2, 0.5]); ylim([0.5, 1])
    else
        xlim(limR(1, :)); ylim(limR(2, :))
    end
    axList(ii,1) = spii;

    % Failure: D_f = 1 - rho_f, local against corridor, with Rev1's limits
    % or the data's
    spii = local_tile(rev1, 2, ii, span); hold on
    axLbls = [lblF(1), ""];
    if ii == 1, axLbls(2) = lblF(2); end
    displacementPlot(SsNoNF, GsNoNF, SsIndvF, GsIndvF, scCols, E_lbls_all(pIdx(ii)) + local_sep(rev1) + "Failure", axLbls, mStyles(pIdx(ii)));
    axis(spii,'tight'); squareAxes(spii); daspect([1 1 1])
    if rev1
        xlim([0.58, 1]); ylim([0, 0.7])
    else
        xlim(limF(1, :)); ylim(limF(2, :))
    end
    if ii > 1, spii.YTickLabel = []; end
    axList(ii,2) = spii;
end

% Right column, panels 3 (recovery) and 6 (failure): the means by scale
% (scaleInds: regional, urban, Amtrak) of closeness (2), betweenness (4)
% and RWBC (5), connected filled and isolated hollow, joined by a line;
% Amtrak's failure-phase means go to an inset at the lower right
lStyles = ["-", "-", "-", "-", "-"];
scaleInds = {1:8, 10:15, 9};
pIdx = [2, 4, 5];  pltArr = gobjects(numel(pIdx),2,3); % CC, BC, RWBC
axArr = gobjects(2,1); axArr(1) = local_tile(rev1, 1, 3, span); axArr(2) = local_tile(rev1, 2, 3, span);

for ii = 1:numel(pIdx)
    pii = pIdx(ii);
    for ik = 1:2
        if rev1
            nexttile(3*ik); hold on
        else
            hold(axArr(ik), "on")
        end
        % The inset of Amtrak's failure-phase means, made once, over the
        % failure means: Rev1's at a place set by hand; Rev2's an axes of
        % the figure, placed in the panel once the layout is final
        if ii == 1 && ik == 2
            if rev1
                subAx6 = axes(Position=[.715 .055 .11 .11], YAxisLocation="right", XAxisLocation="top");
                hold on; box on; daspect([1 1 1])
            else
                subAx6 = axes(fcbd2, Position=[.7 .1 .1 .1], Tag="inset", ...
                    XTickLabelRotation=0, YTickLabelRotation=0);
                hold(subAx6, "on"); box(subAx6, "on"); daspect(subAx6, [1 1 1])
            end
        end
        % Each scale: the line between its two means, then the connected mean
        % filled and the isolated mean hollow
        for ij = 1:numel(scaleInds)
            if isscalar(scaleInds{ij}) && scaleInds{ij} == 9 && ik == 2
                tgtAx = subAx6;
            else
                tgtAx = axArr(ik);
            end
            pltArr(ii,ik,ij) = plot(tgtAx, mean(FRmatAll(scaleInds{ij}, 3:4, pii, ik), 1)', mean(FRmatAll(scaleInds{ij}, 1:2, pii, ik), 1)',...
                lStyles(pii), LineWidth=5.3, Color=[scCols(scaleInds{ij}(1),:) 0.2]);
            scatter(tgtAx, mean(FRmatAll(scaleInds{ij}, 3, pii, ik)), mean(FRmatAll(scaleInds{ij}, 1, pii, ik)),...
                70, scCols(scaleInds{ij}(1),:), mStyles(pii), "filled", MarkerFaceAlpha=0.8)
            scatter(tgtAx, mean(FRmatAll(scaleInds{ij}, 4, pii, ik)), mean(FRmatAll(scaleInds{ij}, 2, pii, ik)),...
                55, scCols(scaleInds{ij}(1),:), mStyles(pii), MarkerFaceAlpha=0.8, LineWidth=1)
        end
        % Back to the panel for daspect (LAXES suppressed: six calls)
        axes(axArr(ik)); daspect([1 1 1]);  %#ok<LAXES>
    end
end

% Rev1's limits of the recovery means and the inset's ticks, or for Rev2
% the data's limits and two ticks of the inset; the axis labels of the
% right column (hats: means over a scale)
if rev1
    xlim(axArr(1), [0.2808 0.4831]); ylim(axArr(1), [0.7201 0.9651])
    subAx6.YTick = [0.57, 0.61]; subAx6.XTick = [0.73, 0.77];
else
    axis(subAx6, "tight")
    subAx6.XLim = subAx6.XLim + [-1 1] * 0.15 * max(diff(subAx6.XLim), 0.01);
    subAx6.YLim = subAx6.YLim + [-1 1] * 0.15 * max(diff(subAx6.YLim), 0.01);
    subAx6.XTick = local_ticks2(subAx6.XLim);
    subAx6.YTick = local_ticks2(subAx6.YLim);
    % The scale means with a margin of 5% of their range, so that no
    % marker sits on the edge of the plot box, then in square plot boxes
    % of equal x and y ranges (squareAxes.m): the two panels' plot boxes
    % are of one size, as tall as those of the first two columns
    for a = axArr.'
        axis(a, "tight")
        a.XLim = a.XLim + [-1 1] * 0.05 * diff(a.XLim);
        a.YLim = a.YLim + [-1 1] * 0.05 * diff(a.YLim);
        squareAxes(a); daspect(a, [1 1 1])
    end
end
axLbls = [lblRhat; lblFhat];
xlabel(axArr(1), axLbls(1,1), Interpreter="latex", FontSize=14)
xlabel(axArr(2), axLbls(2,1), Interpreter="latex", FontSize=14)
ylabel(axArr(1), axLbls(1,2), Interpreter="latex", FontSize=14)
ylabel(axArr(2), axLbls(2,2), Interpreter="latex", FontSize=14)
if ~rev1
    title(axArr(1), "Scale means, Recovery", Interpreter="latex", FontSize=14)
    title(axArr(2), "Scale means, Failure", Interpreter="latex", FontSize=14)
end

% Legend of the metrics from proxy markers outside the axes, with the
% limits restored after drawing them
axes(axArr(1)); scArr = gobjects(3,1);
axLims = [axArr(1).XLim; axArr(1).YLim];
for jj = 1:numel(pIdx)
    pjj = pIdx(jj);
    scArr(jj) = scatter(axArr(1), 1000, 1000, 70, [0.3 0.3 0.3], mStyles(pjj), "filled", MarkerFaceAlpha=0.8);
end
axArr(1).XLim = axLims(1,:); axArr(1).YLim = axLims(2,:);
if rev1
    l3 = legend(scArr, ["Closeness", "Betweenness", "$\omega$-Betweenness"], Interpreter="latex", Location="southwest", FontSize=12);
    l3.Title.String = "Metric";
else
    % Rev2: the metrics of the right column, at the right of the panels
    l3 = legend(scArr, nm.metrics.abbrev(pIdx).', Interpreter="latex", FontSize=12, Box="off");
    l3.Title.String = "Metric (scale means)";
    l3.Layout.Tile = "east";
end

% Rev2: room for the inset at a corner of the failure means, now that the
% legends, which take room from the panels, are in place: its plot box
% with its gap, its tick labels and the clearance. The tick labels take
% four characters beside the inset and a line above or below it (fs + 8
% and 0.65 fs + 4.5 points, measured at 6 and 10 points), in the type the
% figure will have; the clearance is at least three quarters of that
% type's size. Both are shares of the panel's side as it stands: at print
% size the print type then leaves the panels larger, and these a smaller
% share
if ~rev1
    drawnow
    fs = subAx6.FontSize;
    if opts.Print
        fs = st.print.tick;
    end
    b = local_plotBox(axArr(2));
    side = min(b(3:4));
    foot = local_insetSize(subAx6, ins) + ins.gap + ([1 0.65] * fs + [8 4.5]) / side + ...
        max(ins.clear, 0.75 * fs / side);
    [lim, corner] = local_insetRoom(local_marks(axArr(2)), [axArr(2).XLim; axArr(2).YLim], foot);
    axArr(2).XLim = lim(1, :); axArr(2).YLim = lim(2, :);
end

% Every second tick on the six panels; for Rev2 the x ticks from the
% second where the first sits within 8% of the range from the lower
% limit, so that the x and y tick labels do not meet at the lower left
% corner. At print size (D65) the ticks of the smaller panels are already
% few: each axis is thinned only where it has more than four ticks (the
% x ticks from the second where the first sits at the lower left
% corner), and the ticks are fixed, since the print type's smaller font
% would otherwise add more; with the ticks outward, tick labels at the
% corner do not meet
axList = reshape(axList,[6,1]); axList(5:6) = axArr; drawnow
for ij = 1:6
    if opts.Print && ~rev1
        a = axList(ij);
        if numel(a.XTick) > 4
            x0 = 1 + (a.XTick(1) - a.XLim(1) < 0.08 * diff(a.XLim));
            a.XTick = a.XTick(x0:2:numel(a.XTick));
        else
            a.XTick = a.XTick;
        end
        if numel(a.YTick) > 4
            a.YTick = a.YTick(1:2:numel(a.YTick));
        else
            a.YTick = a.YTick;
        end
        continue
    end
    if string(class(axList(ij))) == "matlab.graphics.axis.Axes"
        x0 = 1;
        if ~rev1 && axList(ij).XTick(1) - axList(ij).XLim(1) < 0.08 * diff(axList(ij).XLim)
            x0 = 2;
        end
        axList(ij).XTick = axList(ij).XTick(x0:2:numel(axList(ij).XTick));
        axList(ij).YTick = axList(ij).YTick(1:2:numel(axList(ij).YTick));
    end
end

% At print size (D65): marks scaled to the size, then the print type
if opts.Print && ~rev1
    local_printMarks(fcbd2);
    necTypeset(fcbd2);
end
% Rev2: the layout final, the inset at its corner of the failure means'
% plot box
if ~rev1
    drawnow
    local_placeInset(subAx6, axArr(2), corner, ins);
end

% The figure, the scores drawn and the files written
out = struct("figure", fcbd2, "data", struct("measure", opts.Measure, "FR", FRmatAll), ...
    "files", saveFigureFiles(fcbd2, opts.Folder, opts.Name));
end


function local_printMarks(fig)
%LOCAL_PRINTMARKS  Markers and lines of the screen figure scaled to print
%   size (D65): marker areas to 35%, marker edges at most 0.6 pt, and the
%   wide translucent lines between the two orders to half their width.
for h = findall(fig, "Type", "scatter").'
    h.SizeData = h.SizeData * 0.35;
    h.LineWidth = min(h.LineWidth, 0.6);
end
for h = findall(fig, "Type", "line").'
    if h.LineWidth > 3
        h.LineWidth = h.LineWidth / 2;
    end
end
end


function ax = local_tile(rev1, r, c, span)
%LOCAL_TILE  The axes of row r and column c of the figure's grid, made by
%   nexttile: Rev1's 2-by-3 grid, or Rev2's grid of sum(span) columns,
%   where the panel column c spans span(c) of them (local_spans).
if rev1
    ax = nexttile((r - 1) * 3 + c);
else
    first = cumsum([1, span(1:end - 1)]);
    ax = nexttile((r - 1) * sum(span) + first(c), [1, span(c)]);
end
end


function span = local_spans(limR, limF)
%LOCAL_SPANS  Rev2's grid: the columns, of sixty, that each of the three
%   columns of panels spans, in proportion to the width its plot boxes
%   need at one height: the shape of the plot boxes (x range over y range,
%   the axis scales being equal: the wider of the two rows for the first
%   two columns, kept within 0.3 and 3, and 1 for the square scale means)
%   and the room between plot boxes, which a tiled layout keeps the same
%   for every tile (0.3 of the height: about 14 mm of 49 at print size).
%   Where the figure is wide enough for these widths, as for the baseline
%   run's efficiency, the six plot boxes are of one height.
a = max(diff(limR(1, :)) / diff(limR(2, :)), diff(limF(1, :)) / diff(limF(2, :)));
a = min(max(a, 0.3), 3);
w = [a, a, 1] + 0.3;
span = round(60 * w / sum(w));
span(3) = 60 - span(1) - span(2);
end


function P = local_marks(ax)
%LOCAL_MARKS  The points of the marks of an axes, n-by-2: its markers, and
%   25 points along each segment of its lines.
P = zeros(0, 2);
t = linspace(0, 1, 25).';
for h = findobj(ax, "Type", "line").'
    x = h.XData(:); y = h.YData(:);
    for k = 1:numel(x) - 1
        P = [P; x(k) + t * (x(k + 1) - x(k)), y(k) + t * (y(k + 1) - y(k))]; %#ok<AGROW>
    end
end
for h = findobj(ax, "Type", "scatter").'
    P = [P; h.XData(:), h.YData(:)]; %#ok<AGROW>
end
P = P(all(isfinite(P), 2), :);
end


function s = local_insetSize(ax, ins)
%LOCAL_INSETSIZE  The inset's plot box, [w h] in shares of the side of its
%   panel's plot box: the largest box of its shape (x range over y range,
%   its axis scales being equal) within ins.size.
a = diff(ax.XLim) / diff(ax.YLim);
s = min(ins.size(1), ins.size(2) * a) * [1, 1 / a];
end


function [lim, corner] = local_insetRoom(P, lim, foot)
%LOCAL_INSETROOM  Limits of a square panel that leave a corner free for an inset.
%   [lim, corner] = LOCAL_INSETROOM(P, lim, foot) takes the panel's limits
%   lim ([x; y], of equal ranges), the points P of its marks (n-by-2,
%   local_marks) and the inset's footprint foot ([w h] in shares of the
%   panel's side: the inset with its gap, tick labels and clearance). For
%   each corner it extends the limits on the corner's two sides by one
%   length, in steps of 1% of the range (at most three times the range),
%   until no point lies in the footprint, and it returns the limits of the
%   corner that needs the least, with corner = [right, top]. On a tie the
%   first of lower left (Rev1's corner), lower right, upper left and upper
%   right. The ranges stay equal.
lim0 = lim;
step = 0.01 * diff(lim0(1, :));
best = inf;
for c = [0 0; 1 0; 0 1; 1 1].'
    for n = 0:300
        l = lim0;
        l(1, 1 + c(1)) = l(1, 1 + c(1)) + (2 * c(1) - 1) * n * step;
        l(2, 1 + c(2)) = l(2, 1 + c(2)) + (2 * c(2) - 1) * n * step;
        % Each point's distance from the corner's two edges, in shares of
        % the side
        d = abs(P - [l(1, 1 + c(1)), l(2, 1 + c(2))]) ./ [diff(l(1, :)), diff(l(2, :))];
        if ~any(d(:, 1) < foot(1) & d(:, 2) < foot(2))
            break
        end
    end
    if n < best
        best = n; lim = l; corner = logical(c.');
    end
end
end


function local_placeInset(ax, panel, corner, ins)
%LOCAL_PLACEINSET  The inset at its corner of its panel's plot box.
%   LOCAL_PLACEINSET(ax, panel, corner, ins) gives the inset ax its plot
%   box (local_insetSize) at ins.gap of the side from the two edges of the
%   corner ([right, top]) of the plot box of panel, normalized to the
%   figure, with its tick labels on the sides that face the panel's inside
%   and ticks as long as the panel's.
b = local_plotBox(panel);
side = min(b(3:4));
s = local_insetSize(ax, ins) * side;
g = ins.gap * side;
xy = b(1:2) + g;
if corner(1), xy(1) = b(1) + b(3) - g - s(1); end
if corner(2), xy(2) = b(2) + b(4) - g - s(2); end
set(ax, "Units", "points", "Position", [xy, s]);
ax.Units = "normalized";
loc = ["right", "left"; "top", "bottom"];
ax.YAxisLocation = loc(1, 1 + corner(1));
ax.XAxisLocation = loc(2, 1 + corner(2));
ax.TickLength = panel.TickLength * max(b(3:4)) / max(s);
end


function b = local_plotBox(ax)
%LOCAL_PLOTBOX  The plot box of an axes, [x y w h] in points from the
%   lower-left corner of its figure (tightPosition; an axes of a tiled
%   layout has its normalized position within the layout's outer box).
fig = ancestor(ax, "figure");
u = fig.Units; fig.Units = "points"; F = fig.Position(3:4); fig.Units = u;
u = ax.Units; ax.Units = "normalized"; b = tightPosition(ax); ax.Units = u;
tl = ax.Parent;
if isa(tl, "matlab.graphics.layout.TiledChartLayout")
    u = tl.Units; tl.Units = "normalized"; o = tl.OuterPosition; tl.Units = u;
    b = [o(1:2) + b(1:2) .* o(3:4), b(3:4) .* o(3:4)];
end
b = b .* [F, F];
end


function [lblR, lblF, lblRhat, lblFhat] = local_labels(rev1)
%LOCAL_LABELS  Axis labels of the recovery and failure panels, [x, y], and
%   of the right column's scale means: Rev1's (1 - rho_f), or Rev2's D_f
%   (the criticality-screening score, D56).
if rev1
    lblR = ["$\rho_{\textrm{r }}(S)$", "$\rho_{\textrm{r }}(G)$"];
    lblF = ["$1 - \rho_{\textrm{f }}(S)$", "$1 - \rho_{\textrm{f }}(G)$"];
    lblRhat = ["$\hat{\rho}_{\textrm{r }}(S)$", "$\hat{\rho}_{\textrm{r }}(G)$"];
    lblFhat = ["$1 - \hat{\rho}_{\textrm{f }}(S)$", "$1 - \hat{\rho}_{\textrm{f }}(G)$"];
else
    lblR = ["$\rho_r(S^k)$", "$\rho_r(G^k)$"];
    lblF = ["$D_f(S^k)$", "$D_f(G^k)$"];
    lblRhat = ["$\hat{\rho}_r(S^k)$", "$\hat{\rho}_r(G^k)$"];
    lblFhat = ["$\hat{D}_f(S^k)$", "$\hat{D}_f(G^k)$"];
end
end


function s = local_sep(rev1)
%LOCAL_SEP  Separator of a panel title's metric and phase: Rev1's " , ",
%   or ", " (Rev2).
if rev1
    s = " , ";
else
    s = ", ";
end
end


function lim = local_lim(F)
%LOCAL_LIM  Rev2's axis limits of one row of panels, [x; y]: the range of
%   the local scores (x; FR columns 3-4) and of the corridor scores (y;
%   columns 1-2) over the systems and metrics of F (K x 4 x metrics), with
%   a margin of 0.02, rounded out to steps of 0.05.
x = F(:, 3:4, :);
y = F(:, 1:2, :);
r = @(v) [floor((min(v(:)) - 0.02) / 0.05) * 0.05, ceil((max(v(:)) + 0.02) / 0.05) * 0.05];
lim = [r(x); r(y)];
end


function t = local_ticks2(lim)
%LOCAL_TICKS2  Two round ticks inside the limits lim of the inset: the
%   values at a quarter and three quarters of the range, far enough apart
%   for their labels on the inset's short axes, rounded to two decimals
%   (three if the two would coincide).
t = round(lim(1) + diff(lim) * [1 3] / 4, 2);
if t(1) == t(2)
    t = round(lim(1) + diff(lim) * [1 3] / 4, 3);
end
end
