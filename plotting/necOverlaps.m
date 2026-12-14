function T = necOverlaps(fig, opts)
%NECOVERLAPS  Elements of a figure that intersect when they should not, or fall outside it.
%
%   T = NECOVERLAPS(fig) checks a figure drawn in the print style (decision
%   D65) for unintended overlaps and lists them, one row per finding:
%     text-text     two texts whose boxes intersect (the pieces of one
%                   necRichText.m label count as one text)
%     text-near     two texts whose boxes do not intersect but come within
%                   Gap of each other, which reads as touching (the rows
%                   of one legend excepted)
%     text-axes     a text over the plot box of an axes other than its own
%     labels-axes   the tick and axis labels of an axes (its tight inset)
%                   over the plot box of another axes
%     labels-labels the tight boxes (plot box with tick and axis labels) of
%                   two axes intersecting
%     legend-data   a legend over plotted points of an axes it covers
%     legend-text   a legend over a text or another legend
%     outside       an element beyond the figure's edges
%   Boxes are in points. A text's box is its extent; a LaTeX text's extent
%   is trimmed of the room MATLAB leaves around it (0.15 em at each side,
%   0.25 em below, 0.1 em above), and a necRichText.m label's box is the
%   one it recorded. Texts with no colour (necTypeset.m placeholders) or
%   none visible are skipped, as are axes that are not visible, apart from
%   legend axes (tag necLegend).
%
%   T = NECOVERLAPS(fig, Name=Value) sets
%     Tolerance  overlap below which boxes are taken as touching, points
%                (default 0.5)
%     Gap        distance between two texts below which they are listed
%                as near, points (default 1)
%     Ignore     graphics objects to leave out (default none)
%     Print      print the findings (default true)
%
% OUTPUT  T, a table: kind, a and b (descriptions of the two elements),
%   overlap (points: the smaller side of the intersection; for text-near
%   minus the distance between the two boxes; for legend-data the number
%   of points covered)
%
% See also NECTYPESET, NECRICHTEXT, NECLEGEND, MAKEDISPLAYITEMS.

arguments
    fig (1,1) matlab.ui.Figure
    opts.Tolerance (1,1) double = 0.5
    opts.Gap (1,1) double = 1
    opts.Ignore = gobjects(0)
    opts.Print (1,1) logical = true
end
drawnow
F = local_figPoints(fig);
tol = opts.Tolerance;
rows = cell(0, 4);

% --- The elements ---------------------------------------------------------
axs = findall(fig, "Type", "axes");
isLeg = string(get(axs, "Tag")) == "necLegend";
plotAxes = axs(~isLeg & string(get(axs, "Visible")) == "on");
legAxes = axs(isLeg);
A = struct("h", {}, "inner", {}, "tight", {}, "name", {});
for ax = plotAxes(:).'
    if ismember(ax, opts.Ignore), continue, end
    [inner, tight] = local_axesBoxes(ax, F);
    A(end + 1) = struct("h", ax, "inner", inner, "tight", tight, "name", local_axesName(ax)); %#ok<AGROW>
end
% Texts: necRichText groups as one box; others by extent
X = struct("h", {}, "box", {}, "name", {}, "ax", {});
seen = [];
for h = findall(fig, "Type", "text").'
    if ismember(h, opts.Ignore) || h.Visible == "off" || isequal(h.Color, "none") || ...
            all(strlength(string(h.String)) == 0) || all(string(h.String) == string(char(160)))
        continue
    end
    % (texts of an invisible axes are still drawn, so they are kept)
    ax = ancestor(h, "axes");
    if isempty(ax), continue, end
    ud = h.UserData;
    if h.Tag == "necRich" && isstruct(ud) && isfield(ud, "group")
        if ismember(ud.group, seen), continue, end
        seen(end + 1) = ud.group; %#ok<AGROW>
        b = local_toFigure(ud.box, ax, F);
        name = "text """ + local_groupString(fig, ud.group) + """";
    else
        b = local_textBox(h, ax, F);
        if isempty(b), continue, end
        name = "text """ + join(string(h.String), " ") + """";
    end
    X(end + 1) = struct("h", h, "box", b, "name", name, "ax", ax); %#ok<AGROW>
end
% Legends: necLegend axes, and visible native legends
G = struct("h", {}, "box", {}, "name", {});
for la = legAxes(:).'
    G(end + 1) = struct("h", la, "box", local_box(la, "Position", F), "name", "legend"); %#ok<AGROW>
end
for lg = findall(fig, "Type", "legend").'
    if lg.Visible == "on" && ~ismember(lg, opts.Ignore)
        G(end + 1) = struct("h", lg, "box", local_box(lg, "Position", F), "name", "native legend"); %#ok<AGROW>
    end
end

% --- Text against text, plot boxes and the figure -------------------------
for i = 1:numel(X)
    for j = i + 1:numel(X)
        o = local_overlap(X(i).box, X(j).box);
        d = local_distance(X(i).box, X(j).box);
        oneLegend = X(i).ax == X(j).ax && X(i).ax.Tag == "necLegend";
        if o > tol
            rows(end + 1, :) = {"text-text", X(i).name, X(j).name, o}; %#ok<AGROW>
        elseif d < opts.Gap && o <= 0 && ~oneLegend
            rows(end + 1, :) = {"text-near", X(i).name, X(j).name, -d}; %#ok<AGROW>
        end
    end
    for k = 1:numel(A)
        % (a legend's labels are checked with the legend, below)
        if A(k).h == X(i).ax || X(i).ax.Tag == "necLegend", continue, end
        o = local_overlap(X(i).box, A(k).inner);
        if o > tol
            rows(end + 1, :) = {"text-axes", X(i).name, A(k).name, o}; %#ok<AGROW>
        end
    end
    o = local_outside(X(i).box, F);
    if o > tol
        rows(end + 1, :) = {"outside", X(i).name, "figure", o}; %#ok<AGROW>
    end
end
% --- Axes: labels over other plot boxes, tight boxes over each other ------
for i = 1:numel(A)
    for j = 1:numel(A)
        if i == j, continue, end
        o = local_overlap(A(i).tight, A(j).inner);
        if o > tol && local_overlap(A(i).inner, A(j).inner) <= tol
            rows(end + 1, :) = {"labels-axes", A(i).name, A(j).name, o}; %#ok<AGROW>
        end
        if j > i
            o = local_overlap(A(i).tight, A(j).tight);
            if o > tol && local_overlap(A(i).inner, A(j).inner) <= tol
                rows(end + 1, :) = {"labels-labels", A(i).name, A(j).name, o}; %#ok<AGROW>
            end
        end
    end
    o = local_outside(A(i).tight, F);
    if o > tol
        rows(end + 1, :) = {"outside", A(i).name + " (with labels)", "figure", o}; %#ok<AGROW>
    end
end
% --- Legends: over data, texts and each other -----------------------------
for g = 1:numel(G)
    for k = 1:numel(A)
        if local_overlap(G(g).box, A(k).inner) <= 0, continue, end
        nIn = local_pointsIn(A(k).h, G(g).box, F);
        if nIn > 0
            rows(end + 1, :) = {"legend-data", G(g).name, A(k).name, nIn}; %#ok<AGROW>
        end
    end
    for i = 1:numel(X)
        if X(i).ax == G(g).h, continue, end
        o = local_overlap(G(g).box, X(i).box);
        if o > tol
            rows(end + 1, :) = {"legend-text", G(g).name, X(i).name, o}; %#ok<AGROW>
        end
    end
    for g2 = g + 1:numel(G)
        o = local_overlap(G(g).box, G(g2).box);
        if o > tol
            rows(end + 1, :) = {"legend-text", G(g).name, G(g2).name, o}; %#ok<AGROW>
        end
    end
    o = local_outside(G(g).box, F);
    if o > tol
        rows(end + 1, :) = {"outside", G(g).name, "figure", o}; %#ok<AGROW>
    end
end
if isempty(rows)
    % (typed, so that tables of several figures concatenate)
    T = table(strings(0, 1), strings(0, 1), strings(0, 1), zeros(0, 1), ...
        VariableNames=["kind", "a", "b", "overlap"]);
else
    T = cell2table(rows, VariableNames=["kind", "a", "b", "overlap"]);
    T.kind = string(T.kind); T.a = string(T.a); T.b = string(T.b);
end
if opts.Print
    if isempty(T)
        fprintf("necOverlaps: no overlaps in %s\n", local_figName(fig));
    else
        fprintf("necOverlaps: %d findings in %s\n", height(T), local_figName(fig));
        for r = 1:height(T)
            fprintf("  %-13s %s | %s | %.1f\n", T.kind(r), T.a(r), T.b(r), T.overlap(r));
        end
    end
end
end


function F = local_figPoints(fig)
%LOCAL_FIGPOINTS  The figure's width and height in points.
u = fig.Units;
fig.Units = "points";
F = fig.Position(3:4);
fig.Units = u;
end


function b = local_box(h, prop, F)
%LOCAL_BOX  A position property in points from the figure's corner. An
%   object in a tiled layout has its normalized position within the
%   layout's outer box, which is mapped into the figure.
u = h.Units;
h.Units = "normalized";
p = h.(prop);
h.Units = u;
parent = h.Parent;
if isa(parent, "matlab.graphics.layout.TiledChartLayout")
    L = local_box(parent, "OuterPosition", F);
    b = [L(1:2) + p(1:2) .* L(3:4), p(3:4) .* L(3:4)];
else
    b = p .* [F, F];
end
end


function [inner, tight] = local_axesBoxes(ax, F)
%LOCAL_AXESBOXES  The plot box, and the plot box with the tick and axis
%   labels (TightInset), in points.
inner = local_box(ax, "InnerPosition", F);
u = ax.Units;
ax.Units = "points";
ti = ax.TightInset;
ax.Units = u;
tight = [inner(1) - ti(1), inner(2) - ti(2), inner(3) + ti(1) + ti(3), inner(4) + ti(2) + ti(4)];
end


function b = local_toFigure(box, ax, F)
%LOCAL_TOFIGURE  A box in points from an axes' corner, in points from the
%   figure's corner.
inner = local_box(ax, "InnerPosition", F);
b = [inner(1:2) + box(1:2), box(3:4)];
end


function b = local_textBox(h, ax, F)
%LOCAL_TEXTBOX  A text's box in points from the figure's corner; LaTeX
%   extents trimmed of their margins.
u = h.Units;
h.Units = "points";
e = h.Extent;
h.Units = u;
if any(~isfinite(e)) || e(3) <= 0
    b = [];
    return
end
if h.Interpreter == "latex"
    em = h.FontSize;
    rot = mod(round(h.Rotation), 180) == 90;
    if rot
        e = e + [0.25 * em, 0.15 * em, -0.35 * em, -0.3 * em];
    else
        e = e + [0.15 * em, 0.25 * em, -0.3 * em, -0.35 * em];
    end
end
b = local_toFigure(e, ax, F);
end


function o = local_overlap(a, b)
%LOCAL_OVERLAP  The smaller side of the intersection of two boxes, or 0.
w = min(a(1) + a(3), b(1) + b(3)) - max(a(1), b(1));
h = min(a(2) + a(4), b(2) + b(4)) - max(a(2), b(2));
o = max(0, min(w, h));
end


function d = local_distance(a, b)
%LOCAL_DISTANCE  The distance between two boxes that do not intersect, or
%   0: the larger of their gaps along x and along y.
gx = max(a(1), b(1)) - min(a(1) + a(3), b(1) + b(3));
gy = max(a(2), b(2)) - min(a(2) + a(4), b(2) + b(4));
d = max([0, gx, gy]);
end


function o = local_outside(b, F)
%LOCAL_OUTSIDE  How far a box reaches beyond the figure, points.
o = max([0, -b(1), -b(2), b(1) + b(3) - F(1), b(2) + b(4) - F(2)]);
end


function n = local_pointsIn(ax, box, F)
%LOCAL_POINTSIN  The plotted points (vertices of lines, markers, bar ends
%   and patches) of an axes that fall inside a box in figure points.
inner = local_box(ax, "InnerPosition", F);
xl = ax.XLim; yl = ax.YLim;
n = 0;
for h = findobj(ax, "-depth", 1).'
    if h == ax || ~isprop(h, "XData") || ~isprop(h, "YData") || h.Visible == "off"
        continue
    end
    x = double(h.XData(:)); y = double(h.YData(:));
    if numel(x) ~= numel(y)
        if isa(h, "matlab.graphics.chart.primitive.Bar")
            x = double(h.XEndPoints(:)); y = double(h.YEndPoints(:));
            if h.Horizontal == "on", [x, y] = deal(y, x); end
        else
            continue
        end
    elseif isa(h, "matlab.graphics.chart.primitive.Bar")
        x = double(h.XEndPoints(:)); y = double(h.YEndPoints(:));
        if h.Horizontal == "on", [x, y] = deal(y, x); end
    end
    ok = isfinite(x) & isfinite(y);
    x = x(ok); y = y(ok);
    if isempty(x), continue, end
    px = local_axisToPoints(x, xl, ax.XScale, ax.XDir, inner(1), inner(3));
    py = local_axisToPoints(y, yl, ax.YScale, ax.YDir, inner(2), inner(4));
    in = px >= box(1) & px <= box(1) + box(3) & py >= box(2) & py <= box(2) + box(4) & ...
        px >= inner(1) & px <= inner(1) + inner(3) & py >= inner(2) & py <= inner(2) + inner(4);
    n = n + nnz(in);
end
end


function p = local_axisToPoints(v, lim, scale, direction, origin, len)
%LOCAL_AXISTOPOINTS  Data values along one axis, in figure points.
if scale == "log"
    v = log10(v); lim = log10(lim);
end
s = (v - lim(1)) / diff(lim);
if direction == "reverse"
    s = 1 - s;
end
p = origin + s * len;
end


function name = local_axesName(ax)
%LOCAL_AXESNAME  An axes described by its title or labels.
s = [string(ax.Title.String); string(ax.YLabel.String); string(ax.XLabel.String)];
s = s(strlength(strtrim(replace(s, char(160), ""))) > 0);
if isempty(s)
    p = ax.Position;
    name = sprintf("axes at [%.2f %.2f]", p(1), p(2));
else
    name = "axes """ + s(1) + """";
end
end


function s = local_groupString(fig, group)
%LOCAL_GROUPSTRING  The text of a necRichText group, its pieces joined.
h = findall(fig, "Tag", "necRich");
h = h(arrayfun(@(t) isstruct(t.UserData) && isfield(t.UserData, "group") && t.UserData.group == group, h));
% In reading order: by creation order of the pieces (reverse of findall)
h = flipud(h(:));
s = join(string({h.String}), "");
end


function n = local_figName(fig)
%LOCAL_FIGNAME  The figure's name, or its number.
n = string(fig.Name);
if n == "", n = "figure"; end
end
