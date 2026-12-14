function L = necLegend(objs, labels, opts)
%NECLEGEND  A legend in the print style of the Rev2 display items: samples, and labels with Arial words and LaTeX math.
%
%   L = NECLEGEND(objs, labels) draws a legend of the graphics objects objs
%   with the strings labels, in an invisible axes of its own (tag
%   "necLegend", data units of one point), on a white ground: each entry a
%   sample of its object (a line with its marker, a marker, or a swatch of
%   a bar or patch) and its label drawn by necRichText.m, so that words are
%   set in Arial and math, between dollar signs, in LaTeX (decision D65). A
%   native legend can take labels that mix the two only in one
%   interpreter; this one takes any. By default the legend sits at the
%   upper right inside the plot box of the axes of objs(1).
%
%   L = NECLEGEND(lg) replaces the native legend lg: the same objects,
%   strings, columns and place. The native legend stays in the figure,
%   invisible, so that a tiled layout keeps the room it gave it; its
%   strings become no-break spaces as long as the new labels, so that the
%   room fits them. Strings of a native legend whose interpreter is "none"
%   are taken as words, and those of "tex" have their Greek letters,
%   subscripts and superscripts taken as math.
%
%   L = NECLEGEND(___, Name=Value) sets
%     Axes        the axes the legend is placed by (default: the axes of
%                 objs(1))
%     Location    inside the plot box: "northeast" (default), "northwest",
%                 "southeast", "southwest", "north", "south", "east",
%                 "west"; outside it, beyond the tick labels and axis
%                 labels: "northoutside", "southoutside", "eastoutside",
%                 "westoutside"; or "none", at Position
%     Position    [x y] in centimetres from the figure's lower-left corner,
%                 the point of the legend named by Anchor (Location "none")
%     Anchor      "northwest" (default), "north", "northeast", "west",
%                 "center", "east", "southwest", "south" or "southeast"
%     NumColumns  columns of entries (default 1)
%     Order       "columns" (default: down each column, then across) or
%                 "rows" (across each row, then down)
%     FontSize    points (default necStyle().print.legend)
%     Margin      points between the legend and the plot box's edge
%                 (default 2) or, outside, the labels' edge (default 2)
%     Box         draw a frame (default false)
%     Title       a title above the entries, words and math as the labels
%                 (default none; a native legend's title is kept)
%     Prepare     with a native legend: only give it the placeholder
%                 strings and sizes, so that a layout can settle before
%                 the legend is drawn (default false; necTypeset.m)
%
% OUTPUT  L, a struct: axes (the legend's axes), box ([x y w h] in points
%   from the figure's lower-left corner), samples and labels (handles),
%   and replaced (the native legend replaced, or empty)
%
% EXAMPLE
%   h = plot(rand(5, 2)); necLegend(h, ["Recovery $\rho_r$", "Failure $D_f$"]);
%
% See also NECRICHTEXT, NECTYPESET, NECOVERLAPS, NECSTYLE.

arguments
    objs
    labels = strings(0, 1)
    opts.Axes = []
    opts.Location (1,1) string {mustBeMember(opts.Location, ["northeast", "northwest", "southeast", ...
        "southwest", "north", "south", "east", "west", "northoutside", "southoutside", ...
        "eastoutside", "westoutside", "none"])} = "northeast"
    opts.Position (1,2) double = [0 0]
    opts.Anchor (1,1) string {mustBeMember(opts.Anchor, ["northwest", "north", "northeast", "west", ...
        "center", "east", "southwest", "south", "southeast"])} = "northwest"
    opts.NumColumns (1,1) double {mustBeInteger, mustBePositive} = 1
    opts.Order (1,1) string {mustBeMember(opts.Order, ["columns", "rows"])} = "columns"
    opts.FontSize (1,1) double = NaN
    opts.Margin (1,1) double = 2
    opts.Box (1,1) logical = false
    opts.Title (1,1) string = ""
    opts.Prepare (1,1) logical = false
end
P = necStyle().print;
if isnan(opts.FontSize), opts.FontSize = P.legend; end
fs = opts.FontSize;

% A native legend: its objects, strings, columns and place
replaced = [];
if isa(objs, "matlab.graphics.illustration.Legend")
    lg = objs;
    replaced = lg;
    objs = lg.PlotChildren;
    if isappdata(lg, "necLegendLabels")
        % Prepared before: the labels kept from its strings
        labels = getappdata(lg, "necLegendLabels");
    else
        labels = local_labels(string(lg.String), lg.Interpreter);
    end
    if lg.Orientation == "horizontal"
        opts.NumColumns = numel(objs);
        opts.Order = "rows";
    else
        opts.NumColumns = lg.NumColumns;
    end
    if isappdata(lg, "necLegendTitle")
        opts.Title = getappdata(lg, "necLegendTitle");
    elseif ~isempty(lg.Title.String)
        opts.Title = local_labels(join(string(lg.Title.String), " "), lg.Title.Interpreter);
        setappdata(lg, "necLegendTitle", opts.Title);
    end
    opts.Box = opts.Box || lg.Box == "on";
end
objs = objs(:);
labels = string(labels(:));
n = numel(objs);
if numel(labels) ~= n
    error("necLegend:labels", "Give one label per object (%d objects, %d labels).", n, numel(labels));
end
if isempty(opts.Axes)
    opts.Axes = ancestor(objs(1), "axes");
end
ax = opts.Axes;
fig = ancestor(ax, "figure");

% Entries: label sizes, the grid of rows and columns; samples longer
% where a dashed or dotted line must show its pattern
tok = P.token;                 % sample length
if any(arrayfun(@(o) isprop(o, "LineStyle") && ismember(string(o.LineStyle), ["--", ":", "-."]), objs))
    tok = 1.6 * P.token;
end
gap = 0.5 * fs;                % sample to label
colGap = 1.2 * fs;             % between columns
pad = 1.5;                     % inside the legend's box
M = repmat(struct("width", 0, "lo", 0, "hi", 0), n, 1);
for i = 1:n
    m = necRichText(ax, [0 0], labels(i), FontSize=fs, Draw=false);
    M(i).width = m.width;
    M(i).lo = m.box(2);
    M(i).hi = m.box(2) + m.box(4);
end
nc = min(opts.NumColumns, n);
nr = ceil(n / nc);
[r, c] = local_grid(n, nr, nc, opts.Order);
rowH = max(1.3 * fs, max([M.hi] - [M.lo]) + 0.15 * fs);
colW = zeros(1, nc);
for j = 1:nc
    colW(j) = tok + gap + max([M(c == j).width]);
end
W = sum(colW) + colGap * (nc - 1) + 2 * pad;
H = nr * rowH + 2 * pad;
% A title row above the entries
titleH = 0;
if opts.Title ~= ""
    mt = necRichText(ax, [0 0], opts.Title, FontSize=fs, Draw=false);
    titleH = max(1.3 * fs, mt.box(4) + 0.15 * fs);
    W = max(W, mt.width + 2 * pad);
    H = H + titleH;
end
if opts.Box
    W = W + 2 * pad; H = H + 2 * pad; pad = 2 * pad;
end

% A native legend being replaced: room for the new labels, then its box
if ~isempty(replaced)
    if ~isappdata(replaced, "necLegendLabels")
        setappdata(replaced, "necLegendLabels", labels);
    end
    for i = 1:n
        k = max(1, round(M(i).width / (0.2778 * fs)));
        replaced.String{i} = repmat(char(160), 1, k);
    end
    replaced.Interpreter = "none";
    replaced.FontName = P.font;
    replaced.FontSize = fs;
    replaced.ItemTokenSize = [tok, fs];
    if opts.Title ~= ""
        k = max(1, round(mt.width / (0.2778 * fs)));
        set(replaced.Title, "String", repmat(char(160), 1, k), "Interpreter", "none", ...
            "FontName", P.font, "FontSize", fs, "FontWeight", "normal");
    end
    if opts.Prepare
        L = struct("axes", [], "box", [], "samples", [], "labels", [], "replaced", replaced);
        return
    end
    drawnow
    nb = local_points(replaced, "Position");
    loc = string(replaced.Location);
    anchor = local_anchorFor(loc);
    pt = nb(1:2) + nb(3:4) .* local_share(anchor);
    replaced.Visible = "off";
else
    % Placed by the axes' plot box or tight box, or at Position
    switch opts.Location
        case "none"
            anchor = opts.Anchor;
            pt = opts.Position / 2.54 * 72;
        otherwise
            ib = local_points(ax, "InnerPosition");
            ti = local_tightInset(ax);
            mg = opts.Margin;
            switch opts.Location
                case "northoutside"
                    anchor = "south"; pt = [ib(1) + ib(3) / 2, ib(2) + ib(4) + ti(4) + mg];
                case "southoutside"
                    anchor = "north"; pt = [ib(1) + ib(3) / 2, ib(2) - ti(2) - mg];
                case "eastoutside"
                    anchor = "west"; pt = [ib(1) + ib(3) + ti(3) + mg, ib(2) + ib(4) / 2];
                case "westoutside"
                    anchor = "east"; pt = [ib(1) - ti(1) - mg, ib(2) + ib(4) / 2];
                otherwise
                    anchor = opts.Location;
                    s = local_share(anchor);
                    pt = ib(1:2) + ib(3:4) .* s + mg * (1 - 2 * s) .* (s ~= 0.5);
            end
    end
end
s = local_share(anchor);
lb = [pt - [W, H] .* s, W, H];

% The legend's axes, in points, with data units of one point
la = axes(fig, "Units", "points", "Position", lb, "Visible", "off", "XLim", [0 W], "YLim", [0 H], ...
    "Tag", "necLegend", "HitTest", "off", "PickableParts", "none", "Clipping", "off", ...
    "HandleVisibility", "on");
hold(la, "on")
% A white ground, so that no grid line or reference line runs through
% the entries; and the frame, if asked
rectangle(la, "Position", [0 0 W H], "FaceColor", "w", "EdgeColor", "none");
if opts.Box
    rectangle(la, "Position", [0 0 W H], "EdgeColor", [0.6 0.6 0.6], "LineWidth", P.hair);
end
samples = gobjects(0, 1);
texts = gobjects(0, 1);
if opts.Title ~= ""
    t = necRichText(la, [pad, H - pad - titleH / 2], opts.Title, FontSize=fs, VerticalAlignment="middle");
    texts = [texts; t.handles];
end
x0 = pad + [0, cumsum(colW(1:end - 1) + colGap)];
for i = 1:n
    cy = H - pad - titleH - (r(i) - 0.5) * rowH;
    cx = x0(c(i));
    s = local_sample(la, objs(i), cx, cy, tok, fs);
    samples = [samples; s(:)]; %#ok<AGROW>
    % The label, centred on the row: the middle of its words' line box
    t = necRichText(la, [cx + tok + gap, cy], labels(i), FontSize=fs, VerticalAlignment="middle", ...
        Color=local_textColor(replaced));
    texts = [texts; t.handles]; %#ok<AGROW>
end
la.Units = "normalized";
L = struct("axes", la, "box", lb, "samples", samples, "labels", texts, "replaced", replaced);
end


function [r, c] = local_grid(n, nr, nc, order)
%LOCAL_GRID  Row and column of each entry, down the columns or across the
%   rows.
k = (1:n)';
if order == "columns"
    c = ceil(k / nr);
    r = k - (c - 1) * nr;
else
    r = ceil(k / nc);
    c = k - (r - 1) * nc;
end
end


function s = local_share(anchor)
%LOCAL_SHARE  The anchor's place in a box, [x y] shares of its width and
%   height from the lower-left corner.
names = ["northwest", "north", "northeast", "west", "center", "east", "southwest", "south", "southeast"];
S = [0 1; 0.5 1; 1 1; 0 0.5; 0.5 0.5; 1 0.5; 0 0; 0.5 0; 1 0];
s = S(names == anchor, :);
end


function a = local_anchorFor(loc)
%LOCAL_ANCHORFOR  The corner or side of a native legend's box by which its
%   replacement is aligned: that of its Location, or its centre.
inside = ["northeast", "northwest", "southeast", "southwest", "north", "south", "east", "west"];
if ismember(loc, inside)
    a = loc;
else
    a = "center";
end
end


function p = local_points(h, prop)
%LOCAL_POINTS  A position property of an axes or legend in points from
%   the figure's lower-left corner (an object in a tiled layout has its
%   normalized position within the layout's outer box).
fig = ancestor(h, "figure");
u = fig.Units;
fig.Units = "points";
F = fig.Position;
fig.Units = u;
hu = h.Units;
h.Units = "normalized";
p = h.(prop);
h.Units = hu;
if isa(h.Parent, "matlab.graphics.layout.TiledChartLayout")
    L = local_points(h.Parent, "OuterPosition");
    p = [L(1:2) + p(1:2) .* L(3:4), p(3:4) .* L(3:4)];
else
    p = p .* [F(3), F(4), F(3), F(4)];
end
end


function ti = local_tightInset(ax)
%LOCAL_TIGHTINSET  An axes' tight inset in points.
u = ax.Units;
ax.Units = "points";
ti = ax.TightInset;
ax.Units = u;
end


function c = local_textColor(lg)
%LOCAL_TEXTCOLOR  The label colour: that of the legend replaced, or black.
c = [0 0 0];
if ~isempty(lg) && isnumeric(lg.TextColor)
    c = lg.TextColor;
end
end


function labels = local_labels(s, interp)
%LOCAL_LABELS  A native legend's strings as necRichText strings: words
%   with any dollar sign escaped (interpreter "none"); as typed (latex);
%   or with TeX's Greek letters, subscripts and superscripts set as math
%   (tex).
labels = s;
switch string(interp)
    case "none"
        labels = replace(s, "$", "\$");
    case "tex"
        labels = necTexToLatex(s);
end
end


function h = local_sample(la, o, cx, cy, tok, fs)
%LOCAL_SAMPLE  The sample of one object in a legend row at height cy,
%   from cx: a line (with its marker) for lines and constant lines, a
%   marker for scatter plots and lines without a line, and a swatch for
%   bars, areas, histograms and patches.
P = necStyle().print;
mid = cx + tok / 2;
switch class(o)
    case {"matlab.graphics.chart.primitive.Line", "matlab.graphics.chart.primitive.Stair", ...
            "matlab.graphics.chart.primitive.ErrorBar", "matlab.graphics.primitive.Line"}
        mk = o.Marker;
        if o.LineStyle == "none"
            h = line(la, mid, cy, "LineStyle", "none", "Marker", mk, "MarkerSize", o.MarkerSize, ...
                "MarkerFaceColor", local_markerColor(o.MarkerFaceColor, o.Color), ...
                "MarkerEdgeColor", local_markerColor(o.MarkerEdgeColor, o.Color), "LineWidth", o.LineWidth);
        else
            h = line(la, [cx, cx + tok], [cy cy], "Color", o.Color, "LineStyle", o.LineStyle, ...
                "LineWidth", o.LineWidth);
            if mk ~= "none"
                h(2) = line(la, mid, cy, "LineStyle", "none", "Marker", mk, "MarkerSize", o.MarkerSize, ...
                    "MarkerFaceColor", local_markerColor(o.MarkerFaceColor, o.Color(1:3)), ...
                    "MarkerEdgeColor", local_markerColor(o.MarkerEdgeColor, o.Color(1:3)), ...
                    "LineWidth", o.LineWidth);
            end
        end
    case "matlab.graphics.chart.decoration.ConstantLine"
        h = line(la, [cx, cx + tok], [cy cy], "Color", o.Color, "LineStyle", o.LineStyle, ...
            "LineWidth", o.LineWidth);
    case "matlab.graphics.chart.primitive.Scatter"
        col = o.CData;
        if size(col, 1) > 1, col = col(1, :); end
        if isempty(col) || size(col, 2) ~= 3, col = [0 0 0]; end
        fc = o.MarkerFaceColor; ec = o.MarkerEdgeColor;
        if isequal(fc, "flat") || isequal(fc, 'flat'), fc = col; end
        if isequal(ec, "flat") || isequal(ec, 'flat'), ec = col; end
        % A marker no wider than 0.8 of the type
        h = scatter(la, mid, cy, min(o.SizeData(1), (0.8 * fs)^2), "Marker", o.Marker, "MarkerFaceColor", fc, ...
            "MarkerEdgeColor", ec, "MarkerFaceAlpha", o.MarkerFaceAlpha, ...
            "MarkerEdgeAlpha", o.MarkerEdgeAlpha, "LineWidth", o.LineWidth);
    otherwise
        % Bars, areas, histograms, patches: a swatch
        fc = [0.5 0.5 0.5]; fa = 1; ec = "none"; lw = P.hair;
        if isprop(o, "FaceColor"), fc = o.FaceColor; end
        if (isequal(fc, "flat") || isequal(fc, 'flat')) && isprop(o, "CData")
            fc = o.CData(1, :);
        end
        if isprop(o, "FaceAlpha") && isnumeric(o.FaceAlpha), fa = o.FaceAlpha; end
        if isprop(o, "EdgeColor"), ec = o.EdgeColor; end
        if isprop(o, "EdgeAlpha") && isnumeric(o.EdgeAlpha) && o.EdgeAlpha == 0, ec = "none"; end
        if isprop(o, "LineWidth"), lw = o.LineWidth; end
        if isequal(ec, "flat") || isequal(ec, 'flat'), ec = fc; end
        w = 0.8 * tok; hh = 0.75 * fs;
        h = patch(la, mid + [-1 1 1 -1] * w / 2, cy + [-1 -1 1 1] * hh / 2, fc, "FaceAlpha", fa, ...
            "EdgeColor", ec, "LineWidth", lw);
end
set(h, "Clipping", "off");
end


function c = local_markerColor(c, lineColor)
%LOCAL_MARKERCOLOR  A marker colour: "auto" is the line's colour.
if isequal(c, "auto") || isequal(c, 'auto')
    c = lineColor;
end
end
