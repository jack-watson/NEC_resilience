function plt = displacementPlot(x1, y1, x2, y2, cols, ttl, axLbls, mkrShp, lStyle)
%DISPLACEMENTPLOT  Displacement of points: a line and two markers per point.
%
%   plt = DISPLACEMENTPLOT(x1, y1, x2, y2, cols) draws into the current
%   axes, for each element i, a line of width 5.3 from (x1(i), y1(i)) to
%   (x2(i), y2(i)) in the colour cols(i,:) at opacity 0.2, then open
%   circles of size 40 at (x2, y2) and filled circles of size 50 at
%   (x1, y1), in the elements' colours at face opacity 0.8, and returns
%   the axes. It does not hold the axes: the caller sets hold on first,
%   or each line replaces the one before.
%
%   plt = DISPLACEMENTPLOT(x1, y1, x2, y2, cols, ttl, axLbls) also sets the
%   title ttl and the x and y labels axLbls(1) and axLbls(2), with the
%   LaTeX interpreter at font size 14. An empty ttl or axLbls, or "" in
%   axLbls, leaves that text unset.
%   plt = DISPLACEMENTPLOT(..., mkrShp, lStyle) sets the marker (default
%   "o"; "" or [] draws no markers) and the line style of the lines
%   (default "-", also when lStyle is empty).
%
%   Fig. 5 (figure5.m) and Supplementary Figs. 2 and 3
%   (displacementAllMetrics.m) draw one element per layer: x its local
%   score (on S), y its corridor score (on G), (x1, y1) under the
%   connected order (filled) and (x2, y2) under the isolated order (open).
%   They pick the lines of their legends by their place among the axes'
%   children, so the order of drawing here (the lines in element order,
%   then the open and the filled markers) is part of those figures.
%
% INPUT
%   x1, y1, x2, y2  n-element numeric vectors: the two positions of each
%                   element
%   cols            n-by-3 RGB colours in [0, 1]
%   ttl             title (LaTeX)
%   axLbls          1-by-2 string array: x and y axis labels (LaTeX)
%   mkrShp          marker, e.g. "o" or "s"
%   lStyle          line style, e.g. "-" or "--"
%
% OUTPUT
%   plt  the current axes (gca)
%
% See also FIGURE5, DISPLACEMENTALLMETRICS, SQUAREAXES.

% Default marker. An empty mkrShp is kept, and draws no markers.
if nargin < 8
    mkrShp = "o";
end

% Default line style
if nargin < 9 || isempty(lStyle)
    lStyle = "-";
end


% Plot lines: one per element, from its first to its second position
for ki = 1:numel(x1)
    plot([x1(ki), x2(ki)]', [y1(ki), y2(ki)]', lStyle, LineWidth=5.3, Color=[cols(ki,:) 0.2])
end

% Markers: open at the second positions, then filled at the first
if mkrShp ~= ""
    scatter(x2, y2, 40, cols, mkrShp, MarkerFaceAlpha=0.8, LineWidth=1);
    scatter(x1, y1, 50, cols, mkrShp, "filled", MarkerFaceAlpha=0.8);
end

% Title and axis labels, when given
if nargin > 5 && ~isempty(ttl)
    title(ttl, Interpreter="latex", FontSize=14)
end

if nargin > 6 && ~isempty(axLbls)
    if ~isempty(axLbls(1)) && axLbls(1) ~= "" % plot x axis label if included
        xlabel(axLbls(1), Interpreter="latex", FontSize=14)
    end
    if ~isempty(axLbls(2)) && axLbls(2) ~= ""
        ylabel(axLbls(2), Interpreter="latex", FontSize=14)
    end
end

% The axes drawn into
plt = gca;

end