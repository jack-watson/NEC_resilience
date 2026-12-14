function necPrintMarks(fig, opts)
%NECPRINTMARKS  The lines and markers of a figure drawn for the screen, scaled for print size (decision D65).
%
%   NECPRINTMARKS(fig) scales the marks of every axes of fig for a figure
%   drawn at print size, where text is 7 pt (necStyle().print): line
%   widths of lines, constant lines, error bars, stairs and patch edges by
%   0.7 (no thinner than 0.25 pt), the MarkerSize of lines by 0.75 and the
%   SizeData (areas) of scatter plots by 0.4, their edges by 0.7. Call it
%   once, before necTypeset.m, in a figure function's print branch.
%
%   NECPRINTMARKS(fig, Name=Value) sets the factors Line (default 0.7),
%   Marker (0.75) and Area (0.4), and the thinnest line MinLine (0.25 pt).
%
% See also NECTYPESET, NECSTYLE.

arguments
    fig (1,1) matlab.ui.Figure
    opts.Line (1,1) double {mustBePositive} = 0.7
    opts.Marker (1,1) double {mustBePositive} = 0.75
    opts.Area (1,1) double {mustBePositive} = 0.4
    opts.MinLine (1,1) double {mustBeNonnegative} = 0.25
end
thin = @(w) max(opts.MinLine, w * opts.Line);
for h = findall(fig, "Type", "line").'
    h.LineWidth = thin(h.LineWidth);
    h.MarkerSize = h.MarkerSize * opts.Marker;
end
for t = ["constantline", "errorbar", "stair"]
    for h = findall(fig, "Type", t).'
        h.LineWidth = thin(h.LineWidth);
    end
end
for h = findall(fig, "Type", "patch").'
    if ~isequal(h.EdgeColor, "none")
        h.LineWidth = thin(h.LineWidth);
    end
end
for h = findall(fig, "Type", "scatter").'
    h.SizeData = h.SizeData * opts.Area;
    h.LineWidth = thin(h.LineWidth);
end
end
