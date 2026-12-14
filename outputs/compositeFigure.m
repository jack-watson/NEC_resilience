function out = compositeFigure(figs, opts)
%COMPOSITEFIGURE  A composite figure assembled in code from the panels of other figures (D64).
%
%   out = COMPOSITEFIGURE(figs) copies the contents of each figure in figs
%   (axes, legends, colour bars and tiled layouts, with everything drawn
%   in them) into one region of a new figure, one region per figure,
%   stacked from top to bottom, and writes the panel letters a, b, ... at
%   the upper left of each region. Each region keeps the physical size of
%   its figure (figs' Position in centimetres), so fonts and line widths
%   keep their proportions, and every copied object keeps its place within
%   the region (its normalized position mapped into the region). Nothing
%   drawn is changed: the composite is assembled from the panels as drawn,
%   the rule of tracker row 55 (no MATLAB panel edited by hand). The copies
%   sit directly in the figure, without UI containers, so that
%   exportgraphics and print can write it. Fig. 4 (4a above 4b) and
%   Supplementary Fig. 9 (9a beside 9b) of the Rev2 manuscript are
%   composites of this function (decision D64).
%
%   out = COMPOSITEFIGURE(figs, Name=Value) sets
%     Layout   "rows" (default: regions stacked, top to bottom) or
%              "columns" (side by side, left to right)
%     Letters  the panel letters (default "a", "b", ...; "" for none)
%     LetterSize  font size of the letters in points (default 14; for
%              figures drawn at print size, necStyle().print.letter)
%
%     Folder   save the composite as <Folder>/<Name>.fig and .png
%              (saveFigureFiles.m; default "", nothing saved)
%     Name     file name (default "Composite")
%
%   Figures drawn at print size (marked by necTypeset.m, decision D65) give
%   a composite at print size: it is marked in turn, so that it is saved
%   at its own size, and its letters are set in Arial bold at the very
%   upper left of each region. The legends drawn by necLegend.m, axes of
%   their own, are kept above every other axes.
%
%   Errors: compositeFigure:figures when figs holds no figure or an
%   invalid handle; compositeFigure:letters when Letters has neither one
%   letter per figure nor the single value "".
%
% OUTPUT  out, a struct:
%   figure   the composite figure
%   regions  n-by-4, each region's normalized position in the figure
%   files    the paths written (empty without Folder)
%
% EXAMPLE
%   a = figure4a(R); b = figure4b(R);
%   c = compositeFigure([a.figure, b.figure], Folder="display", Name="Fig4");
%
% See also MAKEDISPLAYITEMS, SAVEFIGUREFILES, FIGURE4A, FIGURE4B,
%          SUPPLEMENTARYFIGURE9.

arguments
    figs (1,:) matlab.ui.Figure
    opts.Layout (1,1) string {mustBeMember(opts.Layout, ["rows", "columns"])} = "rows"
    opts.Letters (1,:) string = string(char('a' + (0:numel(figs) - 1)')).'
    opts.LetterSize (1,1) double = NaN
    opts.Folder (1,1) string = ""
    opts.Name (1,1) string = "Composite"
end

% The source figures and their sizes in centimetres
if isempty(figs) || ~all(isgraphics(figs))
    error("compositeFigure:figures", "Give one or more open figures.");
end
n = numel(figs);
if isscalar(opts.Letters) && opts.Letters == ""
    opts.Letters = strings(1, n);
elseif numel(opts.Letters) ~= n
    error("compositeFigure:letters", "Give one letter per figure (%d), or """".", n);
end
% Figures at print size (D65): the composite is at print size too
print = all(arrayfun(@(f) isappdata(f, "necPrint"), figs));
P = necStyle().print;
if isnan(opts.LetterSize)
    opts.LetterSize = 14;
    if print, opts.LetterSize = P.letter; end
end
sz = zeros(n, 2);
for i = 1:n
    u = figs(i).Units;
    figs(i).Units = "centimeters";
    sz(i, :) = figs(i).Position(3:4);
    figs(i).Units = u;
end

% The composite: its size the regions' sizes added along the layout and
% the largest across it; each region's position as a share of the figure
if opts.Layout == "rows"
    W = max(sz(:, 1));
    H = sum(sz(:, 2));
    bottom = H - cumsum(sz(:, 2));
    regions = [zeros(n, 1), bottom / H, sz(:, 1) / W, sz(:, 2) / H];
else
    W = sum(sz(:, 1));
    H = max(sz(:, 2));
    left = [0; cumsum(sz(1:end - 1, 1))];
    regions = [left / W, (H - sz(:, 2)) / H, sz(:, 1) / W, sz(:, 2) / H];
end
fig = figure("Color", "w", "Units", "centimeters", "Position", [1 1 W H], ...
    "Name", "Composite " + opts.Name);
if print
    setappdata(fig, "necPrint", true);
end
for i = 1:n
    % Every child of the figure in one call, so that legends and colour
    % bars follow their axes; menus and other UI objects stay behind. The
    % children from the bottom of the stack up, as each copy goes on top
    % of those before it: a legend placed over an axes stays over it
    ch = flipud(figs(i).Children);
    keep = arrayfun(@(h) isa(h, "matlab.graphics.axis.Axes") || isa(h, "matlab.graphics.layout.TiledChartLayout") ...
        || isa(h, "matlab.graphics.illustration.Legend") || isa(h, "matlab.graphics.illustration.ColorBar") ...
        || isa(h, "matlab.graphics.axis.PolarAxes"), ch);
    src = ch(keep);
    copies = copyobj(src, fig);
    % Each copy's place: the normalized position of its source in the
    % source figure, mapped into the region. Tiled layouts by their outer
    % position (their tiles then reflow in a region of the source
    % figure's size); axes by their inner position, fixed, so that the
    % plot boxes keep their size and place whatever room their labels
    % take; legends and colour bars only where placed by hand (the others
    % follow their axes)
    r = regions(i, :);
    map = @(p) [r(1) + p(1) * r(3), r(2) + p(2) * r(4), p(3) * r(3), p(4) * r(4)];
    for j = 1:numel(copies)
        h = copies(j);
        if isa(h, "matlab.graphics.layout.TiledChartLayout")
            p = local_normalized(src(j), "OuterPosition");
            h.Units = "normalized";
            h.OuterPosition = map(p);
        elseif isa(h, "matlab.graphics.axis.Axes") || isa(h, "matlab.graphics.axis.PolarAxes")
            p = local_normalized(src(j), "InnerPosition");
            h.Units = "normalized";
            h.PositionConstraint = "innerposition";
            h.InnerPosition = map(p);
        elseif (isa(h, "matlab.graphics.illustration.Legend") && h.Location == "none") || ...
                (isa(h, "matlab.graphics.illustration.ColorBar") && h.Location == "manual")
            p = local_normalized(src(j), "Position");
            h.Units = "normalized";
            h.Position = map(p);
        end
    end
    % The panel letter at the region's upper left
    if opts.Letters(i) ~= "" && print
        % At print size: no margin, in Arial, a box of the letter's size
        b = [1.2, 1.4] * opts.LetterSize / 72 * 2.54 ./ [W H];
        annotation(fig, "textbox", [r(1), r(2) + r(4) - b(2), b], "String", opts.Letters(i), ...
            "FontName", P.font, "FontWeight", "bold", "FontSize", opts.LetterSize, "Margin", 0, ...
            "EdgeColor", "none", "VerticalAlignment", "top", "HorizontalAlignment", "left", ...
            "FitBoxToText", "off");
    elseif opts.Letters(i) ~= ""
        annotation(fig, "textbox", [r(1) + 0.002, r(2) + r(4) - 0.06, 0.04, 0.06], ...
            "String", opts.Letters(i), "FontWeight", "bold", "FontSize", opts.LetterSize, ...
            "EdgeColor", "none", "VerticalAlignment", "top", "HorizontalAlignment", "left", ...
            "FitBoxToText", "off");
    end
end
% Legends drawn as axes of their own (necLegend.m) above everything else
leg = findall(fig, "Type", "axes", "Tag", "necLegend");
if ~isempty(leg)
    uistack(leg, "top");
end
out = struct("figure", fig, "regions", regions, "files", saveFigureFiles(fig, opts.Folder, opts.Name));
end


function p = local_normalized(h, prop)
%LOCAL_NORMALIZED  A position property of a graphics object in normalized
%   units of its figure, leaving the object's units as they were.
u = h.Units;
h.Units = "normalized";
p = h.(prop);
h.Units = u;
end
