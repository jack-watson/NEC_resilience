function info = necPrintFigure(fig, size, opts)
%NECPRINTFIGURE  A figure drawn for the screen, brought to print size in the style of the display items (decision D65).
%
%   info = NECPRINTFIGURE(fig, size) resizes fig to size ([width height]
%   in millimetres; necStyle().print gives the widths of Nature's columns),
%   so that its tiled layout reflows; scales its lines and markers
%   (necPrintMarks.m); makes each panel letter (a bold single lower-case
%   letter drawn as a text in an axes) a letter that necTypeset.m places
%   at the upper left of its panel, with a blank title above a panel that
%   has none, so that the layout keeps a row for the letter; and sets the
%   type (necTypeset.m). The figure functions call it last, before saving,
%   when asked for print size.
%
%   info = NECPRINTFIGURE(fig, size, Name=Value) sets
%     Marks    scale the lines and markers (default true)
%     Letters  place the panel letters (default true)
%     Typeset  name-value arguments for necTypeset.m (cell, default {})
%
% OUTPUT  info, the output of necTypeset.m
%
% See also NECTYPESET, NECPRINTMARKS, NECSTYLE.

arguments
    fig (1,1) matlab.ui.Figure
    size (1,2) double {mustBePositive}
    opts.Marks (1,1) logical = true
    opts.Letters (1,1) logical = true
    opts.Typeset cell = {}
end
fig.Units = "centimeters";
fig.Position(3:4) = size / 10;
if opts.Marks
    necPrintMarks(fig);
end
if opts.Letters
    for h = findall(fig, "Type", "text").'
        s = string(h.String);
        ax = ancestor(h, "axes");
        if isempty(ax) || ~isscalar(s) || isempty(regexp(s, '^[a-z]$', 'once')) || h.FontWeight ~= "bold"
            continue
        end
        h.Tag = "necLetter";
        if isempty(ax.Title.String) || all(strlength(string(ax.Title.String)) == 0)
            title(ax, char(160));
        end
    end
end
info = necTypeset(fig, opts.Typeset{:});
end
