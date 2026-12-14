function ax = necBanner(fig, posCm, str, rgb, opts)
%NECBANNER  A filled header block with white bold text above a panel, as the Recovery and Failure blocks of Fig. 6.
%
%   ax = NECBANNER(fig, posCm, str, rgb) draws in fig, at posCm ([x y w h],
%   centimetres from the figure's lower-left corner), a block of the colour
%   rgb with the words str at its middle, in white bold type of the print
%   style's face (necStyle().print.font). The block is drawn in an axes of
%   necPointAxes.m, which is returned. Figs. 5 and 7 carry such blocks over
%   their panels in the phases' colours (necStyle().phaseColors; decision
%   D88). Call it once the figure is typeset (necTypeset.m).
%
%   ax = NECBANNER(___, Name=Value) sets
%     Letter    the panel letter, set in bold left of the block at the
%               print style's letter size (default "", none)
%     FontSize  points of str (default 8, the size of the panel letters)
%
% See also NECPOINTAXES, NECKEYROW, NECTYPESET, NECSTYLE.

arguments
    fig (1,1) matlab.ui.Figure
    posCm (1,4) double
    str (1,1) string
    rgb (1,3) double
    opts.Letter (1,1) string = ""
    opts.FontSize (1,1) double = 8
end
P = necStyle().print;
ax = necPointAxes(fig, posCm);
w = ax.XLim(2);
h = ax.YLim(2);
rectangle(ax, "Position", [0 0 w h], "FaceColor", rgb, "EdgeColor", "none");
text(ax, w / 2, h / 2, str, "Color", "w", "FontName", P.font, "FontSize", opts.FontSize, ...
    "FontWeight", "bold", "HorizontalAlignment", "center", "VerticalAlignment", "middle", ...
    "Interpreter", "none");
if opts.Letter ~= ""
    % Four points left of the block, at its mid-height
    text(ax, -4, h / 2, opts.Letter, "Color", "k", "FontName", P.font, "FontSize", P.letter, ...
        "FontWeight", "bold", "HorizontalAlignment", "right", "VerticalAlignment", "middle", ...
        "Interpreter", "none", "Clipping", "off");
end
end
