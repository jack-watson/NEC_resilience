function ax = necPointAxes(fig, posCm)
%NECPOINTAXES  An invisible axes over part of a figure, with data units of one point.
%
%   ax = NECPOINTAXES(fig, posCm) adds to fig an axes at posCm ([x y w h],
%   centimetres from the figure's lower-left corner) with no rulers, whose
%   x and y run in points from its lower-left corner, so that marks and
%   texts drawn in it (a header block, a key) keep their sizes in points
%   whatever the size of the figure. The axes is tagged "necOverlay", which
%   necTypeset.m and the tests leave out of the figure's panels; it is
%   held, and nothing drawn in it is clipped. Add it once the figure is
%   typeset (necTypeset.m), since that function leaves overlay axes as
%   they are.
%
% See also NECBANNER, NECKEYROW, NECTYPESET, NECLEGEND.

arguments
    fig (1,1) matlab.ui.Figure
    posCm (1,4) double
end
ax = axes(fig, "Units", "centimeters", "Position", posCm, "Visible", "off", "Tag", "necOverlay", ...
    "XLim", [0, posCm(3) / 2.54 * 72], "YLim", [0, posCm(4) / 2.54 * 72], "Clipping", "off");
hold(ax, "on")
ax.Toolbar.Visible = "off";
end
