function squareAxes(ax)
%SQUAREAXES  Equal x and y ranges about their centres, in a square plot box.
%
%   SQUAREAXES(ax) sets the x and y limits of the axes ax to ranges of the
%   same length L, the longer of the two current ranges, each about its
%   current centre, and the plot box aspect ratio to 1:1 (pbaspect). Equal
%   ranges in a square box show a length in x and the same length in y at
%   the same scale, and the box can use the full height of its tile. If
%   both ranges had zero length, L would be 1.
%
%   Fig. 5 (figure5.m) and Supplementary Figs. 2 and 3
%   (displacementAllMetrics.m) call it after axis tight, before they set
%   their own limits.
%
% INPUT
%   ax  axes handle
%
% See also DISPLACEMENTPLOT, FIGURE5, DISPLACEMENTALLMETRICS.

% Make x/y ranges equal around their centers so the plot box can use full height
xl = xlim(ax);  yl = ylim(ax);
cx = mean(xl);  cy = mean(yl);
L  = max(diff(xl), diff(yl));
if L == 0 % guard against degenerate ranges
    L = 1;
end
xlim(ax, [cx - L/2, cx + L/2]);
ylim(ax, [cy - L/2, cy + L/2]);
pbaspect(ax, [1 1 1]); % proportional axes (X and Y commensurate)

end