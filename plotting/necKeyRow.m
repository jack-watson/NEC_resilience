function w = necKeyRow(ax, y, items, opts)
%NECKEYROW  A centred row of key entries, each a sample and a label, in an axes with units of points.
%
%   w = NECKEYROW(ax, y, items) draws in ax, an axes of necPointAxes.m, a
%   row of entries centred on the width of the axes at the height y
%   (points): each a sample and, right of it, its label, drawn by
%   necRichText.m, so that words are set in Arial and math, between dollar
%   signs, in LaTeX (decision D65). items is a struct array with the fields
%     label   string; "" marks a space between two groups of entries
%     sample  function handle @(ax, x, y, wd) that draws the sample in the
%             wd points right of x, centred on the height y (not called
%             for a space)
%   Unlike necLegend.m, the samples need not be those of objects in the
%   figure, so a key can show what several marks share (a shade, a line
%   style). Figs. 5 and 7 take their keys from it (decision D88).
%
%   w = NECKEYROW(___, Name=Value) sets, in points,
%     FontSize    of the labels (default necStyle().print.legend)
%     Sample      width of a sample (default 11)
%     Gap         between a sample and its label (default 3.5)
%     Space       between two entries (default 12)
%     GroupSpace  width of a space between groups (default 14)
%
% OUTPUT  w, the width of the row in points
%
% See also NECPOINTAXES, NECBANNER, NECRICHTEXT, NECLEGEND.

arguments
    ax (1,1) matlab.graphics.axis.Axes
    y (1,1) double
    items (1,:) struct
    opts.FontSize (1,1) double = necStyle().print.legend
    opts.Sample (1,1) double = 11
    opts.Gap (1,1) double = 3.5
    opts.Space (1,1) double = 12
    opts.GroupSpace (1,1) double = 14
end
% Width of each entry with the space after it, from the measured labels
n = numel(items);
wid = zeros(1, n);
for i = 1:n
    if items(i).label == ""
        wid(i) = opts.GroupSpace;
    else
        m = necRichText(ax, [0 0], items(i).label, FontSize=opts.FontSize, Draw=false);
        wid(i) = opts.Sample + opts.Gap + m.width + opts.Space;
    end
end
% The row without the space after its last entry, centred on the axes
w = sum(wid) - opts.Space;
x = (ax.XLim(2) - w) / 2;
for i = 1:n
    if items(i).label ~= ""
        items(i).sample(ax, x, y, opts.Sample);
        necRichText(ax, [x + opts.Sample + opts.Gap, y], items(i).label, FontSize=opts.FontSize, ...
            VerticalAlignment="middle");
    end
    x = x + wid(i);
end
end
