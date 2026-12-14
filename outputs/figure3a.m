function out = figure3a(R, opts)
%FIGURE3A  Fig. 3a: mean rank shift of the top-10 RWBC lists, by position.
%
%   out = FIGURE3A(R) draws, for list positions 1-10, the mean over the 15
%   layers of the normalized rank shift (the shift divided by the layer's
%   number of stations) of the isolated top 10 under the connected lens
%   (I->C) and of the connected top 10 under the isolated lens (C->I), as
%   bars, with the means over the urban and over the regional layers as
%   points, those of each position joined by a line (bosWashMain.m Section
%   13). The arrays are R.compare.topk.fig3a (compareLenses.m), which a run
%   without RWBC does not have.
%
%   out = FIGURE3A(R, Folder=folder) also saves the figure (saveFigureFiles.m)
%   as <folder>/Fig3a_rankShift.fig and .png; Name=name names the files
%   instead (default "Fig3a_rankShift"). Print=true draws it at print size
%   in the style of the display items (decision D65; necStyle().print,
%   necTypeset.m): Arial words and LaTeX math, the axes open; a run of the
%   rev1 preset is drawn as Rev1 drew it whatever Print is.
%
%   Rev1's x-axis limits and tick labels were set by hand; the limits now
%   widen to the data if needed and the labels follow the ticks, which
%   gives Rev1's figure for Rev1's data. For a run that is not of the rev1
%   preset (Fig. 3a of the Rev2 manuscript; tracker row 55) the panel also
%   carries its legend and axis labels, which Rev1 added in the composite;
%   the annotations of the Rev1 composite stay with the artwork (D64). Its
%   shape is that of Rev1's printed panel (decision D66): a plot box of
%   24.8 by 55.8 mm at print size, the size at which Rev1's 3a printed in
%   its 5-in Fig. 3 (width/height 0.44), or twice that on screen; the
%   legend in four rows above the plot box, the x label on two lines, and
%   x ticks at -60%, -30% and 0%, which fit the narrow plot box at 6 pt.
%   The figure is cut to its contents once drawn (local_fit): about 40 by
%   80 mm at print size.
%
% OUTPUT  out, a struct:
%   figure  the figure
%   data    dChgAvgNorm (10-by-2, columns I->C and C->I), dChgAvgUrbNorm
%           and dChgAvgRegNorm (the same over the urban and the regional
%           layers), and dChgAvgAll (1-by-2, the means over the positions
%           in percent, which the text quotes)
%   files   the paths written
%
% See also COMPARELENSES, SUPPLEMENTARYFIGURE1, SAVEFIGUREFILES.

arguments
    R (1,1) struct
    opts.Folder (1,1) string = ""
    opts.Name (1,1) string = "Fig3a_rankShift"
    opts.Print (1,1) logical = false
end
rev1 = isfield(R, "cfg") && isfield(R.cfg, "preset") && R.cfg.preset == "rev1";
print = opts.Print && ~rev1;

% The arrays of Fig. 3a: the mean normalized shifts over all 15, the six
% urban and the eight regional layers (columns I->C, C->I)
st = necStyle();
F3a = R.compare.topk.fig3a;
dChgAvgNorm = F3a.dChgAvgNorm;
dChgAvgUrbNorm = F3a.dChgAvgUrbNorm;
dChgAvgRegNorm = F3a.dChgAvgRegNorm;
Ccol = st.corridor;
scaleCols = st.scaleColors;

% The figure: for the rev1 preset Rev1's, in MATLAB's default window; for
% Rev2 an axes whose plot box has the size of Rev1's printed panel, 24.8 by
% 55.8 mm, at print size, or twice that on screen (D66), placed with room
% to spare, the figure being cut to its contents once drawn (local_fit)
mk = 35; lw = 0.5;
if rev1
    fig = figure("Name", "Rank Change Summary");
else
    plotBox = [2.48, 5.58] * (2 - print);       % cm
    fig = figure("Name", "Rank Change Summary", "Color", "w", "Units", "centimeters", ...
        "Position", [2, 2, plotBox + 6]);
    axes(fig, "Units", "centimeters", "InnerPosition", [3, 3, plotBox]);
    if print
        P = st.print;
        mk = 10; lw = P.thin;
    end
end
% Bars of the means over all layers, I->C and C->I, position 1 at the top
bhi = barh(1:10, dChgAvgNorm); hold on
ax = gca; xticks(ax.XTick(2:2:end))
yticklabels("#" + string(ax.YTick)); set(gca, 'YDir','reverse'); ax.YAxisLocation = "left";
set(bhi, "FaceAlpha", 0.6, "EdgeAlpha", 0)
bhi(1).FaceColor = st.isolatedToConnected; bhi(2).FaceColor = Ccol;
% The urban and regional means of each position: a line between them and
% a point in each scale's colour, at the offsets of the two grouped bars
% (I->C -0.15, C->I +0.15)
plot([dChgAvgUrbNorm(:,1), dChgAvgRegNorm(:,1)]', ((1:10)'-[0.15,0.15])', Color=[st.isolatedToConnected,0.5], ...
    LineWidth=lw)
plot([dChgAvgUrbNorm(:,2), dChgAvgRegNorm(:,2)]', ((1:10)'+[0.15,0.15])', Color=[Ccol,0.7], LineWidth=lw)
hU = scatter(dChgAvgUrbNorm, (1:10)'+[-0.15,0.15], mk, "Filled", MarkerEdgeColor=scaleCols(1,:), ...
    MarkerFaceColor=scaleCols(1,:), MarkerFaceAlpha=0.7, MarkerEdgeAlpha=0);
hR = scatter(dChgAvgRegNorm, (1:10)'+[-0.15,0.15], mk, "Filled", MarkerEdgeColor=scaleCols(2,:), ...
    MarkerFaceColor=scaleCols(2,:), MarkerFaceAlpha=0.7, MarkerEdgeAlpha=0);
% x limits: Rev1's [-0.62, 0.13], widened to the data where needed; Rev1's
% ticks with one at +10% (rev1 preset), or ticks at -60%, -30% and 0%,
% whose 6-pt labels fit the narrow plot box (Rev2, D66); signed
% percentage labels
v = [dChgAvgNorm(:); dChgAvgUrbNorm(:); dChgAvgRegNorm(:)];
xlim([min(-0.62, min(v) - 0.02), max(0.13, max(v) + 0.02)])   % Rev1: xlim([-0.62,0.13])
if rev1
    ax.XTick = [ax.XTick, 0.1];
else
    ax.XTick = [-0.6, -0.3, 0];
end
ax.XTickLabel = compose("%+d%%", round(100*ax.XTick)).';    % Rev1: {'-50%'; '-30%'; '-10%'; '+10%'}
ax.XTickLabel = replace(ax.XTickLabel, "+0%", "0%");
% Rev2: the axis labels, the x label on two lines, and the legend in four
% rows, framed, centred above the plot box as in Rev1's composite (the
% rev1 preset draws Rev1's panel, whose legend and labels were added in
% the composite). The legend is placed by hand (necLegend.m at print size,
% a native legend of Location "none" on screen): one placed outside by
% MATLAB would take its room from the plot box (D66)
if ~rev1
    objs = [bhi(1), bhi(2), hU(1), hR(1)];
    labs = ["Isolated $\rightarrow$ connected", "Connected $\rightarrow$ isolated", ...
        "Urban mean", "Regional mean"];
    xlabel(["Relative rank change", "(share of the system's stations)"], Interpreter="latex", FontSize=12)
    ylabel("Position in the top-ten list", Interpreter="latex", FontSize=12)
end
if print
    % Open axes, a hairline at zero, and the print type (D65); then the
    % legend, 4 points above the plot box
    ax.Box = "off";
    xline(ax, 0, Color=st.ink, LineWidth=st.print.thin, HandleVisibility="off");
    necTypeset(fig);
    necLegend(objs, labs, Axes=ax, Location="northoutside", Box=true, Margin=4);
elseif ~rev1
    lg = legend(objs, labs, Interpreter="latex", Location="none", FontSize=11);
    drawnow
    ax.Units = "points"; lg.Units = "points";
    ib = ax.InnerPosition;
    lp = lg.Position;
    lg.Position = [ib(1) + (ib(3) - lp(3)) / 2, ib(2) + ib(4) + 6, lp(3:4)];
end
% Rev2: the figure cut to its contents, with 2 points around them at print
% size (6 on screen)
if ~rev1
    fig = local_fit(fig, 2 + 4 * ~print);
end

% The figure, the arrays drawn and the files written
out = struct("figure", fig, "data", struct("dChgAvgNorm", dChgAvgNorm, ...
    "dChgAvgUrbNorm", dChgAvgUrbNorm, "dChgAvgRegNorm", dChgAvgRegNorm, ...
    "dChgAvgAll", F3a.dChgAvgAll), "files", saveFigureFiles(fig, opts.Folder, opts.Name));
end


function fig = local_fit(fig, pad)
%LOCAL_FIT  The figure cut to its contents, with a margin of pad points.
%   fig = LOCAL_FIT(fig, pad) takes the bounding box of the figure's plot
%   axes (the plot box with its tick labels, TightInset, and the extents
%   of its visible texts, axis labels included, which TightInset leaves out
%   where they reach past the plot box's sides), of the axes of its
%   necLegend.m legends and of its visible native legends; moves every
%   axes and native legend by one offset, so that the box starts pad
%   points from the figure's lower-left corner; and gives the figure the
%   box's size plus pad on each side. Every axes keeps its size, so the
%   plot box does; the axes and legends are left in points. A figure drawn
%   at print size (necTypeset.m's appdata "necPrint"), which is saved at
%   its own size, is replaced by a new figure of the final size that takes
%   its axes: an export after a resize can find a figure at the size it
%   was made with (always so in a batch session). A screen figure, saved
%   cropped to its contents, is resized in place.
drawnow
axs = findall(fig, "Type", "axes");
lgs = findall(fig, "Type", "legend", "Visible", "on");
set(axs, "Units", "points");
set(lgs, "Units", "points");
B = zeros(0, 4);
for a = axs(:).'
    if ismember(a.Tag, ["necLegend", "necOverlay"])
        B(end + 1, :) = a.Position; %#ok<AGROW>
        continue
    end
    ip = a.InnerPosition;
    ti = a.TightInset;
    B(end + 1, :) = [ip(1:2) - ti(1:2), ip(3:4) + ti(1:2) + ti(3:4)]; %#ok<AGROW>
    for t = [a.XLabel, a.YLabel, a.Title, findall(a, "-depth", 1, "Type", "text").']
        if t.Visible == "off" || all(strlength(string(t.String)) == 0), continue, end
        u = t.Units;
        t.Units = "points";
        e = t.Extent;
        t.Units = u;
        B(end + 1, :) = [ip(1:2) + e(1:2), e(3:4)]; %#ok<AGROW>
    end
end
for lg = lgs(:).'
    B(end + 1, :) = lg.Position; %#ok<AGROW>
end
lo = min(B(:, 1:2), [], 1);
hi = max(B(:, 1:2) + B(:, 3:4), [], 1);
u = fig.Units;
fig.Units = "points";
if isappdata(fig, "necPrint")
    old = fig;
    fig = figure("Name", old.Name, "Color", old.Color, "Units", "points", ...
        "Position", [old.Position(1:2), hi - lo + 2 * pad]);
    setappdata(fig, "necPrint", true);
    set(axs, "Parent", fig);
    close(old);
else
    fig.Position(3:4) = hi - lo + 2 * pad;
end
fig.Units = u;
for h = [axs(:); lgs(:)].'
    h.Position(1:2) = h.Position(1:2) - lo + pad;
end
drawnow
end
