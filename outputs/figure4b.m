function out = figure4b(R, opts)
%FIGURE4B  Fig. 4b: failure and recovery curves of every layer under RWBC.
%
%   out = FIGURE4B(R) draws, in a 4-by-4 tiled layout (tiles in the order
%   of necStyle().tileOrder; the last tile stays empty), the RWBC
%   stress-test curves of each layer (bosWashMain.m Section 7, tiled
%   layout tl2): the corridor curves R(G) in gold and the layer curves R(S)
%   in the layer's scale colour, connected order solid and isolated order
%   dotted, with the turnaround t_{f-r}. The curves are
%   R.curves.<measure>.rwbc (runStressTests.m).
%
%   out = FIGURE4B(R, Measure=m, Folder=folder) draws performance measure
%   m (default: the first of the run) and saves the figure as
%   <folder>/Fig4b_curves.fig and .png; Name=name names the files instead
%   (default "Fig4b_curves"). Print=true draws the Rev2 panel at print
%   size in the style of the display items (decision D65;
%   necStyle().print, necTypeset.m): 183 mm wide, the tiles placed so
%   that each is 1.09 times as wide as it is high, as in the authors'
%   composite of 16 November 2026 (about 50 mm in all), long system names
%   on two lines, curves at 1 pt; the rev1 preset ignores it.
%
%   For a run of the rev1 preset the figure is Rev1's panel. For any other
%   run it is panel b of Fig. 4 of the Rev2 manuscript in the layout of
%   the published Rev1 composite (tracker row 55, D64): two rows of eight
%   tiles, the urban systems and Amtrak on the left (Baltimore, MBTA
%   Subway, SEPTA Metro, Washington Metro; NYC Subway, PATH, the legend,
%   Amtrak) and the regional systems on the right (CT Rail, LIRR,
%   Metro-North, NJ Transit; MARC, MBTA Commuter Rail, SEPTA Regional
%   Rail, VRE), titled with the names of Table 1 (necNames tableName),
%   without tick labels, and with the turnaround as a plain line. Its
%   legend labels performance q(t) as the text writes it and is titled
%   with the ranking, RWBC (necNames.m, audit D2); at print size the
%   samples of the focal-system curves are drawn in the three scale
%   colours, as in the composite of 16 November 2026
%   (Fig4ab_all_reformatted.png), and on screen they are grey, with the
%   system colour named in the title.
%
% OUTPUT  out, a struct:
%   figure  the figure
%   data    curves, the 15-by-2 cell R.curves.<m>.rwbc ({k,1} corridor,
%           {k,2} layer; row 1 connected, row 2 isolated), and measure
%   files   the paths written
%
% See also FIGURE4A, RUNSTRESSTESTS, DIAGNOSTICFIGURES, SAVEFIGUREFILES.

arguments
    R (1,1) struct
    opts.Measure (1,1) string = string(R.curves.measures(1))
    opts.Folder (1,1) string = ""
    opts.Name (1,1) string = "Fig4b_curves"
    opts.Print (1,1) logical = false
end

% Names, styles and the RWBC curves of the measure ({k,1} corridor, {k,2}
% layer; row 1 connected, row 2 isolated)
st = necStyle();
nm = necNames();
sysNames = nm.layers.name.';
layerScale = nm.layers.scale.';
E_arr_rwbc = R.curves.(opts.Measure).rwbc;
Ccol = st.corridor;
textSz = st.textSize;
tileOrder = st.tileOrder;
nSys = numel(sysNames);

% Rev2: the layout of the published composite (local_rev2)
if ~(isfield(R, "cfg") && isfield(R.cfg, "preset") && R.cfg.preset == "rev1")
    fig2 = local_rev2(E_arr_rwbc, nm, st, opts.Print);
    out = struct("figure", fig2, "data", struct("curves", {E_arr_rwbc}, "measure", opts.Measure), ...
        "files", saveFigureFiles(fig2, opts.Folder, opts.Name));
    return
end

% One tile per layer in the 4-by-4 layout
fig2 = figure; tl2 = tiledlayout(fig2, 4,4);
for i = 1:nSys
    % The layer's scale colour, and where its t_{f-r} label sits (Rev1:
    % at the top for four layers, in the middle for the others)
    scaleTF = layerScale(i) == ["Urban", "Commuter", "National"];
    scaleColi = st.scaleColors(scaleTF,:);
    GfrPlt = E_arr_rwbc{i,1}; SfrPlt = E_arr_rwbc{i,2};
    if any(sysNames(i) == ["NYC Subway", "Metro-North", "NJ Transit", "SEPTA Regional"])
        LblVAi = "top"; LblHAi = "left";
    else
        LblVAi = "middle"; LblHAi = "left";
    end

    % Corridor curves in gold and layer curves in the scale colour, solid
    % connected and dotted isolated
    tj = nexttile(tl2, tileOrder(i));
    plot(GfrPlt(1,:), '-', LineWidth=2, Color=Ccol); hold on
    plot(GfrPlt(2,:), ':', LineWidth=2, Color=Ccol);
    plot(SfrPlt(1,:), "-", LineWidth=2, Color=scaleColi);
    plot(SfrPlt(2,:), ":", LineWidth=2, Color=scaleColi);
    % The turnaround, the title, the limits, a frame on the top and right,
    % and the ticks (three on x, 0 and 1 on y)
    xline((numel(GfrPlt(1,:))+1)/2, "-k", "$t_{f \textrm{-} r}$", Interpreter="latex", ...
        FontSize=textSz, LabelVerticalAlignment=LblVAi, LabelHorizontalAlignment=LblHAi)
    title(tj, sysNames(i), Interpreter="latex", FontSize=textSz)
    ylim([-0.02, 1.1])
    xlim([0, numel(GfrPlt(1,:))+1])
    tj.Box = "off";
    xline(tj,tj.XLim(2))
    yline(tj,tj.YLim(2))
    set(tj,'TickLength',[0.01 0])
    tj.XTick = [0, tj.XTick(end)/2, tj.XTick(end)];
    tj.YTick = [0 1];
end

% The figure, the curves drawn and the files written
out = struct("figure", fig2, "data", struct("curves", {E_arr_rwbc}, "measure", opts.Measure), ...
    "files", saveFigureFiles(fig2, opts.Folder, opts.Name));
end


function fig = local_rev2(E, nm, st, print)
%LOCAL_REV2  Fig. 4b of the Rev2 manuscript in the published composite's
%   layout: two rows of eight tiles, urban systems and Amtrak on the left,
%   regional systems on the right, the legend in tile 11. E is the 15-by-2
%   cell of RWBC curves, nm necNames(), st necStyle(); print draws it at
%   print size (D65). Returns the figure.
% Tile of each layer (layers in necNames' order): Baltimore 1, MBTA Subway
% 2, SEPTA Metro 3, Washington Metro 4, CT Rail 5, LIRR 6, Metro-North 7,
% NJ Transit 8; NYC Subway 9, PATH 10, Amtrak 12, MARC 13, MBTA Commuter
% 14, SEPTA Regional 15, VRE 16
tiles = [5 6 13 14 7 8 15 16 12 1 2 9 10 3 4];
sz = [36 10]; lw = [1.5 0.5];
if print
    [pos, height] = local_tiles(st.print.double / 10);
    sz = [st.print.double / 10, height]; lw = [1, st.print.hair];
end
fig = figure("Color", "w", "Units", "centimeters", "Position", [2 2 sz]);
if print
    % At print size the tiles are placed in centimetres (local_tiles)
    tile = @(k) axes(fig, Units="centimeters", Position=pos(k, :));
else
    tl = tiledlayout(fig, 2, 8, "TileSpacing", "compact", "Padding", "compact");
    tile = @(k) nexttile(tl, k);
end
for i = 1:numel(tiles)
    scaleTF = nm.layers.scale(i) == ["Urban", "Commuter", "National"];
    col = st.scaleColors(scaleTF, :);
    G = E{i, 1};
    S = E{i, 2};
    ax = tile(tiles(i));
    plot(ax, G(1, :), "-", LineWidth=lw(1), Color=st.corridor); hold(ax, "on")
    plot(ax, G(2, :), ":", LineWidth=lw(1), Color=st.corridor);
    plot(ax, S(1, :), "-", LineWidth=lw(1), Color=col);
    plot(ax, S(2, :), ":", LineWidth=lw(1), Color=col);
    n = numel(G(1, :));
    xline(ax, (n + 1) / 2, "-", Color=[0.6 0.6 0.6], LineWidth=lw(2));
    name = nm.layers.tableName(i);
    if print
        name = local_wrap(name, 15);
    end
    title(ax, name, Interpreter="none", FontSize=10, FontWeight="normal");
    ylim(ax, [-0.02, 1.05]); xlim(ax, [0, n + 1]);
    ax.XTick = []; ax.YTick = []; ax.Box = "on";
end
% The legend tile: proxies of the four line styles
ax = tile(11);
hold(ax, "on")
h = [plot(ax, nan, nan, "-", LineWidth=lw(1), Color=st.corridor), ...
    plot(ax, nan, nan, ":", LineWidth=lw(1), Color=st.corridor), ...
    plot(ax, nan, nan, "-", LineWidth=lw(1), Color=[0.35 0.35 0.35]), ...
    plot(ax, nan, nan, ":", LineWidth=lw(1), Color=[0.35 0.35 0.35])];
axis(ax, "off")
labels = nm.display.qCurves;
if print
    % The type set first, then the legend (necLegend.m), centred in its
    % tile and titled with the ranking; then each focal-system sample
    % redrawn in three equal parts in the scale colours (urban, regional,
    % intercity), in its own line style
    necTypeset(fig);
    L = necLegend(h, labels, Axes=ax, Location="west", Margin=0, Box=true, Title=nm.display.rankings);
    for j = 3:4
        smp = L.samples(j);
        e = linspace(smp.XData(1), smp.XData(end), 4);
        for c = 1:3
            line(L.axes, e(c:c + 1), smp.YData(1:2), Color=st.scaleColors(c, :), ...
                LineStyle=smp.LineStyle, LineWidth=smp.LineWidth);
        end
        delete(smp)
    end
    return
end
lg = legend(ax, h, labels, Interpreter="latex", FontSize=11, Location="west", Box="on");
lg.Title.String = nm.display.rankings + "; system colour: $S^k$";
lg.Title.Interpreter = "latex";
end


function [pos, height] = local_tiles(width)
%LOCAL_TILES  The print layout of Fig. 4b in a figure width cm wide: pos,
%   16-by-4, the inner position [x y w h] in centimetres of each tile, row
%   by row from the upper left; height, the figure's height in cm. Each
%   tile is 1.09 times as wide as it is high and the tiles are 0.145 of a
%   tile's width apart, as in the authors' composite of 16 November 2026
%   (Fig4ab_all_reformatted.png), with 0.7 cm above each row for titles of
%   two lines; the grid spans the plot boxes of panel a (1.1 to 18.15 cm
%   at 183 mm; figure4a.m, local_print).
left = 1.1; right = width - 18.15; top = 0.05; bottom = 0.1; titleH = 0.7;
aspect = 1.09; gap = 0.145;
w = (width - left - right) / (8 + 7 * gap);
h = w / aspect;
height = top + 2 * (titleH + h) + bottom;
pos = zeros(16, 4);
for k = 1:16
    r = ceil(k / 8);
    c = k - 8 * (r - 1);
    pos(k, :) = [left + (c - 1) * (1 + gap) * w, height - top - r * (titleH + h), w, h];
end
end


function s = local_wrap(s, n)
%LOCAL_WRAP  A name longer than n characters on two lines, broken at the
%   space nearest its middle.
if strlength(s) <= n
    return
end
sp = strfind(s, " ");
if isempty(sp)
    return
end
[~, k] = min(abs(sp - strlength(s) / 2));
s = [extractBefore(s, sp(k)); extractAfter(s, sp(k))];
end
