function out = figureOverlapChance(R, opts)
%FIGUREOVERLAPCHANCE  Observed top-k overlap against its chance level k/N (comment 5).
%
%   out = FIGUREOVERLAPCHANCE(R) draws the supplementary figure of comment
%   5 (Rev2 Revision Plan, item 5): for each of the six metrics, a panel of
%   the observed overlap of the isolated and connected top-k lists against
%   the list share k/N, which is the overlap expected by chance
%   (hypergeometric mean), for every system and every list of the run's
%   top-k table (R.compare.topk.T; topkDiagnostics.m): fixed sizes k
%   (circles) and proportional shares p (triangles; k = max(3, ceil(p N))
%   in the rev2 preset, cfg.topk), coloured by scale. Points on the chance
%   line y = x agree no better than random rankings; the vertical distance
%   above it, divided by 1 - k/N, is kappa. The overlap is the run's
%   reported statistic (R.compare.topk.reported): tie-aware under random
%   tie-breaking (D19), positional under node order. The panels fill rows
%   of up to three, with one legend below.
%
%   out = FIGUREOVERLAPCHANCE(R, Name=Value) sets
%     Metrics  metrics to draw, a string row of necNames().metrics.abbrev
%              (default all six)
%     Folder   save the figure as <Folder>/<Name>.fig and .png
%              (saveFigureFiles.m; default "", nothing saved)
%     Name     file name (default "FigOverlapChance")
%     Print    true to draw it at print size in the style of the display
%              items (decision D65; necPrintFigure.m): 183 by 130 mm, K, N
%              and p set as math (default false)
%
% OUTPUT  out, a struct:
%   figure  the figure
%   data    the rows of R.compare.topk.T of the metrics drawn: system,
%           scale, metric, listType, listParam, k, N, overlapChance and
%           the reported overlap
%   files   the paths written
%
% See also TOPKDIAGNOSTICS, COMPARELENSES, MAKEOUTPUTS, NECNAMES, NECSTYLE.

arguments
    R (1,1) struct
    opts.Metrics (1,:) string = necNames().metrics.abbrev.'
    opts.Folder (1,1) string = ""
    opts.Name (1,1) string = "FigOverlapChance"
    opts.Print (1,1) logical = false
end

% The top-k table, the overlap the run reports (D19) and the scales
st = necStyle();
T = R.compare.topk.T;
ov = R.compare.topk.reported.T(1);
scales = ["Urban", "Regional", "Intercity"];
% The panels in rows of up to three columns
nM = numel(opts.Metrics);
nc = min(3, nM);
nr = ceil(nM / nc);
fig = figure("Name", "Overlap against chance", "Color", "w", "Units", "centimeters", ...
    "Position", [2 2 6.2 * nc + 1, 6.2 * nr + 1.6]);
tl = tiledlayout(fig, nr, nc, "TileSpacing", "compact", "Padding", "compact");
% Legend handles: the three scales, then the two list types. Marker size,
% chance line and the labels' symbols: at print size (D65) smaller marks
% and K, N and p as math
ms = 22; lw = 1; interp = "tex";
xl = "List share K/N (chance overlap)";
legendText = [scales, "Fixed K", "Proportional p"];
if opts.Print
    ms = 12; lw = 0.5; interp = "latex";
    xl = "List share $K/N$ (chance overlap)";
    legendText = [scales, "Fixed $K$", "Proportional $p$"];
end
h = gobjects(1, 5);
for j = 1:nM
    ax = nexttile(tl);
    hold(ax, "on")
    % The chance line y = x
    plot(ax, [0 1], [0 1], "-", "Color", st.grey, "LineWidth", lw);
    % The metric's lists by scale and list type: circles for fixed sizes,
    % triangles for proportional shares
    t = T(T.metric == opts.Metrics(j), :);
    for s = 1:3
        for lt = ["fixed", "proportional"]
            r = t(t.scale == scales(s) & t.listType == lt, :);
            mk = "o";
            if lt == "proportional", mk = "^"; end
            hs = scatter(ax, r.overlapChance, r.(ov), ms, st.scaleColors(s, :), "filled", ...
                "Marker", mk, "MarkerFaceAlpha", 0.75, "MarkerEdgeColor", "w", "LineWidth", 0.3);
            if lt == "fixed", h(s) = hs; end
        end
    end
    % Square axes on [0, 1]; y labels on the first column, x labels on the
    % panels with no panel below
    axis(ax, "square")
    set(ax, "XLim", [0 1], "YLim", [0 1], "XTick", 0:0.25:1, "YTick", 0:0.25:1, "FontSize", 9, ...
        "Box", "off", "XGrid", "on", "YGrid", "on", "GridColor", [0.88 0.88 0.88], "GridAlpha", 1)
    title(ax, opts.Metrics(j), "FontSize", 10, "FontWeight", "normal")
    if mod(j - 1, nc) == 0
        ylabel(ax, "Observed overlap", "FontSize", 9)
    end
    if j > nM - nc
        xlabel(ax, xl, "FontSize", 9, "Interpreter", interp)
    end
end
% Legend below the panels: the scales, and proxies (NaN, not drawn) of
% the two markers
h(4) = scatter(nan, nan, ms, [0.4 0.4 0.4], "filled", "Marker", "o");
h(5) = scatter(nan, nan, ms, [0.4 0.4 0.4], "filled", "Marker", "^");
lg = legend(h, legendText, "Orientation", "horizontal", "FontSize", 9, "Interpreter", interp);
lg.Layout.Tile = "south";
lg.Box = "off";
if opts.Print
    necPrintFigure(fig, [st.print.double, 130], Marks=false);
end
% The rows drawn, and the files written
data = T(ismember(T.metric, opts.Metrics), ["system", "scale", "metric", "listType", "listParam", ...
    "k", "N", "overlapChance", ov]);
out = struct("figure", fig, "data", data, "files", saveFigureFiles(fig, opts.Folder, opts.Name));
end
