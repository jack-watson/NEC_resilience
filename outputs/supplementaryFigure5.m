function out = supplementaryFigure5(T, opts)
%SUPPLEMENTARYFIGURE5  Supplementary Fig. 5: first stage of the gravity models against theta.
%
%   out = SUPPLEMENTARYFIGURE5(T) draws, from the table of
%   supplementaryTable3.m (one row per gravity model), four panels against
%   the parameter theta, power-law models in one colour and exponential in
%   another, the baseline (power law, theta = 1.5) marked by a dotted
%   vertical line named in panel b's legend (Rev1 Supplement S4.1; Rev1
%   drew them with gravityMdlSensitivity.m):
%     a  residuals of the balancing, relative to the trip total: the total
%        (circles), the row sums (squares) and the column sums (triangles),
%        on a log scale
%     b  trip cost: the trip-weighted mean (solid) and median (dashed),
%        with the 10th-90th percentile range shaded
%     c  shares of the corridor's modeled trips between stations that share
%        a system (solid) and that share none (dashed), by the shared-system
%        rule (D21)
%     d  distance of the trip-length distribution from the baseline's: the
%        sum of the absolute differences of the binned shares (L1, solid)
%        and the largest difference of the cumulative shares (KS, dashed)
%   Residuals of exactly zero are drawn at 1e-17, below the axis's range of
%   double precision, so that every model appears.
%
%   out = SUPPLEMENTARYFIGURE5(T, Folder=folder, Name=name) also saves the
%   figure as <folder>/<name>.fig and .png (saveFigureFiles.m; default name
%   "SuppFig5_gravityFirstStage"). Print=true draws it at print size in the
%   style of the display items (decision D65; necPrintFigure.m): 183 by
%   130 mm.
%
% OUTPUT  out, a struct:
%   figure  the figure
%   data    T, the rows drawn
%   files   the paths written (empty without Folder)
%
% See also SUPPLEMENTARYTABLE3, SUPPLEMENTARYFIGURE6, SUPPLEMENTARYFIGURE7,
%          MAKEDISPLAYITEMS.

arguments
    T table
    opts.Folder (1,1) string = ""
    opts.Name (1,1) string = "SuppFig5_gravityFirstStage"
    opts.Print (1,1) logical = false
end

% The two model families, their colours, and the baseline's theta
st = necStyle();
models = ["Power", "Exponential"];
cols = [st.metricColors(1, :); st.metricColors(2, :)];
b = T.Model == "Power" & T.theta == 1.5;
fig = figure("Color", "w", "Units", "centimeters", "Position", [2 2 22 16], ...
    "Name", "Supplementary Fig. 5");
tl = tiledlayout(fig, 2, 2, "TileSpacing", "compact", "Padding", "compact");
floorv = 1e-17;

% a: residuals
ax = nexttile(tl); hold(ax, "on")
mk = ["o", "s", "^"];
v = ["demandRelErr", "rowRelL1Err", "colRelL1Err"];
for f = 1:2
    r = sortrows(T(T.Model == models(f), :), "theta");
    for j = 1:3
        y = max(abs(r.(v(j))), floorv);
        plot(ax, r.theta, y, "-", "Marker", mk(j), "Color", cols(f, :), "MarkerSize", 4, ...
            "MarkerFaceColor", cols(f, :), "LineWidth", 1);
    end
end
set(ax, "YScale", "log")
ylabel(ax, "Relative residual")
local_axis(ax, T, b, "a");
h = arrayfun(@(j) plot(ax, nan, nan, "-k", "Marker", mk(j), "MarkerSize", 4, "MarkerFaceColor", "k"), 1:3);
legend(ax, h, ["Trip total", "Row sums", "Column sums"], "Location", "best", "FontSize", 8, "Box", "off");

% b: trip cost, mean and median, 10th-90th percentile range
ax = nexttile(tl); hold(ax, "on")
hb = gobjects(1, 2);
for f = 1:2
    r = sortrows(T(T.Model == models(f), :), "theta");
    fill(ax, [r.theta; flipud(r.theta)], [r.p10Cost; flipud(r.p90Cost)], cols(f, :), ...
        "FaceAlpha", 0.12, "EdgeColor", "none");
    hb(f) = plot(ax, r.theta, r.meanCost, "-o", "Color", cols(f, :), "MarkerSize", 4, ...
        "MarkerFaceColor", cols(f, :), "LineWidth", 1.2);
    plot(ax, r.theta, r.medianCost, "--", "Color", cols(f, :), "LineWidth", 1.2);
end
ylabel(ax, "Trip cost (network-cost units)")
hx = local_axis(ax, T, b, "b");
hm = plot(ax, nan, nan, "--k");
hp = fill(ax, nan, nan, [0.5 0.5 0.5], "FaceAlpha", 0.25, "EdgeColor", "none");
legend(ax, [hb, hm, hp, hx], ["Power law (mean)", "Exponential (mean)", "Median", ...
    "10th" + char(8211) + "90th percentile", "Baseline model"], "Location", "northeast", "FontSize", 8, ...
    "Box", "off");
if opts.Print
    % At print size the legend needs room above the percentile bands
    ax.YLim(2) = 1.45 * ax.YLim(2);
end

% c: within- and cross-system shares
ax = nexttile(tl); hold(ax, "on")
for f = 1:2
    r = sortrows(T(T.Model == models(f), :), "theta");
    plot(ax, r.theta, r.within, "-o", "Color", cols(f, :), "MarkerSize", 4, "MarkerFaceColor", cols(f, :), "LineWidth", 1.2);
    plot(ax, r.theta, r.cross, "--s", "Color", cols(f, :), "MarkerSize", 4, "LineWidth", 1.2);
end
ylabel(ax, "Share of modeled trips (%)")
local_axis(ax, T, b, "c");
hs = [plot(ax, nan, nan, "-k"), plot(ax, nan, nan, "--k")];
legend(ax, hs, ["Within a system", "Across systems"], "Location", "best", "FontSize", 8, "Box", "off");

% d: distance of the trip-length distribution from the baseline's
ax = nexttile(tl); hold(ax, "on")
for f = 1:2
    r = sortrows(T(T.Model == models(f), :), "theta");
    plot(ax, r.theta, r.tldL1, "-o", "Color", cols(f, :), "MarkerSize", 4, "MarkerFaceColor", cols(f, :), "LineWidth", 1.2);
    plot(ax, r.theta, r.tldKS, "--s", "Color", cols(f, :), "MarkerSize", 4, "LineWidth", 1.2);
end
ylabel(ax, "Distance from the baseline")
local_axis(ax, T, b, "d");
hs = [plot(ax, nan, nan, "-k"), plot(ax, nan, nan, "--k")];
legend(ax, hs, ["L_1 of binned shares", "KS (cumulative shares)"], "Location", "best", "FontSize", 8, "Box", "off");

if opts.Print
    necPrintFigure(fig, [st.print.double, 130]);
end
out = struct("figure", fig, "data", struct("T", T), "files", saveFigureFiles(fig, opts.Folder, opts.Name));
end


function hx = local_axis(ax, T, b, tag)
%LOCAL_AXIS  The theta axis, the baseline's dotted line (returned, for a
%   legend), the grid and the panel letter of one panel.
xlabel(ax, "\theta")
hx = xline(ax, T.theta(find(b, 1)), ":", "Color", [0.3 0.3 0.3]);
set(ax, "XLim", [min(T.theta) - 0.1, max(T.theta) + 0.1], "XTick", 0.5:0.5:3, "Box", "off", ...
    "YGrid", "on", "XGrid", "on", "GridColor", [0.88 0.88 0.88], "GridAlpha", 1, "FontSize", 9)
text(ax, -0.12, 1.02, tag, "Units", "normalized", "FontWeight", "bold", "FontSize", 11, ...
    "VerticalAlignment", "bottom")
end
