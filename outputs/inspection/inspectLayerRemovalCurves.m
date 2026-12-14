function out = inspectLayerRemovalCurves(runs, opts)
%INSPECTLAYERREMOVALCURVES  Corridor efficiency curves under whole-station and layer-only removal (comment 4).
%
%   out = INSPECTLAYERREMOVALCURVES(runs) draws, for four systems with
%   many interchanges (default NJ Transit, NYC Subway, Amtrak and PATH) and
%   one metric (default "RWBC"), the corridor's normalized performance
%   q(t) (default efficiency) through the stress test under whole-station
%   removal (solid) and layer-only removal (dashed; cfg.removal = "layer",
%   tracker row 25), for the connected (blue) and isolated (grey) orders,
%   one panel per system, two panels per row. Under layer-only removal a
%   station stays in the corridor while another system serves it, so the
%   two curves coincide until the first interchange is removed and the
%   layer-only curve is never lower. Under random tie-breaking the curves
%   are the mean over the permutations. Inspection figure (D40) of tracker
%   row 34.
%
%   The two runs are the first of the set in runSet.m's order with tau =
%   Tau and summed ridership, one with whole-station and one with
%   layer-only removal; their other settings are not compared, and the
%   interchange counts are those of the whole-station run's network.
%
%   out = INSPECTLAYERREMOVALCURVES(runs, Name=Value) sets
%     Tau      [0] transfer penalty of the two runs (cost units)
%     Systems  [["NJ Transit", "NYC Subway", "Amtrak", "PATH"]] systems
%              drawn, by necNames().layers.name
%     Metric   ["RWBC"] the metric of the station orders, by its necNames
%              abbreviation
%     Measure  ["efficiency"] the performance measure (R.curves.<Measure>)
%     Folder   [""] folder of the files <Folder>/<Name>.fig and .png
%              (saveFigureFiles.m); "" saves none
%     Name     ["Insp4a_layerRemovalCurves"] file name without extension
%
% INPUT
%   runs  runSet.m's struct array: tau, ridership, removal and R (curves,
%         net) of each run
%
% OUTPUT
%   out  struct: figure; data, one field per system (its name made a valid
%        field name) with the corridor curves station and layer, each
%        2-by-(2n+1), rows the connected and isolated orders; files, the
%        two saved paths or an empty string array
%
%   Errors: inspectLayerRemovalCurves:runs when the set lacks either run.
%
% See also RUNSTRESSTESTS, STRESSTESTPEG, INSPECTLAYERREMOVALSCORES,
%          INSPECTIONFIGURES.

arguments
    runs struct
    opts.Tau (1,1) double = 0
    opts.Systems (1,:) string = ["NJ Transit", "NYC Subway", "Amtrak", "PATH"]
    opts.Metric (1,1) string = "RWBC"
    opts.Measure (1,1) string = "efficiency"
    opts.Folder (1,1) string = ""
    opts.Name (1,1) string = "Insp4a_layerRemovalCurves"
end

nm = necNames();
st = necStyle();
f = nm.metrics.name(nm.metrics.abbrev == opts.Metric);
% The first whole-station and the first layer-only run at Tau with
% summed ridership, in set order
iS = find([runs.tau] == opts.Tau & [runs.ridership] == "sum" & [runs.removal] == "station", 1);
iL = find([runs.tau] == opts.Tau & [runs.ridership] == "sum" & [runs.removal] == "layer", 1);
if isempty(iS) || isempty(iL)
    error("inspectLayerRemovalCurves:runs", "The set needs a whole-station and a layer-only run at tau %g.", opts.Tau);
end
% Their corridor curves of the measure and metric (cell {k,1}: rows the
% connected and isolated orders) and the interchanges of the network
CS = runs(iS).R.curves.(opts.Measure).(f);
CL = runs(iL).R.curves.(opts.Measure).(f);
multi = sum(runs(iS).R.net.member, 2) > 1;
nS = numel(opts.Systems);
fig = figure("Name", "Layer-only removal curves", "Color", "w", "Units", "centimeters", "Position", [2 2 22 15]);
tl = tiledlayout(fig, ceil(nS / 2), 2, "TileSpacing", "compact", "Padding", "compact");
data = struct();
for i = 1:nS
    % The system's layer; its n stations give 2n+1 states, on [0, 1] from
    % the intact network through the last removal (0.5) to restored
    k = find(nm.layers.name == opts.Systems(i));
    n = (size(CS{k, 1}, 2) - 1) / 2;
    x = (0:2 * n) / (2 * n);
    ax = nexttile(tl); hold(ax, "on")
    h = gobjects(1, 4);
    % Whole station solid, layer only dashed and darker; connected blue,
    % isolated grey
    h(1) = plot(ax, x, CS{k, 1}(1, :), "-", "Color", st.groupColors(1, :), "LineWidth", 1.3);
    h(2) = plot(ax, x, CS{k, 1}(2, :), "-", "Color", st.grey, "LineWidth", 1.3);
    h(3) = plot(ax, x, CL{k, 1}(1, :), "--", "Color", st.groupColors(1, :) * 0.75, "LineWidth", 1.1);
    h(4) = plot(ax, x, CL{k, 1}(2, :), "--", "Color", st.grey * 0.7, "LineWidth", 1.1);
    % The last removal t_f-r; the title counts stations and interchanges
    xline(ax, 0.5, "Color", st.ink, "LineWidth", 0.5);
    nInter = nnz(multi(runs(iS).R.net.stationIdx{k}));
    set(ax, "XLim", [0 1], "XTick", [0 0.5 1], "XTickLabel", ["intact", "t_{f-r}", "restored"], "FontSize", 8, ...
        "Box", "off", "YGrid", "on", "GridColor", [0.88 0.88 0.88], "GridAlpha", 1)
    title(ax, sprintf("%s: %d stations, %d interchanges", opts.Systems(i), n, nInter), "FontWeight", "normal", "FontSize", 9)
    if mod(i - 1, 2) == 0, ylabel(ax, "Corridor q(t)"); end
    data.(matlab.lang.makeValidName(opts.Systems(i))) = struct("station", CS{k, 1}, "layer", CL{k, 1});
end
% One legend below the panels
lg = legend(h, ["Connected, whole station", "Isolated, whole station", "Connected, layer only", "Isolated, layer only"], ...
    "Orientation", "horizontal", "FontSize", 8, "NumColumns", 2);
lg.Layout.Tile = "south"; lg.Box = "off";
title(tl, sprintf("Corridor %s through the stress test, %s orders, tau %g", opts.Measure, opts.Metric, opts.Tau), "FontSize", 10)
out = struct("figure", fig, "data", data, "files", saveFigureFiles(fig, opts.Folder, opts.Name));
end
