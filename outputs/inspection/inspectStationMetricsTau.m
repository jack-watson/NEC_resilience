function out = inspectStationMetricsTau(summary, minutes, stations, opts)
%INSPECTSTATIONMETRICSTAU  Connected station metrics against the transfer penalty, and tau in minutes by system (comment 3).
%
%   out = INSPECTSTATIONMETRICSTAU(summary, minutes, stations) draws the
%   connected lens's station metrics at each transfer penalty tau (tracker
%   row 46) in three panels:
%     a  the Spearman correlation of each metric's corridor-wide station
%        values at tau with those at tau 0 (summary.spearmanCorridor),
%        solid; the mean over the 15 layers (summary.spearmanLayersMean),
%        dotted
%     b  where the interchanges (the stations of more than one system)
%        rank in the corridor: their median percentile rank by metric,
%        100 for the station with the highest value and 0 for the lowest,
%        from values rounded to 12 significant digits (D20) with ties at
%        their mean rank
%     c  tau in minutes by system at tau = 1, 2, 4 and 8, each system's
%        minutes per cost unit (ledger D38) times tau, on a log axis in
%        Table 1's order, with the range of the published pure transfer
%        penalties that ledger D4 converted to cost units shaded
%   Degree and DomiRank come from the merged station graph and do not
%   depend on tau (D7). Inspection figure (D40) of tracker row 46.
%
%   out = INSPECTSTATIONMETRICSTAU(___, Name=Value) sets
%     Band    [3.5 18] the shaded range of c, in minutes (ledger D4)
%     Folder  [""] folder of the files <Folder>/<Name>.fig and .png
%             (saveFigureFiles.m); "" saves none
%     Name    ["Insp3e_stationMetricsTau"] file name without extension
%
% INPUT
%   summary   makeAnalysisOutputs.m's table of row 46
%             (StationMetrics_summary.csv): tau, metric (the abbreviations
%             of necNames.m), spearmanCorridor, spearmanLayersMean
%   minutes   the minutes per cost unit by system
%             (StationMetrics_tauMinutes.csv): system (necNames layer
%             names), scale ("Urban", "Regional", "Intercity"),
%             minutesPerUnit
%   stations  the station metrics by tau (StationMetrics_byTau.csv):
%             systems, the station's systems separated by "; ", and one
%             column <metric>_tau<t> per metric name of necNames.m and tau
%             of summary
%
% OUTPUT
%   out  struct: figure; data, a struct with tau, metrics, spearman and
%        spearmanLayers (metrics by tau, panel a), percentile (panel b),
%        nInterchanges and minutes (the systems of panel c in Table 1's
%        order with their minutes per cost unit); files, the two saved
%        paths or an empty string array
%
% See also MAKEANALYSISOUTPUTS, TABLESENSITIVITY, INSPECTTAURANKINGS.

arguments
    summary table
    minutes table
    stations table
    opts.Band (1,2) double = [3.5 18]
    opts.Folder (1,1) string = ""
    opts.Name (1,1) string = "Insp3e_stationMetricsTau"
end

nm = necNames();
st = necStyle();
summary.metric = string(summary.metric);
tauVals = unique(summary.tau).';
xPos = 1:numel(tauVals);
nMet = height(nm.metrics);
fig = figure("Name", "Station metrics by tau", "Color", "w", "Units", "centimeters", ...
    "Position", [2 2 26 15]);
tl = tiledlayout(fig, 2, 2, "TileSpacing", "compact", "Padding", "compact");

% a  Spearman with tau 0: corridor-wide (solid) and the layer mean (dotted)
ax = nexttile(tl, 1);
hold(ax, "on")
rhoC = nan(nMet, numel(tauVals));
rhoL = rhoC;
hm = gobjects(nMet, 1);
for j = 1:nMet
    r = summary(summary.metric == nm.metrics.abbrev(j), :);
    [found, at] = ismember(tauVals, r.tau);
    rhoC(j, found) = r.spearmanCorridor(at(found));
    rhoL(j, found) = r.spearmanLayersMean(at(found));
    hm(j) = plot(ax, xPos, rhoC(j, :), "-", "Marker", st.markers(j), "Color", st.metricColors(j, :), ...
        "MarkerFaceColor", st.metricColors(j, :), "MarkerSize", 5, "LineWidth", 1.4);
    plot(ax, xPos, rhoL(j, :), ":", "Color", st.metricColors(j, :), "LineWidth", 1);
end
local_tauAxes(ax, tauVals);
ylabel(ax, "Spearman with \tau = 0")
legend(ax, hm, nm.metrics.abbrev, "Location", "southwest", "Box", "off", "FontSize", 7)
title(ax, "a  Station values against \tau = 0 (solid: corridor; dotted: layer mean)", ...
    "FontWeight", "normal", "FontSize", 9)

% b  Median corridor-wide percentile rank of the interchanges
ax = nexttile(tl, 3);
hold(ax, "on")
isInter = contains(string(stations.systems), ";");
nSt = height(stations);
pctl = nan(nMet, numel(tauVals));
for j = 1:nMet
    for t = 1:numel(tauVals)
        v = round(stations.(nm.metrics.name(j) + "_tau" + tauVals(t)), 12, "significant");
        rk = local_rankDesc(v);
        p = 100 * (nSt - rk) / (nSt - 1);
        pctl(j, t) = median(p(isInter), "omitnan");
    end
    plot(ax, xPos, pctl(j, :), "-", "Marker", st.markers(j), "Color", st.metricColors(j, :), ...
        "MarkerFaceColor", st.metricColors(j, :), "MarkerSize", 5, "LineWidth", 1.4);
end
local_tauAxes(ax, tauVals);
ylim(ax, [5 * floor(min(pctl(:)) / 5), 100])
ylabel(ax, "Median percentile rank")
xlabel(ax, "Transfer penalty \tau (cost units)")
title(ax, sprintf("b  Where the %d interchanges rank in the corridor", nnz(isInter)), ...
    "FontWeight", "normal", "FontSize", 9)

% c  Tau in minutes by system, Table 1's order from the top, log axis
ax = nexttile(tl, 2, [2 1]);
hold(ax, "on")
sysOrder = nm.layers.name(nm.order.table1);
[found, at] = ismember(sysOrder, string(minutes.system));
sysOrder = sysOrder(found);
mpu = minutes.minutesPerUnit(at(found));
sysScale = string(minutes.scale(at(found)));
scaleNames = ["Urban", "Regional", "Intercity"];
nSys = numel(sysOrder);
yPos = (nSys:-1:1).';
fill(ax, opts.Band([1 2 2 1]), [0.4 0.4 nSys + 0.6 nSys + 0.6], st.grey, "FaceAlpha", 0.18, ...
    "EdgeColor", "none");
tauPos = tauVals(tauVals > 0);
mk = ["o", "o", "square", "diamond"];
for i = 1:nSys
    col = st.scaleColors(scaleNames == sysScale(i), :);
    plot(ax, mpu(i) * tauPos([1 end]), yPos(i) * [1 1], "-", "Color", col, "LineWidth", 1);
    for t = 1:numel(tauPos)
        plot(ax, mpu(i) * tauPos(t), yPos(i), mk(min(t, numel(mk))), "Color", col, ...
            "MarkerFaceColor", local_face(t, col), "MarkerSize", 5);
    end
end
set(ax, "XScale", "log", "XLim", [1 150], "XTick", [1 2 5 10 20 50 100], "YLim", [0.4 nSys + 0.6], ...
    "YTick", 1:nSys, "YTickLabel", flip(sysOrder), "FontSize", 8, "Box", "off", "XGrid", "on", ...
    "GridColor", [0.88 0.88 0.88], "GridAlpha", 1)
xlabel(ax, "\tau in minutes")
% A legend of the markers in grey, and the band
hl = arrayfun(@(t) plot(ax, nan, nan, mk(min(t, numel(mk))), "Color", st.ink, ...
    "MarkerFaceColor", local_face(t, st.ink)), 1:numel(tauPos));
hb = fill(ax, nan(1, 4), nan(1, 4), st.grey, "FaceAlpha", 0.18, "EdgeColor", "none");
legend(ax, [hl, hb], ["\tau = " + string(tauPos), ...
    sprintf("Published pure penalties, %g-%g min (D4)", opts.Band)], "Location", "southoutside", ...
    "Box", "off", "FontSize", 7, "NumColumns", 3)
title(ax, "c  \tau in minutes by system (D38); colour: scale", "FontWeight", "normal", "FontSize", 9)

data = struct("tau", tauVals, "metrics", nm.metrics.abbrev.', "spearman", rhoC, "spearmanLayers", rhoL, ...
    "percentile", pctl, "nInterchanges", nnz(isInter), ...
    "minutes", table(sysOrder, sysScale, mpu, VariableNames=["system", "scale", "minutesPerUnit"]));
out = struct("figure", fig, "data", data, "files", saveFigureFiles(fig, opts.Folder, opts.Name));
end


function local_tauAxes(ax, tauVals)
%LOCAL_TAUAXES  Tau axis of panels a and b: one tick per tau at x = 1, 2, ...
set(ax, "XTick", 1:numel(tauVals), "XTickLabel", string(tauVals), "XLim", [0.7, numel(tauVals) + 0.3], ...
    "FontSize", 8, "Box", "off", "YGrid", "on", "GridColor", [0.88 0.88 0.88], "GridAlpha", 1)
end

function rk = local_rankDesc(v)
%LOCAL_RANKDESC  Rank 1 for the highest value, ties at their mean rank
%   (as tiedrank(-v), without its toolbox).
[~, ~, g] = unique(v);
cnt = accumarray(g, 1);
above = flipud(cumsum(flipud(cnt))) - cnt;
rankU = above + (cnt + 1) / 2;
rk = rankU(g);
end

function face = local_face(t, col)
%LOCAL_FACE  The marker face of panel c: open for the first tau, filled after.
face = col;
if t == 1
    face = [1 1 1];
end
end
