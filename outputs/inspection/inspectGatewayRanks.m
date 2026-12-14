function out = inspectGatewayRanks(runs, opts)
%INSPECTGATEWAYRANKS  Connected ranks of the gateway interchanges the connected lens promotes most, across configurations (comment 3).
%
%   out = INSPECTGATEWAYRANKS(runs) tests the hypothesis of comment 3 that
%   free transfers and summed interchange ridership inflate gateway
%   priorities. In the baseline run of the set (runSet.m) it takes, for one
%   metric (default "RWBC"), the interchanges (stations of two or more
%   layers, each once per system that serves it) that the connected lens
%   promotes most over the isolated lens within their own system (largest
%   drop in rank percentile), and draws, one row per interchange on a log
%   axis, its rank in its system (1 = first; mid-ranks for ties, after
%   D20's rounding): an open grey circle at its isolated rank, joined by a
%   grey line to its connected rank in the baseline (dark grey), then its
%   connected rank under each other run with whole-station removal (blue,
%   darker for larger tau; orange diamond for the complete-overlap
%   ridership rule), each in its own slot of the row so that equal ranks
%   stay visible, and a grey bar at the system's station count (the last
%   rank). A coloured marker that moves back toward the open circle is a
%   gateway whose promotion depends on the transfer or ridership
%   assumption. Rankings do not depend on the removal mode, so layer-only
%   runs are left out. Inspection figure (D40) of tracker row 34.
%
%   The other runs are those of the set with whole-station removal: summed
%   ridership by tau, then the complete-overlap runs by tau, labelled
%   "tau t" or "complete overlap, tau t". The labels name tau and the
%   ridership rule only, so the set should vary only those and the removal
%   mode.
%
%   out = INSPECTGATEWAYRANKS(runs, Name=Value) sets
%     Metric  ["RWBC"] the metric, by its necNames abbreviation
%     N       [12] the number of interchanges followed
%     Folder  [""] folder of the files <Folder>/<Name>.fig and .png
%             (saveFigureFiles.m); "" saves none
%     Name    ["Insp3c_gatewayRanks"] file name without extension
%
% INPUT
%   runs  runSet.m's struct array: R (net, metrics, cfg), tau, ridership,
%         removal and isBaseline of each run
%
% OUTPUT
%   out  struct: figure; data, one row per interchange: layer, local (its
%        index among the stations of S{k}), station, pI and pC0 (isolated
%        and baseline connected rank percentiles, 0 = first), promotion
%        (pI - pC0), n (stations of the system), rankI (isolated rank) and
%        one rank_<label> column per run drawn, the baseline first; files,
%        the two saved paths or an empty string array
%
% See also RUNSET, COMPARECONFIGURATIONS, INSPECTIONFIGURES.

arguments
    runs struct
    opts.Metric (1,1) string = "RWBC"
    opts.N (1,1) double {mustBeInteger, mustBePositive} = 12
    opts.Folder (1,1) string = ""
    opts.Name (1,1) string = "Insp3c_gatewayRanks"
end

% The metric's field name, the baseline run and the interchanges of G
nm = necNames();
f = nm.metrics.name(nm.metrics.abbrev == opts.Metric);
B = runs([runs.isBaseline]).R;
K = height(B.net.layers);
multi = sum(B.net.member, 2) > 1;
% The runs drawn: the baseline, then the other whole-station runs,
% summed ridership by tau, then the complete-overlap runs by tau
sel = [runs.removal] == "station";
use = runs(sel & ~[runs.isBaseline]);
[~, o] = sortrows([double([use.ridership].' ~= "sum"), [use.tau].']);
use = use(o);
cfgs = [runs([runs.isBaseline]), use];
% Labels by tau and ridership rule; "I" stands for the isolated ranks
labels = ["I", "tau " + string([cfgs.tau])];
labels([false, [cfgs.ridership] == "largest"]) = "complete overlap, tau " + string([cfgs([cfgs.ridership] == "largest").tau]);

% Candidate gateways in the baseline: every interchange of every layer,
% with its isolated and connected rank percentiles; the N promoted most
cand = table();
for k = 1:K
    idx = B.net.stationIdx{k};
    isMulti = multi(idx);
    pI = local_pct(B.metrics.isolated(k).(f), B.cfg);
    pC = local_pct(B.metrics.connectedInLayer(k).(f), B.cfg);
    names = string(B.net.S{k}.Nodes.Name);
    t = table(repmat(k, nnz(isMulti), 1), find(isMulti), names(isMulti), pI(isMulti), pC(isMulti), ...
        VariableNames=["layer", "local", "station", "pI", "pC0"]);
    cand = [cand; t]; %#ok<AGROW>
end
cand.promotion = cand.pI - cand.pC0;
cand = sortrows(cand, "promotion", "descend");
cand = cand(1:min(opts.N, height(cand)), :);

% Ranks in each configuration (1 = first): the isolated rank in the
% baseline, then the connected rank in every run, each with its run's
% rounding (cfg.ranking.significantDigits, D20)
nG = height(cand);
nSys = arrayfun(@(k) numel(B.net.stationIdx{k}), cand.layer);
rI = nan(nG, 1);
Rk = nan(nG, numel(cfgs));
for g = 1:nG
    r = local_rank(B.metrics.isolated(cand.layer(g)).(f), B.cfg);
    rI(g) = r(cand.local(g));
end
for c = 1:numel(cfgs)
    Rc = cfgs(c).R;
    for g = 1:nG
        r = local_rank(Rc.metrics.connectedInLayer(cand.layer(g)).(f), Rc.cfg);
        Rk(g, c) = r(cand.local(g));
    end
end

% Colours and markers: the baseline in ink (dark grey), the summed-
% ridership runs on the upper 55% of the blue ramp by tau (darker =
% larger), the complete-overlap rule an orange diamond
st = necStyle();
nc = numel(cfgs);
isLargest = [cfgs.ridership] == "largest";
tauRamp = unique([cfgs(~isLargest & ~[cfgs.isBaseline]).tau]);
blues = inspectionColormap("sequential", 256);
cols = repmat(st.ink, nc, 1);
mk = repmat("o", 1, nc);
for c = 2:nc
    if isLargest(c)
        cols(c, :) = st.metricColors(2, :);
        mk(c) = "d";
    else
        t = 0.45 + 0.55 * (find(tauRamp == cfgs(c).tau) - 1) / max(1, numel(tauRamp) - 1);
        cols(c, :) = blues(round(1 + 255 * t), :);
    end
end
legendLabels = ["Connected, baseline (tau 0)", "Connected, " + labels(3:end)];

% One row per gateway, with a slot per run within the row
fig = figure("Name", "Gateway ranks", "Color", "w", "Units", "centimeters", ...
    "Position", [2 2 20, 4 + 1.15 * nG]);
ax = axes(fig); hold(ax, "on")
slot = -0.3 + 0.6 * (0:nc - 1) / max(1, nc - 1);   % slots within a row, baseline first (top)
y = (1:nG).';
% The last rank of each system, and a line from the baseline's
% connected rank to the isolated rank
hN = plot(ax, nSys, y, "|", "Color", st.grey, "MarkerSize", 9, "LineWidth", 1.2);
for g = 1:nG
    plot(ax, [Rk(g, 1), rI(g)], y(g) + slot([1 1]), "-", "Color", st.grey, "LineWidth", 1);
end
% Isolated ranks (open circles), then the connected ranks of each run
hI = plot(ax, rI, y + slot(1), "o", "LineStyle", "none", "MarkerEdgeColor", st.grey, ...
    "MarkerFaceColor", "w", "MarkerSize", 6, "LineWidth", 1.2);
h = gobjects(1, nc);
for c = 1:nc
    h(c) = plot(ax, Rk(:, c), y + slot(c), mk(c), "LineStyle", "none", "MarkerFaceColor", cols(c, :), ...
        "MarkerEdgeColor", "w", "MarkerSize", 6, "LineWidth", 0.5);
end
% Log rank axis with ticks up to the largest system; gateways top down
ticks = [1 2 5 10 20 50 100 200 500 1000];
set(ax, "XScale", "log", "XLim", [0.7, 1.3 * max(nSys)], "XTick", ticks(ticks <= 1.3 * max(nSys)), ...
    "YDir", "reverse", "YLim", [0.4, nG + 0.6], "YTick", y, ...
    "YTickLabel", cand.station + " " + char(8211) + " " + nm.layers.name(cand.layer), "TickLabelInterpreter", "none", ...
    "FontSize", 8, "Box", "off", "XGrid", "on", "XMinorGrid", "off", "XMinorTick", "off", ...
    "GridColor", [0.88 0.88 0.88], "GridAlpha", 1, "TickLength", [0 0])
xlabel(ax, "Rank in its system (1 = first; log scale)")
legend(ax, [hI, h, hN], ["Isolated rank", legendLabels, "Last rank (stations in the system)"], ...
    "Location", "southoutside", "NumColumns", 3, "Box", "off", "FontSize", 8, "Interpreter", "none")
title(ax, sprintf("%s: the %d interchanges the connected lens promotes most in the baseline", ...
    opts.Metric, nG), "FontWeight", "normal", "FontSize", 10)
% The candidates' table with the plotted ranks, one column per run
rk = array2table(Rk, VariableNames=matlab.lang.makeValidName("rank_" + labels(2:end)));
data = [cand, table(nSys, rI, VariableNames=["n", "rankI"]), rk];
out = struct("figure", fig, "data", data, "files", saveFigureFiles(fig, opts.Folder, opts.Name));
end


function p = local_pct(v, cfg)
%LOCAL_PCT  Rank percentile in the system, 0 = highest score.
%   p = LOCAL_PCT(v, cfg) maps the ranks r of local_rank(v, cfg), 1 to n,
%   to (r - 1)/(n - 1): a column over the stations of v, with mid-ranks
%   for ties after D20's rounding.
r = local_rank(v, cfg);
p = (r - 1) / max(1, numel(r) - 1);
end


function r = local_rank(v, cfg)
%LOCAL_RANK  Rank in the system, 1 = highest score, ties at mid-ranks.
%   r = LOCAL_RANK(v, cfg) rounds the scores v to
%   cfg.ranking.significantDigits significant digits (D20; not when
%   Inf) and ranks them with tiedrank, highest first: a column over the
%   stations of v, tied stations at the mean of their ranks.
d = cfg.ranking.significantDigits;
if isfinite(d)
    v = round(v, d, "significant");
end
r = tiedrank(-v(:));
end
