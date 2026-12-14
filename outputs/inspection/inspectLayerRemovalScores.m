function out = inspectLayerRemovalScores(C, B, opts)
%INSPECTLAYERREMOVALSCORES  Change of the corridor scores from whole-station to layer-only removal, by system (comment 4).
%
%   out = INSPECTLAYERREMOVALSCORES(C, B) draws, from
%   compareConfigurations.m's C, for each system (Table 1 order, with its
%   number of interchanges from the baseline run B) the corridor score
%   under layer-only removal minus that under whole-station removal at the
%   same tau, mean over the metrics of the two runs (the six in a full
%   run): rho_r in recovery (left) and D_f in failure (right), for the
%   connected (filled) and isolated (hollow) orders, at each tau with both
%   runs (one colour per tau, four colours). Local scores cannot change:
%   S^k holds only the layer. Systems without interchanges cannot change
%   either. The connected order's corridor gain over the isolated order
%   narrows where the connected marker moves less than the isolated one.
%   Inspection figure (D40) of tracker row 34.
%
%   The runs at a tau are those of C.runs with summed ridership and each
%   removal mode, one of each: the set should vary only tau, the ridership
%   rule and the removal mode.
%
%   out = INSPECTLAYERREMOVALSCORES(C, B, Name=Value) sets
%     Measure  ["efficiency"] the performance measure of the scores
%     Folder   [""] folder of the files <Folder>/<Name>.fig and .png
%              (saveFigureFiles.m); "" saves none
%     Name     ["Insp4b_layerRemovalScores"] file name without extension
%
% INPUT
%   C  compareConfigurations.m's result for a run set: runs (id, tau,
%      ridership, removal) and scores (id, measure, phase, system, G_C,
%      G_I)
%   B  the baseline's run state, for the interchanges (net.member,
%      net.stationIdx)
%
% OUTPUT
%   out  struct: figure; data, one row per phase, tau and system: phase,
%        tau, system, interchanges, dConnected and dIsolated (layer only
%        minus whole station); files, the two saved paths or an empty
%        string array
%
%   Errors: inspectLayerRemovalScores:runs when no tau has both a
%   whole-station and a layer-only run with summed ridership.
%
% See also COMPARECONFIGURATIONS, INSPECTLAYERREMOVALCURVES,
%          INSPECTIONFIGURES.

arguments
    C (1,1) struct
    B (1,1) struct
    opts.Measure (1,1) string = "efficiency"
    opts.Folder (1,1) string = ""
    opts.Name (1,1) string = "Insp4b_layerRemovalScores"
end

nm = necNames();
st = necStyle();
% Systems in Table 1 order with their interchanges in the baseline
o = nm.order.table1;
sys = nm.layers.name(o);
multi = sum(B.net.member, 2) > 1;
nInter = cellfun(@(idx) nnz(multi(idx)), B.net.stationIdx(o));
% The taus with both a layer-only and a whole-station run, each with
% summed ridership
runs = C.runs;
layerRuns = runs(runs.removal == "layer" & runs.ridership == "sum", :);
taus = intersect(layerRuns.tau, runs.tau(runs.removal == "station" & runs.ridership == "sum")).';
if isempty(taus)
    error("inspectLayerRemovalScores:runs", "The set needs whole-station and layer-only runs at a common tau.");
end
% The scores of the measure, and one colour per tau (four)
sc = C.scores(C.scores.measure == opts.Measure, :);
fig = figure("Name", "Layer-only score changes", "Color", "w", "Units", "centimeters", "Position", [2 2 24 13]);
tl = tiledlayout(fig, 1, 2, "TileSpacing", "compact", "Padding", "compact");
phases = ["recovery", "failure"];
cols = [st.groupColors(1, :); st.groupColors(2, :); st.metricColors(3, :); st.metricColors(6, :)];
data = table();
for p = 1:2
    ax = nexttile(tl); hold(ax, "on")
    h = gobjects(0);
    hl = strings(0);
    for t = 1:numel(taus)
        % The two runs at this tau; each system's corridor scores averaged over
        % the metrics, then layer only minus whole station
        idS = runs.id(runs.tau == taus(t) & runs.removal == "station" & runs.ridership == "sum");
        idL = layerRuns.id(layerRuns.tau == taus(t));
        mS = groupsummary(sc(sc.id == idS & sc.phase == phases(p), :), "system", "mean", ["G_C", "G_I"]);
        mL = groupsummary(sc(sc.id == idL & sc.phase == phases(p), :), "system", "mean", ["G_C", "G_I"]);
        [~, a] = ismember(sys, mS.system); [~, b] = ismember(sys, mL.system);
        dC = mL.mean_G_C(b) - mS.mean_G_C(a);
        dI = mL.mean_G_I(b) - mS.mean_G_I(a);
        % One row of markers per system, offset by tau
        y = (1:numel(sys)).' + (t - (numel(taus) + 1) / 2) * 0.22;
        h(end + 1) = plot(ax, dC, y, "o", "Color", cols(t, :), "MarkerFaceColor", cols(t, :), "MarkerSize", 5); %#ok<AGROW>
        h(end + 1) = plot(ax, dI, y, "o", "Color", cols(t, :), "MarkerFaceColor", "w", "MarkerSize", 5); %#ok<AGROW>
        hl = [hl, "Connected, tau " + taus(t), "Isolated, tau " + taus(t)]; %#ok<AGROW>
        data = [data; table(repmat(phases(p), numel(sys), 1), repmat(taus(t), numel(sys), 1), sys, nInter, dC, dI, ...
            VariableNames=["phase", "tau", "system", "interchanges", "dConnected", "dIsolated"])]; %#ok<AGROW>
    end
    xline(ax, 0, "Color", st.ink);
    set(ax, "YDir", "reverse", "YTick", 1:numel(sys), "YLim", [0.4, numel(sys) + 0.6], "FontSize", 8, ...
        "Box", "off", "XGrid", "on", "GridColor", [0.88 0.88 0.88], "GridAlpha", 1)
    % System names with their interchanges on the left panel only
    if p == 1
        ax.YTickLabel = sys + " (" + nInter + ")";
        xlabel(ax, "Corridor \rho_r, layer only minus whole station")
    else
        ax.YTickLabel = [];
        xlabel(ax, "Corridor D_f, layer only minus whole station")
    end
    title(ax, upper(extractBefore(phases(p), 2)) + extractAfter(phases(p), 1) + " (mean of six metrics)", ...
        "FontWeight", "normal", "FontSize", 10)
end
% One legend below the panels
lg = legend(h, hl, "Orientation", "horizontal", "FontSize", 8);
lg.Layout.Tile = "south"; lg.Box = "off";
title(tl, "Layer-only against whole-station removal; interchanges per system in brackets", "FontSize", 10)
out = struct("figure", fig, "data", data, "files", saveFigureFiles(fig, opts.Folder, opts.Name));
end
