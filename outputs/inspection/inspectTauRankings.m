function out = inspectTauRankings(C, opts)
%INSPECTTAURANKINGS  How far transfer penalties and the ridership bound move each system's connected ranking (comment 3).
%
%   out = INSPECTTAURANKINGS(C) draws, from compareConfigurations.m's C,
%   heatmaps with systems in rows (Table 1 order) and configurations in
%   columns, for the four metrics whose connected scores depend on path
%   costs or demand (closeness, efficiency loss, betweenness, RWBC):
%     top     Spearman correlation of the connected ranking with the
%             baseline's (C.rankings.spearmanC0, the run's reported
%             statistic: tie-aware under random tie-breaking, D19)
%     bottom  overlap of the connected top-K list with the baseline's
%             (C.rankings.overlapC0, K = C.K, 10 by default, which the
%             titles assume; ties in node order in both runs)
%   Darker cells moved more. The Spearman colour scale starts at 0.5, or
%   lower if a value shown is lower; the overlap's at 0. Degree and
%   DomiRank are computed on the merged station graph, which does not
%   depend on tau, and do not use demand, so their connected rankings
%   equal the baseline's: checked here on the runs shown (Spearman and
%   overlap within 1e-12 of 1), with the result in the title and in
%   out.data. Inspection figure (D40) of tracker row 34.
%
%   The columns are the runs of C.runs other than the baseline with
%   whole-station removal: summed ridership by tau, then the other
%   ridership rule (complete overlap, D17) in set order, labelled "tau t"
%   or "overlap, tau t". Rankings do not depend on the removal mode, so
%   layer-only runs are left out. The labels name tau and the ridership
%   rule only, so the set should vary only those and the removal mode.
%
%   out = INSPECTTAURANKINGS(C, Name=Value) sets
%     Folder  [""] folder of the files <Folder>/<Name>.fig and .png
%             (saveFigureFiles.m); "" saves none
%     Name    ["Insp3a_tauRankings"] file name without extension
%
% INPUT
%   C    compareConfigurations.m's result for a run set (runSet.m): runs
%        (id, tau, ridership, removal, isBaseline) and rankings (id,
%        system, metric, spearmanC0, overlapC0)
%
% OUTPUT
%   out  struct: figure; data, one table per statistic and metric
%        (spearmanC0_<metric>, overlapC0_<metric>; systems by runs) and
%        degreeDomirankInvariant (logical); files, the two saved paths or
%        an empty string array
%
%   Errors: inspectTauRankings:runs when the set has no whole-station run
%   besides the baseline.
%
% See also COMPARECONFIGURATIONS, FIGURETRANSFERREMOVAL, INSPECTIONFIGURES.

arguments
    C (1,1) struct
    opts.Folder (1,1) string = ""
    opts.Name (1,1) string = "Insp3a_tauRankings"
end

% Systems in Table 1 order; the whole-station runs other than the
% baseline, summed ridership by tau first, then the complete-overlap runs
nm = necNames();
o = nm.order.table1;
sys = nm.layers.name(o);
runs = C.runs(~C.runs.isBaseline & C.runs.removal == "station", :);
runs = [sortrows(runs(runs.ridership == "sum", :), "tau"); runs(runs.ridership ~= "sum", :)];
if isempty(runs)
    error("inspectTauRankings:runs", "The set has no whole-station run besides the baseline.");
end
% Column labels from tau and the ridership rule
labels = local_short(runs);
% The four metrics shown; Degree and DomiRank checked for identical
% rankings in every run shown (Spearman and overlap within 1e-12 of 1)
met = ["Closeness", "Efficiency", "Betweenness", "RWBC"];
rk = C.rankings;
inv = rk(ismember(rk.metric, ["Degree", "DomiRank"]) & ismember(rk.id, runs.id), :);
invariant = all(abs(inv.spearmanC0 - 1) < 1e-12) && all(abs(inv.overlapC0 - 1) < 1e-12);
% One heatmap per statistic (rows of tiles) and metric (columns)
fig = figure("Name", "Connected rankings across configurations", "Color", "w", "Units", "centimeters", ...
    "Position", [2 2 30 17]);
tl = tiledlayout(fig, 2, numel(met), "TileSpacing", "compact", "Padding", "compact");
vars = ["spearmanC0", "overlapC0"];
rowTitle = ["Spearman with baseline", "Top-10 overlap with baseline"];
data = struct();
% Lower colour limit of the Spearman heatmaps: 0.5, or the lowest value
% shown
lo = min(0.5, min(rk.spearmanC0(ismember(rk.id, runs.id) & ismember(rk.metric, met))));
for v = 1:2
    for j = 1:numel(met)
        % Systems by runs, NaN where a run has no row for the system
        X = nan(numel(sys), height(runs));
        for c = 1:height(runs)
            t = rk(rk.id == runs.id(c) & rk.metric == met(j), :);
            [tf, loc] = ismember(sys, t.system);
            X(tf, c) = t.(vars(v))(loc(tf));
        end
        % Colour limits; the reversed sequential map makes low values dark
        cl = [lo 1];
        if v == 2, cl = [0 1]; end
        nexttile(tl, (v - 1) * numel(met) + j);
        h = heatmap(labels, sys, X, "Colormap", flipud(inspectionColormap("sequential")), ...
            "ColorLimits", cl, "CellLabelFormat", "%.2f", "FontSize", 8, "GridVisible", "off", ...
            "Title", met(j) + ": " + rowTitle(v));
        % System names on the first heatmap of each row, the colour bar on the
        % last
        if j > 1, h.YDisplayLabels = repmat({''}, numel(sys), 1); end
        h.ColorbarVisible = j == numel(met);
        data.(vars(v) + "_" + met(j)) = array2table(X, RowNames=sys, VariableNames=labels);
    end
end
% The invariance check of Degree and DomiRank in the title and in data
yn = ["not ", ""];
title(tl, "Connected rankings against the baseline (tau 0, summed ridership); degree and DomiRank " + ...
    yn(1 + invariant) + "identical in every configuration", "FontSize", 10)
data.degreeDomirankInvariant = invariant;
out = struct("figure", fig, "data", data, "files", saveFigureFiles(fig, opts.Folder, opts.Name));
end


function s = local_short(runs)
%LOCAL_SHORT  Column labels from tau and the ridership rule.
%   s = LOCAL_SHORT(runs) takes rows of C.runs (tau, ridership) and
%   returns one label per run, a string column: "tau t", or
%   "overlap, tau t" for a run with ridership "largest".
s = "tau " + string(runs.tau);
s(runs.ridership == "largest") = "overlap, tau " + string(runs.tau(runs.ridership == "largest"));
end
