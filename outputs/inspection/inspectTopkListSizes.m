function out = inspectTopkListSizes(R, opts)
%INSPECTTOPKLISTSIZES  Chance-corrected agreement kappa of the two lenses' top-k lists, by system, list and metric (comment 5).
%
%   out = INSPECTTOPKLISTSIZES(R) draws, for each of the six metrics, a
%   heatmap of kappa = (O - k/N)/(1 - k/N), the overlap of the isolated
%   and connected top-k lists corrected for chance (topkDiagnostics.m;
%   R.compare.topk.T), with systems in rows (Table 1 order) and the lists
%   in columns: fixed k = 5, 10, 20 and proportional p = 5, 10, 20% (k =
%   max(3, ceil(p N))), the lists of the rev2 preset (cfg.topk, D26).
%   Blank cells are lists with k >= N, or lists the run does not have.
%   kappa is the run's reported statistic (R.compare.topk.reported.T(2),
%   named in the title): kappaTie, tie-aware, under random tie-breaking
%   (D19); kappa, ties in node order, otherwise. It is 1 for identical
%   lists, 0 at chance and negative below it; the diverging colour scale
%   runs from -1 to 1. Tracker rows 3, 21 and 23; inspection figure (D40)
%   of tracker row 34.
%
%   out = INSPECTTOPKLISTSIZES(R, Name=Value) sets
%     Folder  [""] folder of the files <Folder>/<Name>.fig and .png
%             (saveFigureFiles.m); "" saves none
%     Name    ["Insp5a_topkListSizes"] file name without extension
%
% INPUT
%   R    a run state: R.compare.topk (T and reported; compareLenses.m)
%
% OUTPUT
%   out  struct: figure; data, one table per metric under its necNames
%        short name (dc, cc, ed, bc, rwbc, dmrk), systems by lists; files,
%        the two saved paths or an empty string array
%
% See also TOPKDIAGNOSTICS, FIGUREOVERLAPCHANCE, INSPECTIONFIGURES.

arguments
    R (1,1) struct
    opts.Folder (1,1) string = ""
    opts.Name (1,1) string = "Insp5a_topkListSizes"
end

nm = necNames();
% The top-k table and the column of the run's reported kappa (D19)
T = R.compare.topk.T;
kap = R.compare.topk.reported.T(2);
% Systems in Table 1 order
o = nm.order.table1;
sys = nm.layers.name(o);
% The six lists: type and parameter (k, or the share p), and labels
lists = [repmat("fixed", 1, 3), repmat("proportional", 1, 3); 5, 10, 20, 0.05, 0.10, 0.20];
labels = ["k=5", "k=10", "k=20", "p=5%", "p=10%", "p=20%"];
fig = figure("Name", "Top-k kappa by list", "Color", "w", "Units", "centimeters", "Position", [2 2 27 17]);
tl = tiledlayout(fig, 2, 3, "TileSpacing", "compact", "Padding", "compact");
data = struct();
for j = 1:height(nm.metrics)
    % kappa of the metric, systems by lists; NaN (blank) where the run has
    % no such list
    t = T(T.metric == nm.metrics.abbrev(j), :);
    Kmat = nan(numel(sys), 6);
    for c = 1:6
        sel = t.listType == lists(1, c) & abs(t.listParam - str2double(lists(2, c))) < 1e-12;
        tc = t(sel, :);
        [tf, loc] = ismember(sys, tc.system);
        Kmat(tf, c) = tc.(kap)(loc(tf));
    end
    nexttile(tl, j);
    h = heatmap(labels, sys, Kmat, "Colormap", inspectionColormap("diverging"), ...
        "ColorLimits", [-1 1], "CellLabelFormat", "%.2f", "MissingDataColor", [1 1 1], ...
        "MissingDataLabel", "", "FontSize", 8, "Title", nm.metrics.abbrev(j), "GridVisible", "off");
    % System names on the first heatmap of each row, colour bars on the last
    if mod(j - 1, 3) ~= 0
        h.YDisplayLabels = repmat({''}, numel(sys), 1);
    end
    h.ColorbarVisible = j == 3 || j == 6;
    data.(nm.metrics.short(j)) = array2table(Kmat, RowNames=sys, VariableNames=labels);
end
title(tl, "Chance-corrected top-k agreement \kappa of the isolated and connected lists (" + kap + ")", ...
    "FontSize", 11)
out = struct("figure", fig, "data", data, "files", saveFigureFiles(fig, opts.Folder, opts.Name));
end
