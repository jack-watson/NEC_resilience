function out = inspectTopkAgreement(R, opts)
%INSPECTTOPKAGREEMENT  Size-free agreement, ties and their effect on lists and scores, by system and metric (comment 5).
%
%   out = INSPECTTOPKAGREEMENT(R) draws six heatmaps with systems in rows
%   (Table 1 order) and the six metrics in columns:
%     a  Spearman correlation of the isolated and connected rankings, the
%        run's reported column (R.compare.topk.reported.F(1): spearmanTie,
%        ties at mid-ranks, under random tie-breaking, D19; the title says
%        tie-aware)
%     b  chance-corrected rank-biased overlap, persistence 0.9 (rboCC_p90)
%     c  share of tied stations, the larger of the two lenses
%        (max(nTiedI, nTiedC)/N, after D20's rounding)
%     d  positional minus tie-aware top-10 overlap (overlap - overlapTie):
%        what node-order tie breaking added to the agreement (D19)
%     e  standard deviation over the permutations of corridor rho_r of the
%        connected order (G_C), for one measure (default efficiency;
%        resilienceScores.m, R.scores.<measure>.spread.sd)
%     f  the same for corridor D_f
%   a, b and d use the diverging colours (a and b from -1 to 1, d
%   symmetric about 0), c, e and f the sequential ones from 0. The spread
%   of e and f exists only in a run with more than one permutation (random
%   tie-breaking; the rev2 preset). Tracker rows 3, 21, 23 and 30;
%   inspection figure (D40) of tracker row 34.
%
%   out = INSPECTTOPKAGREEMENT(R, Name=Value) sets
%     Measure  ["efficiency"] the performance measure of e and f
%     Folder   [""] folder of the files <Folder>/<Name>.fig and .png
%              (saveFigureFiles.m); "" saves none
%     Name     ["Insp5b_topkAgreement"] file name without extension
%
% INPUT
%   R    a run state: R.compare.topk (F, T, reported) and R.scores
%        (<Measure>.spread.sd, permutations)
%
% OUTPUT
%   out  struct: figure; data, the six matrices (systems by metrics)
%        spearman, rboCC_p90, tiedShare, overlapGap10, sdRhoR_GC and
%        sdDf_GC, with systems, metrics and permutations (P); files, the
%        two saved paths or an empty string array
%
% See also TOPKDIAGNOSTICS, RESILIENCESCORES, INSPECTIONFIGURES.

arguments
    R (1,1) struct
    opts.Measure (1,1) string = "efficiency"
    opts.Folder (1,1) string = ""
    opts.Name (1,1) string = "Insp5b_topkAgreement"
end

% Systems in Table 1 order and the six metrics
nm = necNames();
o = nm.order.table1;
sys = nm.layers.name(o);
met = nm.metrics.abbrev.';
K = numel(sys);
% The full-ranking table F and the fixed top-10 lists of the top-k table
F = R.compare.topk.F;
T = R.compare.topk.T;
T10 = T(T.listType == "fixed" & T.k == 10, :);
grab = @(tab, var) local_matrix(tab, var, sys, met);
% a and b: the reported Spearman column and the chance-corrected RBO
sp = grab(F, R.compare.topk.reported.F(1));
rbo = grab(F, "rboCC_p90");
% c: the share of tied stations in the lens with more ties
Ft = F;
Ft.tiedShare = max(F.nTiedI, F.nTiedC) ./ F.N;
tied = grab(Ft, "tiedShare");
% d: positional minus tie-aware top-10 overlap
T10.gap = T10.overlap - T10.overlapTie;
gap = grab(T10, "gap");
% e and f: the SD over the permutations of the corridor scores of the
% connected order (dim 2 = 1, G_C), recovery and failure (dim 4)
sdv = R.scores.(opts.Measure).spread.sd;     % K x 4 x 6 x 2, layers in canonical order
sdR = squeeze(sdv(o, 1, :, 1));
sdF = squeeze(sdv(o, 1, :, 2));
P = R.scores.permutations;

fig = figure("Name", "Agreement and ties", "Color", "w", "Units", "centimeters", "Position", [2 2 28 18]);
tl = tiledlayout(fig, 2, 3, "TileSpacing", "compact", "Padding", "compact");
% Each panel: matrix, title, colormap, colour limits and cell format
specs = { ...
    sp, "a  Spearman, isolated vs connected (tie-aware)", "diverging", [-1 1], "%.2f"; ...
    rbo, "b  RBO, chance-corrected, p = 0.9", "diverging", [-1 1], "%.2f"; ...
    tied, "c  Share of tied stations (larger lens)", "sequential", [0 1], "%.2f"; ...
    gap, "d  Top-10 overlap: positional minus tie-aware", "diverging", [-1 1] * max(0.05, max(abs(gap(:)))), "%.2f"; ...
    sdR, sprintf("e  SD of corridor \\rho_r (C) over %d permutations", P), "sequential", [0, max(1e-6, max(sdR(:)))], "%.3f"; ...
    sdF, sprintf("f  SD of corridor D_f (C) over %d permutations", P), "sequential", [0, max(1e-6, max(sdF(:)))], "%.3f"};
for q = 1:size(specs, 1)
    nexttile(tl, q);
    h = heatmap(met, sys, specs{q, 1}, "Colormap", inspectionColormap(specs{q, 3}), ...
        "ColorLimits", specs{q, 4}, "CellLabelFormat", specs{q, 5}, "FontSize", 8, ...
        "Title", specs{q, 2}, "GridVisible", "off", "MissingDataColor", [1 1 1], "MissingDataLabel", "");
    % System names on the first heatmap of each row
    if mod(q - 1, 3) ~= 0
        h.YDisplayLabels = repmat({''}, K, 1);
    end
end
data = struct("spearman", sp, "rboCC_p90", rbo, "tiedShare", tied, "overlapGap10", gap, ...
    "sdRhoR_GC", sdR, "sdDf_GC", sdF, "systems", sys, "metrics", met, "permutations", P);
out = struct("figure", fig, "data", data, "files", saveFigureFiles(fig, opts.Folder, opts.Name));
end


function X = local_matrix(tab, var, sys, met)
%LOCAL_MATRIX  One column of a top-k table as a systems-by-metrics matrix.
%   X = LOCAL_MATRIX(tab, var, sys, met) takes the variable var of the
%   table tab (with system and metric columns) for every system in sys
%   (rows) and metric abbreviation in met (columns), NaN where tab has no
%   row.
X = nan(numel(sys), numel(met));
for j = 1:numel(met)
    t = tab(tab.metric == met(j), :);
    [tf, loc] = ismember(sys, t.system);
    X(tf, j) = t.(var)(loc(tf));
end
end
