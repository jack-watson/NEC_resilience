function out = inspectDomirankVariant(C, opts)
%INSPECTDOMIRANKVARIANT  DomiRank with weighted against binary adjacency: rankings, lens agreement and score differences (comment 7).
%
%   out = INSPECTDOMIRANKVARIANT(C) draws the DomiRank sensitivity run of
%   tracker row 50 (cfg.domirank.adjacency = "weighted"; binary is the Rev2
%   specification, decision D22) against the baseline, from
%   compareConfigurations.m's result C for the two runs:
%     a  each system's Spearman correlation of the variant's DomiRank
%        ranking with the baseline's, connected (filled) and isolated
%        (open), systems in Table 1's order
%     b  each system's agreement of its isolated and connected DomiRank
%        rankings (Spearman): the baseline (grey) and the variant (blue)
%     c  DomiRank's corridor change dG = score(G_C) - score(G_I) of every
%        case (system, measure and phase) in the variant against the
%        baseline, coloured by measure, filled in recovery (rho_r) and open
%        in failure (D_f); a case whose sign changes is ringed
%     d  the local change dS = score(S_C) - score(S_I) likewise
%   The other five metrics' orders do not depend on DomiRank's adjacency,
%   so the variant changes only DomiRank's cases. Inspection figure (D40)
%   of tracker row 50.
%
%   out = INSPECTDOMIRANKVARIANT(C, Name=Value) sets
%     Metric  ["DomiRank"] the metric of the variant (necNames abbreviation)
%     Folder  [""] folder of the files <Folder>/<Name>.fig and .png
%             (saveFigureFiles.m); "" saves none
%     Name    ["Insp7a_domirankVariant"] file name without extension
%
% INPUT
%   C  compareConfigurations.m's result for the baseline and the variant
%      (or the same tables read from DomiRank_rankings.csv and
%      _scores.csv): rankings (id, isBaseline, system, metric, spearmanC0,
%      spearmanI0, spearmanIC) and scores (id, isBaseline, measure, phase,
%      system, metric, dG, dS, dG0, dS0)
%
% OUTPUT
%   out  struct: figure; data, a struct with rankings (one row per system:
%        spearmanC0, spearmanI0, spearmanIC under both adjacencies) and
%        cases (one row per system, measure and phase: dG, dS under both,
%        with flipG and flipS where the sign changes); files, the two saved
%        paths or an empty string array
%
% See also COMPARECONFIGURATIONS, DOMIRANKSTATION, TABLEDOMIRANK.

arguments
    C (1,1) struct
    opts.Metric (1,1) string = "DomiRank"
    opts.Folder (1,1) string = ""
    opts.Name (1,1) string = "Insp7a_domirankVariant"
end

nm = necNames();
st = necStyle();
rk = C.rankings(string(C.rankings.metric) == opts.Metric, :);
rk.system = string(rk.system);
rk.isBaseline = logical(rk.isBaseline);
sc = C.scores(string(C.scores.metric) == opts.Metric & ~logical(C.scores.isBaseline), :);
for v = ["measure", "phase", "system"]
    sc.(v) = string(sc.(v));
end
% Systems in Table 1's order, the first at the top
sysOrder = nm.layers.name(nm.order.table1);
sysOrder = sysOrder(ismember(sysOrder, rk.system));
nSys = numel(sysOrder);
yPos = (nSys:-1:1).';
rkVariant = rk(~rk.isBaseline, :);
rkBase = rk(rk.isBaseline, :);
[~, iv] = ismember(sysOrder, rkVariant.system);
[~, ib] = ismember(sysOrder, rkBase.system);
ranks = table(sysOrder, rkVariant.spearmanC0(iv), rkVariant.spearmanI0(iv), rkBase.spearmanIC(ib), ...
    rkVariant.spearmanIC(iv), ...
    VariableNames=["system", "spearmanC0", "spearmanI0", "spearmanIC_baseline", "spearmanIC_variant"]);

fig = figure("Name", "DomiRank adjacency", "Color", "w", "Units", "centimeters", "Position", [2 2 26 17]);
tl = tiledlayout(fig, 2, 2, "TileSpacing", "compact", "Padding", "compact");

% a  The variant's rankings against the baseline's
ax = nexttile(tl);
hold(ax, "on")
h1 = plot(ax, ranks.spearmanC0, yPos, "o", "Color", st.groupColors(1, :), "MarkerFaceColor", st.groupColors(1, :), ...
    "MarkerSize", 6);
h2 = plot(ax, ranks.spearmanI0, yPos, "o", "Color", st.groupColors(2, :), "MarkerFaceColor", "w", ...
    "MarkerSize", 6, "LineWidth", 1.2);
local_sysAxes(ax, sysOrder);
xlim(ax, [min([0.3; ranks.spearmanI0; ranks.spearmanC0]) - 0.05, 1.02])
xlabel(ax, "Spearman, weighted with binary")
legend(ax, [h1 h2], ["Connected ranking", "Isolated ranking"], "Location", "southwest", "Box", "off", "FontSize", 7)
title(ax, "a  " + opts.Metric + " ranking: weighted against binary adjacency", "FontWeight", "normal", "FontSize", 9)

% b  Agreement of the two lenses under each adjacency
ax = nexttile(tl);
hold(ax, "on")
for k = 1:nSys
    plot(ax, [ranks.spearmanIC_baseline(k), ranks.spearmanIC_variant(k)], yPos(k) * [1 1], "-", ...
        "Color", [0.75 0.75 0.75], "LineWidth", 1.5);
end
h1 = plot(ax, ranks.spearmanIC_baseline, yPos, "o", "Color", st.grey, "MarkerFaceColor", st.grey, "MarkerSize", 6);
h2 = plot(ax, ranks.spearmanIC_variant, yPos, "o", "Color", st.groupColors(1, :), ...
    "MarkerFaceColor", st.groupColors(1, :), "MarkerSize", 6);
xline(ax, 0, "Color", st.ink);
local_sysAxes(ax, sysOrder);
xlabel(ax, "Spearman, isolated with connected ranking")
legend(ax, [h1 h2], ["Binary (baseline)", "Weighted"], "Location", "southoutside", "Orientation", "horizontal", ...
    "Box", "off", "FontSize", 7)
title(ax, "b  " + opts.Metric + ": agreement of the two lenses", "FontWeight", "normal", "FontSize", 9)

% c, d  The variant's differences against the baseline's, every case
measures = intersect(nm.measures.name, unique(sc.measure), "stable").';
phases = ["recovery", "failure"];
diffs = ["dG", "dS"];
names = ["c  Corridor change dG", "d  Local change dS"];
cases = sc(:, ["system", "measure", "phase", "dG", "dG0", "dS", "dS0"]);
cases.flipG = sign(cases.dG) ~= sign(cases.dG0);
cases.flipS = sign(cases.dS) ~= sign(cases.dS0);
for d = 1:2
    ax = nexttile(tl);
    hold(ax, "on")
    v0 = cases.(diffs(d) + "0");
    v1 = cases.(diffs(d));
    lim = 1.08 * max(abs([v0; v1; 0.01]));
    plot(ax, [-lim lim], [-lim lim], "-", "Color", [0.8 0.8 0.8]);
    xline(ax, 0, "Color", st.ink);
    yline(ax, 0, "Color", st.ink);
    hm = gobjects(numel(measures), 1);
    for i = 1:numel(measures)
        for p = 1:2
            k = cases.measure == measures(i) & cases.phase == phases(p);
            face = st.measureColors(i, :);
            if p == 2
                face = [1 1 1];
            end
            hp = scatter(ax, v0(k), v1(k), 22, "MarkerEdgeColor", st.measureColors(i, :), ...
                "MarkerFaceColor", face, "LineWidth", 1);
            if p == 1
                hm(i) = hp;
            end
        end
    end
    fl = cases.("flip" + extractAfter(diffs(d), 1));
    if any(fl)
        scatter(ax, v0(fl), v1(fl), 80, st.ink, "LineWidth", 1);
    end
    text(ax, 0.03, 0.97, sprintf("sign changes: %d of %d", nnz(fl), numel(fl)), "Units", "normalized", ...
        "VerticalAlignment", "top", "FontSize", 8, "Color", st.ink);
    set(ax, "XLim", [-lim lim], "YLim", [-lim lim], "FontSize", 8, "Box", "off", "XGrid", "on", "YGrid", "on", ...
        "GridColor", [0.9 0.9 0.9], "GridAlpha", 1)
    xlabel(ax, "Binary adjacency (baseline)")
    ylabel(ax, "Weighted adjacency")
    if d == 1
        legend(ax, hm, nm.measures.label(ismember(nm.measures.name, measures)), ...
            "Location", "southeast", "Box", "off", "FontSize", 7)
    end
    title(ax, names(d) + " of " + opts.Metric + "'s cases (open: failure)", "FontWeight", "normal", "FontSize", 9)
end
data = struct("rankings", ranks, "cases", cases);
out = struct("figure", fig, "data", data, "files", saveFigureFiles(fig, opts.Folder, opts.Name));
end


function local_sysAxes(ax, sysOrder)
%LOCAL_SYSAXES  One row per system, the first of sysOrder at the top.
n = numel(sysOrder);
set(ax, "YTick", 1:n, "YTickLabel", flip(sysOrder), "YLim", [0.4 n + 0.6], "FontSize", 8, "Box", "off", ...
    "XGrid", "on", "GridColor", [0.88 0.88 0.88], "GridAlpha", 1)
end
