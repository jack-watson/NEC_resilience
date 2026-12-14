function out = inspectQuadrants(R, opts)
%INSPECTQUADRANTS  Corridor against local change for every case, by measure and phase (comment 6).
%
%   out = INSPECTQUADRANTS(R) draws the cases of the system-level table
%   (quadrantCounts.m, tracker row 29; R.compare.quadrants.exact.cases), one
%   point per system and metric, with the local change dS = score(S_C) -
%   score(S_I) across and the corridor change dG = score(G_C) - score(G_I)
%   up, coloured by scale, in one panel per performance measure (rows, the
%   measures of the cases in necNames order) and phase (columns): rho_r in
%   recovery, D_f in failure; in both a higher score is the better ranking.
%   Upper right: both improve; upper left: the corridor gains at a local
%   loss. The count of each quadrant at exact signs (epsilon = 0) is
%   printed in its corner; a case with a difference of exactly zero is in
%   none. Magnitudes are not comparable across the axes: each scope has its
%   own network and baseline. Inspection figure (D40) of tracker row 34.
%
%   out = INSPECTQUADRANTS(R, SignRobust=Q) adds decision D28 as amended on
%   9 Nov 2026 (tracker row 45): Q is signRobustQuadrants.m's result for
%   the run, and each corner also gives, in brackets, the count under its
%   sign test; the cases it sets to no change (a difference whose sign some
%   gravity model reverses) are ringed, and their number is at the bottom.
%
%   out = INSPECTQUADRANTS(R, Name=Value) sets
%     SignRobust  [[]] signRobustQuadrants.m's result for R (or a struct
%                 whose field cases holds its case table: measure, phase,
%                 system, metric, corridor, local, robustG, robustS)
%     Band        [0] a band e > 0 counts at the bottom of each panel the
%                 cases with |dG| <= e or |dS| <= e, as the plan's
%                 provisional band did before D28 was amended (no band is
%                 drawn), unless SignRobust is given
%     Folder      [""] folder of the files <Folder>/<Name>.fig and .png
%                 (saveFigureFiles.m); "" saves none
%     Name        ["Insp6c_quadrants"] file name without extension
%
% INPUT
%   R    a run state with the quadrant table of the comparison step
%        (R.compare.quadrants; cfg.reporting = "absoluteFirst")
%
% OUTPUT
%   out  struct: figure; data, the cases table, with robust (false where
%        D28's sign test sets an outcome to no change) when SignRobust is
%        given; files, the two saved paths or an empty string array
%
% See also QUADRANTCOUNTS, SIGNROBUSTQUADRANTS, TABLEQUADRANTCOUNTS,
%          INSPECTIONFIGURES.

arguments
    R (1,1) struct
    opts.SignRobust = []
    opts.Band (1,1) double = 0
    opts.Folder (1,1) string = ""
    opts.Name (1,1) string = "Insp6c_quadrants"
end

nm = necNames();
st = necStyle();
% The cases at epsilon = 0 and their measures, in necNames order
cases = R.compare.quadrants.exact.cases;
measures = intersect(nm.measures.name, unique(cases.measure), "stable").';
phases = ["recovery", "failure"];
scales = ["Urban", "Regional", "Intercity"];
% D28's sign test, case by case, when given: the rule's outcomes and
% whether the case keeps its exact signs
hasRule = ~isempty(opts.SignRobust);
if hasRule
    qc = opts.SignRobust.cases;
    for v = ["measure", "phase", "system", "metric", "corridor", "local"]
        qc.(v) = string(qc.(v));
    end
    key = @(T) string(T.measure) + "|" + string(T.phase) + "|" + string(T.system) + "|" + string(T.metric);
    [found, at] = ismember(key(cases), key(qc));
    if ~all(found)
        error("inspectQuadrants:signRobust", "The sign test lacks %d of the run's cases.", nnz(~found));
    end
    cases.robust = logical(qc.robustG(at)) & logical(qc.robustS(at));
    cases.corridorRule = qc.corridor(at);
    cases.localRule = qc.local(at);
end
% One panel per measure (rows) and phase (columns)
fig = figure("Name", "Quadrants", "Color", "w", "Units", "centimeters", ...
    "Position", [2 2 18, 6 * numel(measures) + 1.5]);
tl = tiledlayout(fig, numel(measures), 2, "TileSpacing", "compact", "Padding", "compact");
for i = 1:numel(measures)
    for p = 1:2
        c = cases(cases.measure == measures(i) & cases.phase == phases(p), :);
        ax = nexttile(tl);
        hold(ax, "on")
        % Square axes symmetric about 0, reaching at least twice the band
        lim = 1.08 * max([abs(c.dS); abs(c.dG); 2 * opts.Band; 0.01]);
        xline(ax, 0, "Color", st.ink); yline(ax, 0, "Color", st.ink);
        % The cases, coloured by scale; those the sign test sets to no change
        % ringed
        for s = 1:3
            r = c(c.scale == scales(s), :);
            scatter(ax, r.dS, r.dG, 14, st.scaleColors(s, :), "filled", "MarkerFaceAlpha", 0.65);
        end
        if hasRule && any(~c.robust)
            scatter(ax, c.dS(~c.robust), c.dG(~c.robust), 60, st.ink, "LineWidth", 1);
        end
        % Quadrant counts in the corners: upper right both improve, upper left
        % corridor gain at a local loss, lower right local gain at a corridor
        % loss, lower left both decline; under the sign test in brackets
        cnt = string([nnz(c.dG > 0 & c.dS > 0), nnz(c.dG > 0 & c.dS < 0), nnz(c.dG < 0 & c.dS > 0), ...
            nnz(c.dG < 0 & c.dS < 0)]);
        if hasRule
            g = c.corridorRule; l = c.localRule;
            cnt = cnt + " (" + string([nnz(g == "gain" & l == "gain"), nnz(g == "gain" & l == "loss"), ...
                nnz(g == "loss" & l == "gain"), nnz(g == "loss" & l == "loss")]) + ")";
        end
        text(ax, 0.97, 0.97, cnt(1), "Units", "normalized", "HorizontalAlignment", "right", "VerticalAlignment", "top", "FontSize", 9);
        text(ax, 0.03, 0.97, cnt(2), "Units", "normalized", "HorizontalAlignment", "left", "VerticalAlignment", "top", "FontSize", 9);
        text(ax, 0.97, 0.03, cnt(3), "Units", "normalized", "HorizontalAlignment", "right", "VerticalAlignment", "bottom", "FontSize", 9);
        text(ax, 0.03, 0.03, cnt(4), "Units", "normalized", "HorizontalAlignment", "left", "VerticalAlignment", "bottom", "FontSize", 9);
        % The cases the sign test sets to no change, or those within the band
        bottom = "";
        if hasRule
            bottom = sprintf("not sign-robust (ringed): %d", nnz(~c.robust));
        elseif opts.Band > 0
            bottom = sprintf("within %.3f on either axis: %d", opts.Band, ...
                nnz(abs(c.dG) <= opts.Band | abs(c.dS) <= opts.Band));
        end
        if bottom ~= ""
            text(ax, 0.5, 0.03, bottom, "Units", "normalized", "HorizontalAlignment", "center", ...
                "VerticalAlignment", "bottom", "FontSize", 8, "Color", st.ink);
        end
        set(ax, "XLim", [-lim lim], "YLim", [-lim lim], "FontSize", 8, "Box", "off", ...
            "XGrid", "on", "YGrid", "on", "GridColor", [0.9 0.9 0.9], "GridAlpha", 1)
        sym = "\rho_r"; if p == 2, sym = "D_f"; end
        title(ax, nm.measures.label(nm.measures.name == measures(i)) + ", " + phases(p) + " (" + sym + ")", ...
            "FontWeight", "normal", "FontSize", 9)
        if p == 1, ylabel(ax, "Corridor change dG"); end
        if i == numel(measures), xlabel(ax, "Local change dS"); end
    end
end
% One legend below the panels: the scales, and the ring of the sign test
hs = arrayfun(@(s) scatter(ax, nan, nan, 14, st.scaleColors(s, :), "filled"), 1:3);
labels = scales;
if hasRule
    hs(end + 1) = scatter(ax, nan, nan, 60, st.ink, "LineWidth", 1);
    labels(end + 1) = "Not sign-robust over the gravity models (D28)";
end
lg = legend(hs, labels, "Orientation", "horizontal", "FontSize", 9);
lg.Layout.Tile = "south"; lg.Box = "off";
head = "Corridor against local change per case; quadrant counts at exact signs";
if hasRule
    head = head + ", in brackets under D28's sign test";
elseif opts.Band > 0
    head = head + sprintf("; band %.3f", opts.Band);
end
title(tl, head, "FontSize", 10)
out = struct("figure", fig, "data", cases, "files", saveFigureFiles(fig, opts.Folder, opts.Name));
end
