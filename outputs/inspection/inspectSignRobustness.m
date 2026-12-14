function out = inspectSignRobustness(C, Q, opts)
%INSPECTSIGNROBUSTNESS  RWBC's corridor and local changes over the gravity models, and decision D28's sign test (comment 6).
%
%   out = INSPECTSIGNROBUSTNESS(C, Q) draws, for one metric that the
%   gravity runs hold (RWBC by default), each system's corridor change
%   dG = score(G_C) - score(G_I) against its local change dS = score(S_C) -
%   score(S_I) in the baseline, a dot coloured by scale, with a line in
%   each direction from the lowest to the highest value over the gravity
%   models (the baseline's model and the others of C), one panel per
%   performance measure (rows) and phase (columns): rho_r in recovery, D_f
%   in failure. Under decision D28 as amended (signRobustQuadrants.m,
%   tracker row 45) a difference counts as a gain or a loss only if every
%   model gives it the same sign: a case whose dG or dS is not sign-robust
%   is ringed and named. Each corner gives its quadrant's count under the
%   rule, and the bottom line the cases the rule sets to no change.
%   Inspection figure (D40) of tracker row 45.
%
%   out = INSPECTSIGNROBUSTNESS(C, Q, Name=Value) sets
%     Metric  ["RWBC"] a metric the gravity runs hold (necNames
%             abbreviation)
%     Folder  [""] folder of the files <Folder>/<Name>.fig and .png
%             (saveFigureFiles.m); "" saves none
%     Name    ["Insp6d_signRobustness"] file name without extension
%
% INPUT
%   C  compareConfigurations.m's result for the baseline and the gravity
%      runs (or its scores table read from Gravity_scores.csv): scores
%      (id, isBaseline, measure, phase, system, scale, metric, dG, dS)
%   Q  signRobustQuadrants.m's result (or its cases table read from
%      Quadrants_signRobust_cases.csv): cases (measure, phase, system,
%      metric, corridor and local under the rule, robustG, robustS)
%
% OUTPUT
%   out  struct: figure; data, one row per case drawn (measure, phase,
%        system, scale, dG and dS in the baseline with their lowest and
%        highest values over the models, robustG, robustS, corridor and
%        local under the rule); files, the two saved paths or an empty
%        string array
%
% See also SIGNROBUSTQUADRANTS, INSPECTGRAVITYMODELS, INSPECTQUADRANTS.

arguments
    C (1,1) struct
    Q (1,1) struct
    opts.Metric (1,1) string = "RWBC"
    opts.Folder (1,1) string = ""
    opts.Name (1,1) string = "Insp6d_signRobustness"
end

nm = necNames();
st = necStyle();
sc = C.scores(string(C.scores.metric) == opts.Metric, :);
for v = ["measure", "phase", "system", "scale"]
    sc.(v) = string(sc.(v));
end
sc.isBaseline = logical(sc.isBaseline);
qc = Q.cases(string(Q.cases.metric) == opts.Metric, :);
for v = ["measure", "phase", "system", "corridor", "local"]
    qc.(v) = string(qc.(v));
end
measures = intersect(nm.measures.name, unique(sc.measure), "stable").';
phases = ["recovery", "failure"];
scaleNames = ["Urban", "Regional", "Intercity"];
fig = figure("Name", "Sign robustness", "Color", "w", "Units", "centimeters", ...
    "Position", [2 2 20, 6.5 * numel(measures) + 1.5]);
tl = tiledlayout(fig, numel(measures), 2, "TileSpacing", "compact", "Padding", "compact");
data = table();
for i = 1:numel(measures)
    for p = 1:2
        s = sc(sc.measure == measures(i) & sc.phase == phases(p), :);
        sysNames = unique(s.system(s.isBaseline), "stable");
        ax = nexttile(tl);
        hold(ax, "on")
        xline(ax, 0, "Color", st.ink);
        yline(ax, 0, "Color", st.ink);
        rowsHere = table();
        for k = 1:numel(sysNames)
            r = s(s.system == sysNames(k), :);
            b = r(r.isBaseline, :);
            q = qc(qc.measure == measures(i) & qc.phase == phases(p) & qc.system == sysNames(k), :);
            rangeG = [min(r.dG) max(r.dG)];
            rangeS = [min(r.dS) max(r.dS)];
            col = st.scaleColors(scaleNames == b.scale, :);
            plot(ax, rangeS, b.dG * [1 1], "-", "Color", col, "LineWidth", 1);
            plot(ax, b.dS * [1 1], rangeG, "-", "Color", col, "LineWidth", 1);
            scatter(ax, b.dS, b.dG, 22, col, "filled");
            isRobust = logical(q.robustG) && logical(q.robustS);
            if ~isRobust
                scatter(ax, b.dS, b.dG, 80, st.ink, "LineWidth", 1);
            end
            rowsHere = [rowsHere; table(measures(i), phases(p), sysNames(k), b.scale, b.dG, rangeG(1), ...
                rangeG(2), b.dS, rangeS(1), rangeS(2), logical(q.robustG), logical(q.robustS), q.corridor, ...
                q.local, VariableNames=["measure", "phase", "system", "scale", "dG", "dGmin", "dGmax", ...
                "dS", "dSmin", "dSmax", "robustG", "robustS", "corridor", "local"])]; %#ok<AGROW>
        end
        data = [data; rowsHere]; %#ok<AGROW>
        % Counts under the rule in the corners, and the cases set to no change
        cnt = [nnz(rowsHere.corridor == "gain" & rowsHere.local == "gain"), ...
            nnz(rowsHere.corridor == "gain" & rowsHere.local == "loss"), ...
            nnz(rowsHere.corridor == "loss" & rowsHere.local == "gain"), ...
            nnz(rowsHere.corridor == "loss" & rowsHere.local == "loss")];
        text(ax, 0.97, 0.97, string(cnt(1)), "Units", "normalized", "HorizontalAlignment", "right", ...
            "VerticalAlignment", "top", "FontSize", 9);
        text(ax, 0.03, 0.97, string(cnt(2)), "Units", "normalized", "HorizontalAlignment", "left", ...
            "VerticalAlignment", "top", "FontSize", 9);
        text(ax, 0.97, 0.03, string(cnt(3)), "Units", "normalized", "HorizontalAlignment", "right", ...
            "VerticalAlignment", "bottom", "FontSize", 9);
        text(ax, 0.03, 0.03, string(cnt(4)), "Units", "normalized", "HorizontalAlignment", "left", ...
            "VerticalAlignment", "bottom", "FontSize", 9);
        notRobust = rowsHere.system(~(rowsHere.robustG & rowsHere.robustS));
        note = string(sprintf("Not sign-robust (ringed): %d of %d", numel(notRobust), height(rowsHere)));
        if ~isempty(notRobust)
            note = [note; local_wrap(notRobust, 40)]; %#ok<AGROW>
        end
        text(ax, 0.5, 0.1, note, "Units", "normalized", "HorizontalAlignment", "center", ...
            "VerticalAlignment", "bottom", "FontSize", 7, "Color", st.ink);
        lim = 1.1 * max(abs([rowsHere.dGmin; rowsHere.dGmax; rowsHere.dSmin; rowsHere.dSmax; 0.01]));
        set(ax, "XLim", [-lim lim], "YLim", [-lim lim], "FontSize", 8, "Box", "off", "XGrid", "on", ...
            "YGrid", "on", "GridColor", [0.9 0.9 0.9], "GridAlpha", 1)
        sym = "\rho_r";
        if p == 2
            sym = "D_f";
        end
        title(ax, nm.measures.label(nm.measures.name == measures(i)) + ", " + phases(p) + " (" + sym + ")", ...
            "FontWeight", "normal", "FontSize", 9)
        if p == 1
            ylabel(ax, "Corridor change dG")
        end
        if i == numel(measures)
            xlabel(ax, "Local change dS")
        end
    end
end
hs = arrayfun(@(s) scatter(ax, nan, nan, 14, st.scaleColors(s, :), "filled"), 1:3);
hr = scatter(ax, nan, nan, 60, st.ink, "LineWidth", 1);
lg = legend([hs, hr], [scaleNames, "Not sign-robust (D28)"], "Orientation", "horizontal", "FontSize", 9);
lg.Layout.Tile = "south";
lg.Box = "off";
title(tl, opts.Metric + " per system: the baseline (dot) and the range over the gravity models (lines); " + ...
    "counts under D28's sign test", "FontSize", 10)
out = struct("figure", fig, "data", data, "files", saveFigureFiles(fig, opts.Folder, opts.Name));
end


function lines = local_wrap(names, width)
%LOCAL_WRAP  Names joined by commas, in lines of at most about width characters.
lines = strings(0, 1);
cur = "";
for k = 1:numel(names)
    piece = names(k);
    if k < numel(names)
        piece = piece + ",";
    end
    if cur ~= "" && strlength(cur) + 1 + strlength(piece) > width
        lines(end + 1, 1) = cur; %#ok<AGROW>
        cur = piece;
    elseif cur == ""
        cur = piece;
    else
        cur = cur + " " + piece;
    end
end
lines(end + 1, 1) = cur;
end
