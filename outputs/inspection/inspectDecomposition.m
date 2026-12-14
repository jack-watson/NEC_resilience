function out = inspectDecomposition(R, opts)
%INSPECTDECOMPOSITION  Net corridor accessibility change for every system and metric, and the local check (comment 6).
%
%   out = INSPECTDECOMPOSITION(R) draws three panels from the common-unit
%   decomposition (accessibilityDecomposition.m, tracker row 28;
%   R.compare.decomposition):
%     a  the net change in corridor accessibility from the isolated to the
%        connected order in recovery (Delta rho_r of the accessibility
%        measure, dA_total, percent of A_G(0)), systems by metrics
%     b  the same in failure (Delta D_f = -Delta A, dDf_total)
%     c  the sign check of the local analogue: the change for the system's
%        own trips on the corridor (percent of A_G(0)) against the change on
%        S^k with the isolated OD matrix (percent of its own intact value),
%        one point per system, metric and phase, coloured by scale (filled:
%        recovery, as dA; hollow: failure, as changes of D_f, so both signs
%        reversed); the two use different baselines, so only their signs
%        are compared, and the title counts the cases of the same sign
%   a and b share one diverging colour scale, symmetric about 0.
%   Inspection figure (D40) of tracker row 34.
%
%   out = INSPECTDECOMPOSITION(R, Name=Value) sets
%     Folder  [""] folder of the files <Folder>/<Name>.fig and .png
%             (saveFigureFiles.m); "" saves none
%     Name    ["Insp6b_decomposition"] file name without extension
%
% INPUT
%   R    a run state whose stress tests measured accessibility
%        (R.compare.decomposition)
%
% OUTPUT
%   out  struct: figure; data, with recovery and failure (systems by
%        metrics, percent of A_G(0)) and signAgreement ([cases of the same
%        sign, cases]); files, the two saved paths or an empty string array
%
%   Errors: inspectDecomposition:missing when the run did not measure
%   accessibility.
%
% See also ACCESSIBILITYDECOMPOSITION, FIGUREDECOMPOSITION, INSPECTIONFIGURES.

arguments
    R (1,1) struct
    opts.Folder (1,1) string = ""
    opts.Name (1,1) string = "Insp6b_decomposition"
end

% The run must have the decomposition of the accessibility measure
if ~isfield(R.compare, "decomposition")
    error("inspectDecomposition:missing", "The run did not measure accessibility (tracker row 28).");
end
nm = necNames();
st = necStyle();
% Net changes, systems (Table 1 order) by metrics, percent of A_G(0):
% dA_total in recovery, dDf_total (= -dA_total) in failure
Dt = R.compare.decomposition;
o = nm.order.table1;
sys = nm.layers.name(o);
met = nm.metrics.abbrev.';
Mr = nan(numel(sys), numel(met)); Mf = Mr;
for j = 1:numel(met)
    for p = ["recovery", "failure"]
        t = Dt(Dt.metric == met(j) & Dt.phase == p, :);
        [tf, loc] = ismember(sys, t.system);
        if p == "recovery"
            Mr(tf, j) = 100 * t.dA_total(loc(tf));
        else
            Mf(tf, j) = 100 * t.dDf_total(loc(tf));
        end
    end
end
% a and b on one diverging scale, symmetric about 0
lim = max(abs([Mr(:); Mf(:)]));
fig = figure("Name", "Decomposition, all metrics", "Color", "w", "Units", "centimeters", "Position", [2 2 30 12]);
tl = tiledlayout(fig, 1, 3, "TileSpacing", "compact", "Padding", "compact");
nexttile(tl, 1);
heatmap(met, sys, Mr, "Colormap", inspectionColormap("diverging"), "ColorLimits", [-lim lim], ...
    "CellLabelFormat", "%.1f", "FontSize", 8, "GridVisible", "off", ...
    "Title", "a  Recovery: net change, % of A_G(0)");
nexttile(tl, 2);
h = heatmap(met, sys, Mf, "Colormap", inspectionColormap("diverging"), "ColorLimits", [-lim lim], ...
    "CellLabelFormat", "%.1f", "FontSize", 8, "GridVisible", "off", ...
    "Title", "b  Failure: net change in D_f, % of A_G(0)");
h.YDisplayLabels = repmat({''}, numel(sys), 1);

% c  The local check: own trips on the corridor against the layer's own
% scope, by sign; failure as changes of D_f, both signs reversed
ax = nexttile(tl, 3);
hold(ax, "on")
scales = ["Urban", "Regional", "Intercity"];
% Cases where the two changes have the same sign
agree = 0; n = 0;
for s = 1:3
    for p = ["recovery", "failure"]
        t = Dt(Dt.scale == scales(s) & Dt.phase == p, :);
        if p == "recovery"
            x = 100 * t.dA_own; y = 100 * t.dA_local; face = st.scaleColors(s, :);
        else
            x = 100 * t.dDf_own; y = -100 * t.dA_local; face = "w";
        end
        scatter(ax, x, y, 16, st.scaleColors(s, :), "filled", "MarkerFaceColor", face, ...
            "MarkerEdgeColor", st.scaleColors(s, :), "MarkerFaceAlpha", 0.7);
        agree = agree + nnz(sign(x) == sign(y)); n = n + numel(x);
    end
end
xline(ax, 0, "Color", st.ink); yline(ax, 0, "Color", st.ink);
set(ax, "FontSize", 8, "Box", "off", "XGrid", "on", "YGrid", "on", "GridColor", [0.88 0.88 0.88], "GridAlpha", 1)
xlabel(ax, "Own trips on the corridor, % of A_G(0)")
ylabel(ax, "Own trips on S^k (isolated OD), % of intact")
title(ax, sprintf("c  Local check: same sign in %d of %d cases", agree, n), "FontWeight", "normal", "FontSize", 10)
% Legend entries: scales by colour, phases by fill
hs = [scatter(ax, nan, nan, 16, st.scaleColors(1, :), "filled"), scatter(ax, nan, nan, 16, st.scaleColors(2, :), "filled"), ...
    scatter(ax, nan, nan, 16, st.scaleColors(3, :), "filled"), scatter(ax, nan, nan, 16, st.ink, "filled"), ...
    scatter(ax, nan, nan, 16, st.ink, "MarkerFaceColor", "w")];
legend(ax, hs, [scales, "Recovery (rho_r)", "Failure (D_f)"], "Location", "best", "Box", "off", "FontSize", 7)
data = struct("recovery", array2table(Mr, RowNames=sys, VariableNames=met), ...
    "failure", array2table(Mf, RowNames=sys, VariableNames=met), "signAgreement", [agree, n]);
out = struct("figure", fig, "data", data, "files", saveFigureFiles(fig, opts.Folder, opts.Name));
end
