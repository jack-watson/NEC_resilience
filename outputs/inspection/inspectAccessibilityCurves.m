function out = inspectAccessibilityCurves(R, opts)
%INSPECTACCESSIBILITYCURVES  Corridor accessibility by user group through the stress tests, connected and isolated orders (comment 6).
%
%   out = INSPECTACCESSIBILITYCURVES(R) draws, for four systems (default
%   NJ Transit, NYC Subway, LIRR and PATH) and one metric (default "RWBC"),
%   the demand-weighted accessibility of the corridor at every state of the
%   stress test, stacked by user group of the system under test: own trips
%   (both ends at its stations), cross trips (one end) and other trips
%   (runStressTests.m, curves.accessibilityGroups; tracker row 28). Each
%   group is divided by the intact corridor total A_G(0), so the stack is
%   the corridor accessibility curve. Left the connected order, right the
%   isolated order, one row per system; the line at the middle marks the
%   last removal (t_f-r), after which the stations return in the same
%   order. Under random tie-breaking the curves are the mean over the
%   permutations. Inspection figure (D40) of tracker row 34.
%
%   out = INSPECTACCESSIBILITYCURVES(R, Name=Value) sets
%     Systems  [["NJ Transit", "NYC Subway", "LIRR", "PATH"]] systems
%              drawn, by necNames().layers.name
%     Metric   ["RWBC"] the metric of the station orders, by its necNames
%              abbreviation
%     Folder   [""] folder of the files <Folder>/<Name>.fig and .png
%              (saveFigureFiles.m); "" saves none
%     Name     ["Insp6a_accessibilityCurves"] file name without extension
%
% INPUT
%   R    a run state whose stress tests measured accessibility
%        (R.curves.accessibilityGroups)
%
% OUTPUT
%   out  struct: figure; data, one table per system and order
%        (<system>_connected, <system>_isolated, made valid field names):
%        own, cross and other, one row per state (2n+1), divided by
%        A_G(0); files, the two saved paths or an empty string array
%
%   Errors: inspectAccessibilityCurves:missing when the run did not
%   measure accessibility; inspectAccessibilityCurves:system for an
%   unknown system.
%
% See also RUNSTRESSTESTS, ACCESSIBILITYDECOMPOSITION, FIGUREDECOMPOSITION,
%          INSPECTIONFIGURES.

arguments
    R (1,1) struct
    opts.Systems (1,:) string = ["NJ Transit", "NYC Subway", "LIRR", "PATH"]
    opts.Metric (1,1) string = "RWBC"
    opts.Folder (1,1) string = ""
    opts.Name (1,1) string = "Insp6a_accessibilityCurves"
end

% The run must have the accessibility measure's user groups
if ~isfield(R.curves, "accessibilityGroups")
    error("inspectAccessibilityCurves:missing", "The run did not measure accessibility (tracker row 28).");
end
nm = necNames();
st = necStyle();
% The group curves and the metric's field name
g = R.curves.accessibilityGroups;
f = nm.metrics.name(nm.metrics.abbrev == opts.Metric);
nS = numel(opts.Systems);
% One row of panels per system: connected order left, isolated right
fig = figure("Name", "Accessibility by group", "Color", "w", "Units", "centimeters", ...
    "Position", [2 2 20, 4.6 * nS + 2]);
tl = tiledlayout(fig, nS, 2, "TileSpacing", "compact", "Padding", "compact");
lens = ["connected", "isolated"];
data = struct();
for i = 1:nS
    % The system's layer
    k = find(nm.layers.name == opts.Systems(i));
    if isempty(k)
        error("inspectAccessibilityCurves:system", "Unknown system %s.", opts.Systems(i));
    end
    for l = 1:2
        % The three groups' curves under this order (row l of the corridor
        % cell), one column each; n removals give 2n+1 states on [0, 1]
        Y = [g.own.(f){k, 1}(l, :); g.cross.(f){k, 1}(l, :); g.other.(f){k, 1}(l, :)].';
        n = (size(Y, 1) - 1) / 2;
        x = (0:2 * n) / (2 * n);
        ax = nexttile(tl);
        % Stacked areas in the group colours: own, cross, other
        a = area(ax, x, Y, "EdgeColor", "none");
        for q = 1:3
            a(q).FaceColor = st.groupColors(q, :);
            a(q).FaceAlpha = 0.85;
        end
        hold(ax, "on")
        % The last removal t_f-r at the middle
        xline(ax, 0.5, "Color", st.ink, "LineWidth", 0.5);
        set(ax, "XLim", [0 1], "YLim", [0, 1.02], "FontSize", 8, "Box", "off", "XTick", [0 0.5 1], ...
            "XTickLabel", ["intact", "t_{f-r}", "restored"], "YGrid", "on", "GridColor", [0.88 0.88 0.88], "GridAlpha", 1)
        if l == 1
            ylabel(ax, "A(t) / A_G(0)")
        end
        title(ax, sprintf("%s, %s order (%d stations)", opts.Systems(i), lens(l), n), ...
            "FontWeight", "normal", "FontSize", 9)
        data.(matlab.lang.makeValidName(opts.Systems(i) + "_" + lens(l))) = array2table(Y, ...
            VariableNames=["own", "cross", "other"]);
    end
end
% One legend below the panels: group names and symbols
lg = legend(a, nm.groups.label + " (" + nm.groups.symbol + ")", "Orientation", "horizontal", "FontSize", 9);
lg.Layout.Tile = "south"; lg.Box = "off";
title(tl, "Corridor accessibility by user group through the stress test, " + opts.Metric + " orders", "FontSize", 10)
out = struct("figure", fig, "data", data, "files", saveFigureFiles(fig, opts.Folder, opts.Name));
end
