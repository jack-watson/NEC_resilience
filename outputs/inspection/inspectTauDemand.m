function out = inspectTauDemand(C, opts)
%INSPECTTAUDEMAND  Trip demand, the intact network and the spread of corridor gains across configurations (comment 3).
%
%   out = INSPECTTAUDEMAND(C) draws four panels from
%   compareConfigurations.m's C:
%     a  share of the corridor's modeled trips between systems against tau,
%        under the reported rule (C.runs.crossShare: the shared-system rule
%        of the rev2 preset, D21) and Rev1's rule (crossShareRev1)
%     b  the trip-weighted mean station distance d_ij at each tau (cost
%        units; meanTripCost): the gravity model recomputed at tau (D6)
%     c  the intact corridor efficiency and the intact demand-weighted
%        accessibility A_G(0), each relative to the baseline
%     d  for every system and metric, the change against the baseline of
%        the corridor gain in recovery, (rho_r(G_C) - rho_r(G_I)) minus the
%        baseline's (C.scores: dG - dG0), for one measure (default
%        efficiency): one box per run other than the baseline, layer-only
%        and complete-overlap runs included
%   In a-c the whole-station runs with summed ridership are the line, one
%   point per run in order of tau at equally spaced positions labelled
%   with their tau; the whole-station complete-overlap runs are hollow
%   markers just right of the point of their tau (in c accessibility
%   only: the intact efficiency does not use ridership). Inspection figure
%   (D40) of tracker row 34.
%
%   The line takes every whole-station run with summed ridership, whatever
%   its other settings, so the set should vary only tau, the ridership rule
%   and the removal mode. The boxes of d follow the line's order, then the
%   runs with another ridership rule in set order, then the layer-only runs
%   by tau.
%
%   out = INSPECTTAUDEMAND(C, Name=Value) sets
%     Measure  ["efficiency"] the performance measure of d
%     Folder   [""] folder of the files <Folder>/<Name>.fig and .png
%              (saveFigureFiles.m); "" saves none
%     Name     ["Insp3b_tauDemand"] file name without extension
%
% INPUT
%   C    compareConfigurations.m's result for a run set (runSet.m): runs
%        (label, tau, ridership, removal, isBaseline, crossShare,
%        crossShareRev1, meanTripCost, effIntact, accessIntact) and scores
%        (label, measure, phase, isBaseline, dG, dG0)
%
% OUTPUT
%   out  struct: figure; data, the table C.runs; files, the two saved
%        paths or an empty string array
%
% See also COMPARECONFIGURATIONS, CROSSSYSTEMSHARE, INSPECTIONFIGURES.

arguments
    C (1,1) struct
    opts.Measure (1,1) string = "efficiency"
    opts.Folder (1,1) string = ""
    opts.Name (1,1) string = "Insp3b_tauDemand"
end

st = necStyle();
% The line (whole-station runs with summed ridership, by tau), the
% whole-station complete-overlap runs and the baseline
runs = C.runs;
main = sortrows(runs(runs.ridership == "sum" & runs.removal == "station", :), "tau");
big = runs(runs.ridership == "largest" & runs.removal == "station", :);
base = runs(runs.isBaseline, :);
% One x position per point of the line, labelled with its tau; xb places
% another tau on that axis by linear interpolation (extrapolated beyond)
taus = main.tau.';
x = 1:numel(taus);
xb = @(t) interp1(taus, x, t, "linear", "extrap");
fig = figure("Name", "Demand and network across tau", "Color", "w", "Units", "centimeters", "Position", [2 2 24 16]);
tl = tiledlayout(fig, 2, 2, "TileSpacing", "compact", "Padding", "compact");

% a  Cross-system share of the modeled trips under both rules (D21)
ax = nexttile(tl); hold(ax, "on")
h1 = plot(ax, x, 100 * main.crossShare, "-o", "Color", st.groupColors(1, :), "MarkerFaceColor", st.groupColors(1, :), "LineWidth", 1.4);
h2 = plot(ax, x, 100 * main.crossShareRev1, "-s", "Color", st.grey, "MarkerFaceColor", st.grey, "LineWidth", 1.2);
if ~isempty(big)
    plot(ax, xb(big.tau) + 0.1, 100 * big.crossShare, "o", "Color", st.groupColors(1, :), "MarkerFaceColor", "w");
    plot(ax, xb(big.tau) + 0.1, 100 * big.crossShareRev1, "s", "Color", st.grey, "MarkerFaceColor", "w");
end
local_axes(ax, taus); ylabel(ax, "Cross-system trips (%)")
legend(ax, [h1 h2], ["Shared-system rule (D21)", "Rev1 rule"], "Location", "best", "Box", "off", "FontSize", 8)
title(ax, "a  Modeled trips between systems", "FontWeight", "normal", "FontSize", 10)

% b  Trip-weighted mean distance of the gravity model's trips (D6)
ax = nexttile(tl); hold(ax, "on")
plot(ax, x, main.meanTripCost, "-o", "Color", st.ink, "MarkerFaceColor", st.ink, "LineWidth", 1.4);
if ~isempty(big)
    plot(ax, xb(big.tau) + 0.1, big.meanTripCost, "o", "Color", st.ink, "MarkerFaceColor", "w");
end
local_axes(ax, taus); ylabel(ax, "Trip-weighted mean d_{ij} (cost units)")
title(ax, "b  Trip length in the gravity model", "FontWeight", "normal", "FontSize", 10)

% c  The intact network: efficiency and A_G(0), relative to the baseline
ax = nexttile(tl); hold(ax, "on")
h1 = plot(ax, x, main.effIntact / base.effIntact, "-o", "Color", st.metricColors(3, :), "MarkerFaceColor", st.metricColors(3, :), "LineWidth", 1.4);
h2 = plot(ax, x, main.accessIntact / base.accessIntact, "-d", "Color", st.groupColors(2, :), "MarkerFaceColor", st.groupColors(2, :), "LineWidth", 1.4);
if ~isempty(big)
    plot(ax, xb(big.tau) + 0.1, big.accessIntact / base.accessIntact, "d", "Color", st.groupColors(2, :), "MarkerFaceColor", "w");
end
yline(ax, 1, "Color", st.grey);
local_axes(ax, taus); ylabel(ax, "Relative to the baseline")
xlabel(ax, "Transfer penalty tau (cost units)")
legend(ax, [h1 h2], ["Intact efficiency E*(G_0)", "Intact accessibility A_G(0)"], "Location", "best", "Box", "off", "FontSize", 8)
title(ax, "c  The intact corridor", "FontWeight", "normal", "FontSize", 10)

% d  Change of each case's corridor recovery gain dG from the baseline's
% dG0, one box per run other than the baseline
ax = nexttile(tl); hold(ax, "on")
sc = C.scores(C.scores.measure == opts.Measure & C.scores.phase == "recovery" & ~C.scores.isBaseline, :);
% Box order: the line's runs, the other ridership rules, the layer-only
% runs by tau
others = runs(~runs.isBaseline, :);
others = [sortrows(others(others.ridership == "sum" & others.removal == "station", :), "tau"); ...
    others(others.ridership ~= "sum", :); sortrows(others(others.removal == "layer", :), "tau")];
lab = categorical(others.label, others.label);
g = categorical(sc.label, others.label);
boxchart(ax, g, sc.dG - sc.dG0, "BoxFaceColor", st.groupColors(1, :), "MarkerColor", st.grey, "MarkerSize", 3);
yline(ax, 0, "Color", st.ink);
set(ax, "FontSize", 8, "Box", "off", "YGrid", "on", "GridColor", [0.88 0.88 0.88], "GridAlpha", 1)
ax.XAxis.Categories = lab;
ylabel(ax, "Change in corridor gain vs baseline")
title(ax, "d  Corridor recovery gain per case, change from baseline", "FontWeight", "normal", "FontSize", 10)
out = struct("figure", fig, "data", runs, "files", saveFigureFiles(fig, opts.Folder, opts.Name));
end


function local_axes(ax, taus)
%LOCAL_AXES  Tau axis and grid of panels a-c.
%   LOCAL_AXES(ax, taus) puts one tick per point of the line at x = 1,
%   2, ..., labelled with its tau, sets the x limits around them, and
%   sets the font size, the y grid and no box of the axes ax.
set(ax, "XTick", 1:numel(taus), "XTickLabel", string(taus), "XLim", [0.7, numel(taus) + 0.4], "FontSize", 8, ...
    "Box", "off", "YGrid", "on", "GridColor", [0.88 0.88 0.88], "GridAlpha", 1)
end
