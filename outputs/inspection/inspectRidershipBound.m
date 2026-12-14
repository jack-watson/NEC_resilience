function out = inspectRidershipBound(runs, C, opts)
%INSPECTRIDERSHIPBOUND  What the complete-overlap ridership bound removes, and how far it moves connected RWBC (comment 3).
%
%   out = INSPECTRIDERSHIPBOUND(runs, C) draws, for the complete-overlap
%   run of the set (cfg.ridership.connected = "largest", decision D17;
%   ridershipVectors.m, tracker row 27):
%     a  the multi-system stations (20 by default) that lose the most
%        boardings when each keeps only its largest system's ridership (sum
%        minus largest), with that system named; the title gives the
%        stations the bound changes and the boardings it removes
%        (R.net.ridership of the run)
%     b  for each system (Table 1 order), the Spearman correlation and top-K
%        overlap (C.K, 10 by default, which the legend assumes) of the
%        connected RWBC ranking under the bound with the baseline's
%        (compareConfigurations.m); only RWBC uses the connected ridership
%   The run is the first of the set in runSet.m's order (gravity model,
%   removal mode, ridership rule, tau) with ridership "largest" and
%   whole-station removal: in the rev2 set the run at tau 0, not the joint
%   run at tau 8 (config/experiments.csv). Inspection figure (D40) of
%   tracker row 34.
%
%   out = INSPECTRIDERSHIPBOUND(runs, C, Name=Value) sets
%     Top     [20] the number of stations in a
%     Folder  [""] folder of the files <Folder>/<Name>.fig and .png
%             (saveFigureFiles.m); "" saves none
%     Name    ["Insp3d_ridershipBound"] file name without extension
%
% INPUT
%   runs  runSet.m's struct array: id, ridership, removal and R.net of each
%         run
%   C     compareConfigurations.m's result for the set: rankings
%
% OUTPUT
%   out  struct: figure; data, with stations (R.net.ridership.stations,
%        one row per multi-system station, with cut = sum - largest,
%        largest cut first), record (the rest of R.net.ridership) and
%        rankings (the run's RWBC rows of C.rankings, Table 1 order);
%        files, the two saved paths or an empty string array
%
%   Errors: inspectRidershipBound:runs when the set has no complete-overlap
%   run with whole-station removal.
%
% See also RIDERSHIPVECTORS, COMPARECONFIGURATIONS, INSPECTIONFIGURES.

arguments
    runs struct
    C (1,1) struct
    opts.Top (1,1) double {mustBeInteger, mustBePositive} = 20
    opts.Folder (1,1) string = ""
    opts.Name (1,1) string = "Insp3d_ridershipBound"
end

nm = necNames();
st = necStyle();
% The first complete-overlap run with whole-station removal, in set order
i = find([runs.ridership] == "largest" & [runs.removal] == "station", 1);
if isempty(i)
    error("inspectRidershipBound:runs", "The set has no complete-overlap run.");
end
% Its multi-system stations (ridershipVectors.m), by boardings removed
Rb = runs(i).R;
rec = Rb.net.ridership;
S = rec.stations;
S.cut = S.sum - S.largest;
S = sortrows(S, "cut", "descend");
top = S(1:min(opts.Top, height(S)), :);
fig = figure("Name", "Complete-overlap bound", "Color", "w", "Units", "centimeters", "Position", [2 2 26 13]);
tl = tiledlayout(fig, 1, 2, "TileSpacing", "compact", "Padding", "compact");
% a  The largest cuts, each station labelled with the system whose
% ridership it keeps (the layer's code turned into the system's name)
ax = nexttile(tl);
barh(ax, 1:height(top), top.cut / 1e6, 0.7, "FaceColor", st.groupColors(1, :), "EdgeColor", "none");
keeps = string(top.largestSystem);
[isShort, loc] = ismember(keeps, nm.layers.short);
keeps(isShort) = nm.layers.name(loc(isShort));
set(ax, "YDir", "reverse", "YTick", 1:height(top), "YTickLabel", top.name + " (keeps " + keeps + ")", ...
    "TickLabelInterpreter", "none", "FontSize", 8, "Box", "off", "XGrid", "on", "GridColor", [0.88 0.88 0.88], "GridAlpha", 1)
xlabel(ax, "Boardings removed (millions per year)")
title(ax, ["a  Boardings the bound removes, the " + height(top) + " largest cuts", ...
    sprintf("%d of %d multi-system stations change; %s M of %s M boardings (%.2f%%)", rec.nChanged, ...
    rec.nMultiSystem, local_fmt(rec.removed / 1e6), local_fmt(rec.totalSum / 1e6), 100 * rec.removedShare)], ...
    "FontWeight", "normal", "FontSize", 9)

% b  The run's connected RWBC ranking against the baseline's, by system
ax = nexttile(tl); hold(ax, "on")
o = nm.order.table1;
sys = nm.layers.name(o);
r = C.rankings(C.rankings.id == runs(i).id & C.rankings.metric == "RWBC", :);
[~, loc] = ismember(sys, r.system);
r = r(loc, :);
y = 1:numel(sys);
h1 = plot(ax, r.spearmanC0, y, "o", "Color", st.groupColors(1, :), "MarkerFaceColor", st.groupColors(1, :));
h2 = plot(ax, r.overlapC0, y, "s", "Color", st.groupColors(2, :), "MarkerFaceColor", "w");
set(ax, "YDir", "reverse", "YTick", y, "YTickLabel", sys, "YLim", [0.5, numel(sys) + 0.5], "FontSize", 8, ...
    "Box", "off", "XGrid", "on", "GridColor", [0.88 0.88 0.88], "GridAlpha", 1)
xlabel(ax, "Agreement with the baseline's connected RWBC ranking")
% x axis from 0.85, or lower in steps of 0.05 to show every value
lo = min([r.spearmanC0; r.overlapC0]);
xlim(ax, [min(0.85, floor((lo - 0.02) * 20) / 20), 1.01])
legend(ax, [h1 h2], ["Spearman", "Top-10 overlap"], "Location", "southwest", "Box", "off", "FontSize", 8)
title(ax, ["b  Connected RWBC under the bound", "against the baseline's, by system"], "FontWeight", "normal", "FontSize", 9)
data = struct("stations", S, "record", rmfield(rec, "stations"), "rankings", r);
out = struct("figure", fig, "data", data, "files", saveFigureFiles(fig, opts.Folder, opts.Name));
end


function s = local_fmt(x)
%LOCAL_FMT  One decimal with thousands separators, e.g. 2,669.3.
%   s = LOCAL_FMT(x) is the number x in that form, a string scalar.
s = regexprep(sprintf("%.1f", x), "(\d)(?=(\d{3})+\.)", "$1,");
end
