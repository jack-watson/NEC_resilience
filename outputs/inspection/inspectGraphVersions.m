function out = inspectGraphVersions(A, opts)
%INSPECTGRAPHVERSIONS  How each version of the graph moves the lens agreement, the rankings and the scores (all comments; errata).
%
%   out = INSPECTGRAPHVERSIONS(A) draws compareGraphVersions.m's result A
%   (tracker row 44): the baseline's configuration with the Rev2 settings
%   on successive versions of the graph, in the rev2 set the 21 Jun graph
%   (Rev1's), the 24 Oct graph (network corrections), the 27 Oct graph
%   (harmonized ridership) and the 4 Nov graph of the baseline (the
%   Hartford Line and Green Line Extension ridership), each labelled by the
%   date in its file name (e.g. "4 Nov"):
%     a  the isolated-connected top-10 overlap by metric, the mean over
%        the layers
%     b  the Spearman correlation of each version's station values with the
%        previous version's on the stations both hold, the mean over the
%        layers, connected (filled) and isolated (open), by metric, drawn
%        at the later version
%     c  the stations, the cross-system trip share, intact efficiency,
%        intact accessibility A_G(0) and the mean trip cost, relative to
%        the first version
%     d  the six metrics' mean corridor change dG by measure, recovery
%        (rho_r, solid) and failure (D_f, dashed)
%     e  the mean local change dS likewise
%     f  the cases (system and metric) with a corridor gain, likewise
%   Inspection figure (D40) of tracker row 44.
%
%   out = INSPECTGRAPHVERSIONS(A, Name=Value) sets
%     Folder  [""] folder of the files <Folder>/<Name>.fig and .png
%             (saveFigureFiles.m); "" saves none
%     Name    ["Insp7b_graphVersions"] file name without extension
%
% INPUT
%   A  compareGraphVersions.m's result (or the same tables read from
%      Attribution_versions.csv, _topk.csv, _scores.csv and _rankings.csv):
%      versions (version, id, graphFile, N0, crossShare, effIntact,
%      accessIntact, meanTripCost), topk (version, metric, overlapIC),
%      scores (version, measure, phase, metric with "All" for the six
%      metrics pooled, dG, dS, nCases, nGain) and rankings (step as
%      "<id> -> <id>", lens, metric, spearman)
%
% OUTPUT
%   out  struct: figure; data, a struct with labels (the versions' dates)
%        and the panels' values; files, the two saved paths or an empty
%        string array
%
% See also COMPAREGRAPHVERSIONS, MAKEANALYSISOUTPUTS.

arguments
    A (1,1) struct
    opts.Folder (1,1) string = ""
    opts.Name (1,1) string = "Insp7b_graphVersions"
end

nm = necNames();
st = necStyle();
vers = sortrows(A.versions, "version");
vers.id = string(vers.id);
nVer = height(vers);
xPos = 1:nVer;
% The versions' labels: the date in the graph file's name, e.g. "21 Jun"
tok = regexp(string(vers.graphFile), "_(\d{1,2})([A-Za-z]{3})\d{4}\.mat$", "tokens", "once");
verLabel = strings(1, nVer);
for v = 1:nVer
    if numel(tok{v}) == 2
        verLabel(v) = string(str2double(tok{v}(1))) + " " + tok{v}(2);
    else
        verLabel(v) = vers.id(v);
    end
end
measures = nm.measures.name.';
phases = ["recovery", "failure"];
lineSpec = ["-", "--"];
nMet = height(nm.metrics);
fig = figure("Name", "Graph versions", "Color", "w", "Units", "centimeters", "Position", [2 2 30 16]);
tl = tiledlayout(fig, 2, 3, "TileSpacing", "compact", "Padding", "compact");
data = struct("labels", verLabel);

% a  Isolated-connected top-10 overlap by metric
ax = nexttile(tl);
hold(ax, "on")
tk = A.topk;
tk.metric = string(tk.metric);
ov = nan(nMet, nVer);
hm = gobjects(nMet, 1);
for j = 1:nMet
    r = tk(tk.metric == nm.metrics.abbrev(j), :);
    [found, at] = ismember(vers.version, r.version);
    ov(j, found) = 100 * r.overlapIC(at(found));
    hm(j) = plot(ax, xPos, ov(j, :), "-", "Marker", st.markers(j), "Color", st.metricColors(j, :), ...
        "MarkerFaceColor", st.metricColors(j, :), "MarkerSize", 5, "LineWidth", 1.4);
end
local_axes(ax, verLabel);
ylabel(ax, "Top-10 overlap (%)")
legend(ax, hm, nm.metrics.abbrev, "Location", "best", "Box", "off", "FontSize", 7, "NumColumns", 2)
title(ax, "a  Isolated against connected ranking", "FontWeight", "normal", "FontSize", 9)
data.overlapIC = ov;

% b  Rankings against the previous version's, drawn at the later version
ax = nexttile(tl);
hold(ax, "on")
rr = A.rankings;
rr.step = string(rr.step);
rr.lens = string(rr.lens);
rr.metric = string(rr.metric);
after = strtrim(extractAfter(rr.step, "->"));
[~, at] = ismember(after, vers.id);
lenses = ["connected", "isolated"];
sp = nan(nMet, nVer, 2);
for j = 1:nMet
    for l = 1:2
        k = rr.metric == nm.metrics.abbrev(j) & rr.lens == lenses(l) & at > 0;
        sp(j, at(k), l) = rr.spearman(k);
        face = st.metricColors(j, :);
        if l == 2
            face = [1 1 1];
        end
        plot(ax, xPos + (2 * l - 3) * 0.2 + (j - (nMet + 1) / 2) * 0.05, sp(j, :, l), st.markers(j), ...
            "Color", st.metricColors(j, :), "MarkerFaceColor", face, "MarkerSize", 6, "LineWidth", 1);
    end
end
local_axes(ax, verLabel);
ylim(ax, [floor(100 * min(sp(:)) - 1) / 100, 1.005])
ylabel(ax, "Spearman with the previous version")
title(ax, "b  Against the previous version (left: connected; right, open: isolated)", "FontWeight", "normal", ...
    "FontSize", 9)
data.spearmanPrevious = sp;

% c  Run-level quantities relative to the first version
ax = nexttile(tl);
hold(ax, "on")
qty = ["N0", "crossShare", "effIntact", "accessIntact", "meanTripCost"];
qtyLabel = ["Stations", "Cross-system trips", "Intact efficiency", "Intact accessibility A_G(0)", "Mean trip cost"];
qtyColor = [st.ink; st.groupColors(1, :); st.metricColors(3, :); st.measureColors(3, :); st.groupColors(2, :)];
mkq = ["o", "square", "^", "diamond", "v"];
hq = gobjects(numel(qty), 1);
rel = nan(numel(qty), nVer);
for q = 1:numel(qty)
    rel(q, :) = vers.(qty(q)).' / vers.(qty(q))(1);
    hq(q) = plot(ax, xPos, rel(q, :), "-", "Marker", mkq(q), "Color", qtyColor(q, :), ...
        "MarkerFaceColor", qtyColor(q, :), "MarkerSize", 5, "LineWidth", 1.4);
end
yline(ax, 1, "Color", st.grey);
local_axes(ax, verLabel);
ylabel(ax, "Relative to " + verLabel(1))
legend(ax, hq, qtyLabel, "Location", "southwest", "Box", "off", "FontSize", 7)
title(ax, "c  Network and demand", "FontWeight", "normal", "FontSize", 9)
data.relative = array2table(rel.', VariableNames=qty);

% d-f  The six metrics pooled, by measure and phase
sco = A.scores;
for v = ["measure", "phase", "metric"]
    sco.(v) = string(sco.(v));
end
sco = sco(sco.metric == "All", :);
panels = ["dG", "dS", "nGain"];
panelTitle = ["d  Six metrics: mean corridor change dG", "e  Six metrics: mean local change dS", ...
    "f  Cases with a corridor gain (of 90)"];
panelY = ["Mean over the cases", "Mean over the cases", "Cases"];
for pn = 1:3
    ax = nexttile(tl);
    hold(ax, "on")
    if pn < 3
        yline(ax, 0, "Color", st.ink);
    end
    hm = gobjects(numel(measures), 1);
    vals = nan(numel(measures), nVer, 2);
    for i = 1:numel(measures)
        for p = 1:2
            r = sco(sco.measure == measures(i) & sco.phase == phases(p), :);
            [found, at] = ismember(vers.version, r.version);
            vals(i, found, p) = r.(panels(pn))(at(found));
            face = st.measureColors(i, :);
            if p == 2
                face = [1 1 1];
            end
            hp = plot(ax, xPos, vals(i, :, p), lineSpec(p), "Marker", "o", "Color", st.measureColors(i, :), ...
                "MarkerFaceColor", face, "MarkerSize", 5, "LineWidth", 1.4);
            if p == 1
                hm(i) = hp;
            end
        end
    end
    local_axes(ax, verLabel);
    ylabel(ax, panelY(pn))
    if pn == 1
        legend(ax, hm, nm.measures.label, "Location", "best", "Box", "off", "FontSize", 7)
    end
    title(ax, panelTitle(pn), "FontWeight", "normal", "FontSize", 9)
    data.(panels(pn)) = vals;
end
title(tl, "The baseline's configuration with the Rev2 settings on each version of the graph (" + ...
    verLabel(1) + ": Rev1's graph); d-f solid: recovery, dashed: failure", "FontSize", 10)
out = struct("figure", fig, "data", data, "files", saveFigureFiles(fig, opts.Folder, opts.Name));
end


function local_axes(ax, verLabel)
%LOCAL_AXES  One tick per version, labelled with its date.
set(ax, "XTick", 1:numel(verLabel), "XTickLabel", verLabel, "XLim", [0.6, numel(verLabel) + 0.4], ...
    "FontSize", 8, "Box", "off", "YGrid", "on", "GridColor", [0.88 0.88 0.88], "GridAlpha", 1)
end
