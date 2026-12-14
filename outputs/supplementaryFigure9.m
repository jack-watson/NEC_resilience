function out = supplementaryFigure9(R, opts)
%SUPPLEMENTARYFIGURE9  Supplementary Fig. 9: station ridership distributions.
%
%   out = SUPPLEMENTARYFIGURE9(R) draws the two panels of the figure
%   (bosWashMain.m Section 12) as two figures: the histogram of station
%   ridership over the corridor graph R.net.G (G.Nodes.rshp, 100 bins) and,
%   in a 4-by-4 grid, one histogram per layer of its stations' ridership in
%   that layer (S{k}.Nodes.rshp_<short>, 200 bins). It also gives the
%   statistics the caption quotes.
%
%   out = SUPPLEMENTARYFIGURE9(R, Folder=folder) also saves the panels as
%   <folder>/FigS9a_ridershipCorridor and FigS9b_ridershipLayers (.fig and
%   .png; saveFigureFiles.m) and the statistics as FigS9_ridershipStats.csv.
%   Name=name replaces the stem FigS9 of the three file names. Print=true
%   draws the Rev2 panels at print size in the style of the display items
%   (decision D65; necTypeset.m): 183 by 50 mm and 183 by 115 mm, the bars
%   without edges, room above the tallest bar of each panel and whole
%   counts as ticks where the counts are few; the rev1 preset ignores it.
%
%   For a run of the rev1 preset the panels are Rev1's. For any other run
%   (Supplementary Fig. 9 of the Rev2 Supplement; tracker row 55) panel a
%   is 22 by 7 cm and panel b 22 by 17 cm, so that a composite of the two
%   stacked (compositeFigure.m, D64) is one page wide; panel b is a tiled
%   layout with shared axis labels, its panels titled by the names of
%   Table 1 (necNames tableName, D58), and the counts are labelled as
%   stations.
%
% INPUT
%   R    run state (NEC_main.m, loadRun.m) with net.G and net.S
%
% OUTPUT  out, a struct:
%   figure  1-by-2: the corridor panel and the layer panel
%   data    stats, a one-row table of the corridor's station ridership:
%           stations (every node), mean, std and median (NaN left out),
%           maxStation and maxRidership (the station with the largest
%           ridership)
%   files   the paths written: each panel's .fig and .png, then the CSV
%           (empty without Folder)
%
% See also LOADNETWORK, SAVEFIGUREFILES.

arguments
    R (1,1) struct
    opts.Folder (1,1) string = ""
    opts.Name (1,1) string = "FigS9"
    opts.Print (1,1) logical = false
end

% Layer names and ridership columns, the corridor graph and the layers
nm = necNames();
sysNames = nm.layers.name.';
rshpVarNames = nm.layers.rshpVar.';
G = R.net.G;
S = R.net.S;
rev1 = isfield(R, "cfg") && isfield(R.cfg, "preset") && R.cfg.preset == "rev1";

if rev1
% Panel a: station ridership over the corridor graph G, 100 bins
figA = figure("Name", "NEC ridership distribution");
histogram(G.Nodes.rshp, 100)
ylabel("Counts"); xlabel("Annual ridership"); title("Northeast Corridor")

% Panel b: each layer's station ridership in that layer, 200 bins, one
% subplot per layer in the order of necNames().layers
figB = figure("Name", "Indv ridership distributions");
for i = 1:numel(S)
    subplot(4,4,i); hold on
    histogram(S{i}.Nodes.(rshpVarNames(i)), 200)
    title(sysNames(i))
end
else
    % Rev2: the same histograms at the sizes of the composite, the layers
    % titled by the names of Table 1, shared axis labels
    sysNames = nm.layers.tableName.';
    szA = [22 7]; szB = [22 17];
    if opts.Print
        % Print size (D65): one page wide, the composite 165 mm tall
        szA = [18.3 5.0]; szB = [18.3 11.5];
    end
    figA = figure("Name", "NEC ridership distribution", "Color", "w", "Units", "centimeters", ...
        "Position", [2 2 szA]);
    if opts.Print
        nexttile(tiledlayout(figA, 1, 1, "Padding", "compact"));
    end
    histogram(G.Nodes.rshp, 100)
    ylabel("Stations"); xlabel("Annual ridership"); title("Northeast Corridor", "FontWeight", "normal")
    figB = figure("Name", "Indv ridership distributions", "Color", "w", "Units", "centimeters", ...
        "Position", [2 2 szB]);
    tl = tiledlayout(figB, 4, 4, "TileSpacing", "compact", "Padding", "compact");
    for i = 1:numel(S)
        ax = nexttile(tl);
        histogram(ax, S{i}.Nodes.(rshpVarNames(i)), 200)
        title(ax, sysNames(i), "FontWeight", "normal", "FontSize", 9)
        ax.FontSize = 8;
    end
    xlabel(tl, "Annual ridership of the station in the layer")
    ylabel(tl, "Stations")
    if opts.Print
        % Room above the tallest bar, so that no bar meets its panel's
        % title, and whole counts as ticks where the counts are few
        for ax = findall([figA, figB], "Type", "axes").'
            h = findobj(ax, "Type", "histogram");
            if isempty(h), continue, end
            top = max(h(1).Values);
            ax.YLim = [0, 1.15 * max(top, 1)];
            if top <= 5
                ax.YTick = 0:max(top, 1);
            end
        end
        % Bars without edges, open axes, and the print type
        for f = [figA, figB]
            set(findall(f, "Type", "histogram"), "EdgeColor", "none");
            set(findall(f, "Type", "axes"), "Box", "off");
            necTypeset(f);
        end
    end
end

% The statistics the caption quotes, over the corridor's stations (NaN
% left out of the mean, standard deviation, median and maximum)
r = double(G.Nodes.rshp);
[mx, imx] = max(r);
stats = table(numel(r), mean(r, "omitnan"), std(r, "omitnan"), median(r, "omitnan"), ...
    string(G.Nodes.Name(imx)), mx, VariableNames=["stations", "mean", "std", "median", ...
    "maxStation", "maxRidership"]);

% The files: both panels, then the statistics as CSV
files = [saveFigureFiles(figA, opts.Folder, opts.Name + "a_ridershipCorridor"); ...
    saveFigureFiles(figB, opts.Folder, opts.Name + "b_ridershipLayers")];
if opts.Folder ~= ""
    files(end + 1, 1) = fullfile(opts.Folder, opts.Name + "_ridershipStats.csv");
    writetable(stats, files(end));
end
out = struct("figure", [figA, figB], "data", struct("stats", stats), "files", files);
end
