function out = figure3b(R, opts)
%FIGURE3B  Fig. 3b: alluvial panels and station lists of three systems' top-K RWBC lists.
%
%   out = FIGURE3B(R) draws the data panels of Fig. 3b of the manuscript
%   for the run R: for each of three systems (default MBTA Subway, MBTA
%   Commuter Rail and Amtrak, the systems of the Rev1 figure), the
%   alluvial diagram of its isolated (left) and connected (right) top-K
%   RWBC lists (alluvTopk.m, as diagnosticFigures.m draws the 90 diagrams,
%   with the patches in the ramp of the system's scale), and writes the
%   stations of the union of the two lists with their ranks and the class
%   that colours them in the figure's maps:
%     gain     the station ranks higher under the connected lens (gold)
%     decline  it ranks lower (red)
%     same     it keeps its rank (black)
%   The circle maps and the annotations of Fig. 3b are the author's
%   artwork (ArcGIS Pro and PowerPoint): the station list gives their
%   coordinates (lat, lon) so that the maps can be redrawn with the Rev2
%   lists (decision D64; tracker row 55). Under random tie-breaking (D19)
%   the diagrams draw the first distinct order of each lens, as
%   diagnosticFigures.m does; the list records, for each lens, whether the
%   top K + 2 positions are the same in every permutation (tiesTopK false),
%   so that a list that ties could change is flagged.
%
%   out = FIGURE3B(R, Name=Value) sets
%     Systems  names of the systems (necNames().layers.name; default
%              ["MBTA Subway", "MBTA Commuter", "Amtrak"])
%     Metric   field of R.orders and of necNames().metrics.name (default
%              "rwbc")
%     K        list size (default 10)
%     Folder   save each diagram as <Folder>/<Name>_<code>.fig and .png
%              (saveFigureFiles.m; <code> the system's necNames short code)
%              and the station list as <Folder>/<Name>_stations.csv
%              (default "", nothing saved)
%     Name     file name stem (default "Fig3b_alluvial")
%     Print    true to draw each diagram at print size in the style of
%              the display items (decision D65; necStyle().print,
%              necTypeset.m): 42 by 60 mm, the ranks in Arial beside the
%              bars (default false)
%
%   Errors: figure3b:system for a name not in necNames().layers.name.
%
% OUTPUT  out, a struct:
%   figure    the three figures (diagrams), in the order of Systems
%   data      stations, one row per station of each system's union of the
%             two top-K lists: system, station, isolatedRank,
%             connectedRank, inIsolatedTopK, inConnectedTopK, shift
%             (isolatedRank - connectedRank: positive is a gain), class,
%             colour, lat, lon, tiesTopK
%   files     the paths written (empty without Folder)
%
% See also ALLUVTOPK, ALLUVIALFLOW, DIAGNOSTICFIGURES, FIGURE3A,
%          MAKEDISPLAYITEMS.

arguments
    R (1,1) struct
    opts.Systems (1,:) string = ["MBTA Subway", "MBTA Commuter", "Amtrak"]
    opts.Metric (1,1) string = "rwbc"
    opts.K (1,1) double {mustBeInteger, mustBePositive} = 10
    opts.Folder (1,1) string = ""
    opts.Name (1,1) string = "Fig3b_alluvial"
    opts.Print (1,1) logical = false
end

% Names, styles and the run's orders of the metric
nm = necNames();
st = necStyle();
O = R.orders.(opts.Metric);
K = opts.K;
figs = gobjects(1, numel(opts.Systems));
rows = table();
files = strings(0, 1);
alluvOpts = struct("textLabels", false, "rankFontSize", 13, "outputFigs", true);
for s = 1:numel(opts.Systems)
    k = find(nm.layers.name == opts.Systems(s), 1);
    if isempty(k)
        error("figure3b:system", "No layer named %s in necNames().", opts.Systems(s));
    end
    % The layer's stations and the first order of each lens (D19), with
    % whether every permutation has the same top K + 2
    Sk = R.net.S{k};
    names = string(Sk.Nodes.Name);
    oI = O.isolated{k};
    oC = O.connected{k};
    n = numel(names);
    m = min(K + 2, n);
    tiesTop = ~(all(all(oI(1:m, :) == oI(1:m, 1))) && all(all(oC(1:m, :) == oC(1:m, 1))));
    rankI = zeros(n, 1); rankI(oI(:, 1)) = 1:n;
    rankC = zeros(n, 1); rankC(oC(:, 1)) = 1:n;
    % The alluvial diagram, isolated order on the left, in the ramp of
    % the layer's scale
    scaleTF = nm.layers.scale(k) == ["Urban", "Commuter", "National"];
    alluvOpts.patchColors = st.alluvialPatches{scaleTF};
    if opts.Print
        figs(s) = figure("Color", "w", "Units", "centimeters", "Position", [2 2 4.2 6.0], ...
            "Name", "Fig. 3b, " + nm.layers.tableName(k));
    else
        figs(s) = figure("Color", "w", "Units", "pixels", "Position", [100 50 600 860], ...
            "Name", "Fig. 3b, " + nm.layers.tableName(k));
    end
    alluvTopk(cellstr(names(oI(:, 1))), cellstr(names(oC(:, 1))), K, alluvOpts);
    title(nm.layers.tableName(k), Interpreter="none", FontSize=14, FontWeight="normal")
    if opts.Print
        local_print(figs(s));
    end
    files = [files; saveFigureFiles(figs(s), opts.Folder, opts.Name + "_" + nm.layers.short(k))]; %#ok<AGROW>
    % The union of the two top-K lists, in the isolated order and then the
    % connected list's other stations, with ranks, class and coordinates
    u = unique([oI(1:K, 1); oC(1:K, 1)], "stable");
    shift = rankI(u) - rankC(u);
    cls = repmat("same", numel(u), 1);
    cls(shift > 0) = "gain";
    cls(shift < 0) = "decline";
    col = replace(replace(replace(cls, "same", "black"), "gain", "gold"), "decline", "red");
    rows = [rows; table(repmat(nm.layers.tableName(k), numel(u), 1), names(u), rankI(u), rankC(u), ...
        rankI(u) <= K, rankC(u) <= K, shift, cls, col, Sk.Nodes.lat(u), Sk.Nodes.lon(u), ...
        repmat(tiesTop, numel(u), 1), VariableNames=["system", "station", "isolatedRank", ...
        "connectedRank", "inIsolatedTopK", "inConnectedTopK", "shift", "class", "colour", ...
        "lat", "lon", "tiesTopK"])]; %#ok<AGROW>
end
if opts.Folder ~= ""
    f = fullfile(opts.Folder, opts.Name + "_stations.csv");
    writetable(rows, f);
    files(end + 1, 1) = f;
end
out = struct("figure", figs, "data", struct("stations", rows), "files", files);
end


function local_print(fig)
%LOCAL_PRINT  A diagram at print size (D65): the plot box filling the
%   figure below the title, thinner bars, and each rank in Arial beside
%   its bar, centred on it, rather than in LaTeX over its edge; then the
%   print type (necTypeset.m).
ax = findall(fig, "Type", "axes");
ax.Units = "centimeters";
ax.Position = [0.05, 0.05, fig.Position(3) - 0.1, fig.Position(4) - 0.5];
for h = findall(ax, "Type", "line").'
    if h.LineWidth >= 4
        h.LineWidth = 1.5;
    end
end
for h = findall(ax, "Type", "text").'
    t = regexp(string(h.String), '^\$\\#(\d+)\$$', "tokens", "once");
    if isempty(t), continue, end
    % alluvialflow.m sets a left rank 0.15 below its bar's middle and a
    % right rank 0.15 above it (y runs down)
    left = h.Position(1) < 0.5;
    if left
        pos = [0.025, h.Position(2) - 0.15, 0]; ha = "left";
    else
        pos = [0.975, h.Position(2) + 0.15, 0]; ha = "right";
    end
    set(h, "String", "#" + t(1), "Interpreter", "none", "Position", pos, "HorizontalAlignment", ha, ...
        "VerticalAlignment", "middle");
end
necTypeset(fig);
end
