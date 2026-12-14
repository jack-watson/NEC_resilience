function fig = plotBosWash(G, nodeCVals, params, fig, splt)
%PLOTBOSWASH  Map of a station graph, stations coloured by a value.
%
%   fig = PLOTBOSWASH(G, nodeCVals, params) draws the graph G in a new
%   figure, each station at its longitude and latitude, each standardized
%   to mean 0 and standard deviation 1 (normalize, which stretches the map
%   unevenly), with black edges. The stations are coloured by nodeCVals:
%   the values are mapped linearly from [min, max] onto the 100 colours of
%   params.graphPlot.colorMap, or, if that gives NaN everywhere (all values
%   equal, for example), every station takes the first colour. The figure
%   gets a colour bar (LaTeX labels), hidden axes and the title "Northeast
%   Rail Corridor", and is placed at [78 47 1220 1064] (pixels).
%
%   For params.graphPlot.nodeVar = "efficiency" or "betweenness" it also
%   draws text arrows that name the ten stations with the largest colour
%   index, and sets the colour bar label. The names, ranks and arrow
%   offsets are written in the code for Rev1's graph and values
%   (bosWashMain.m Section 5): on other values an arrow can name another
%   station than the one it points at. Any other nodeVar ("none", or a
%   layer's ridership variable) draws no arrows.
%
%   fig = PLOTBOSWASH(G, nodeCVals, params, fig) draws into the figure fig
%   (a new one if fig is empty).
%   fig = PLOTBOSWASH(G, nodeCVals, params, fig, splt) also draws into the
%   subplot splt (subplot(splt)) unless splt is empty, and places the
%   figure at [30 271 1789 773] instead, even for an empty splt.
%
%   diagnosticFigures.m draws with it Rev1's corridor maps (efficiency
%   loss, betweenness, ridership, RWBC) and the 15 layer maps, none of
%   them in the paper. It passes nodeCVals = 1 for every station of a
%   layer map, so each layer map is drawn in one colour.
%
% INPUT
%   G          graph with node variables lon and lat (degrees)
%   nodeCVals  numnodes(G)-by-1 values: the colours and, under
%              markerSize = "proportional", the marker sizes. A NaN value
%              stops the function unless all values are NaN. Empty: the
%              colours come from params.d, params.d_idx and params.y0,
%              damage values of an earlier model that no NEC code sets.
%   params     struct with the field graphPlot (required, although the
%              code has a turbo default for colorMap):
%     colorMap     colormap function, called as colorMap(100), e.g. @turbo
%     markerSize   a marker size, or "proportional": sizes from 2 to 8,
%                  rescaled from nodeCVals
%     nodeVar      "efficiency", "betweenness" or another value (above)
%     textColor    optional; true gives each arrow's text the colour of its
%                  station
%     colorBarLabelString  optional colour bar label, replaced under
%                  "efficiency" and "betweenness"
%     cmapLimit    optional [lower upper]; when set, the function stops
%                  with an error (see the note in the code)
%   fig        figure handle
%   splt       subplot position, e.g. 121
%
% OUTPUT
%   fig  the figure drawn into
%
% See also DIAGNOSTICFIGURES, PLOTPEG.

% Figure, and the subplot if one is given
if nargin < 4 || isempty(fig)
    fig = figure;
else
    figure(fig)
end

if nargin > 4 && ~isempty(splt)
    subplot(splt)
end

% Get normalized geographic positions: longitude and latitude, each
% standardized to mean 0 and standard deviation 1
xy_zscore = normalize([G.Nodes.lon, G.Nodes.lat]);

% Configure color map: 100 colours (turbo without params, which the code
% below needs anyway)
nMapCols = 100;
if nargin >= 3
    cmap = params.graphPlot.colorMap(nMapCols);
else
    cmap = turbo(nMapCols);
end

% Colour index of each station, 1 to nMapCols
if nargin < 2 || isempty(nodeCVals)
    % From the damage values of an earlier model (params.y0, d_idx, d),
    % which no NEC code sets
    dmgVals = zeros(numel(params.y0), 1);
    dmgVals(params.d_idx) = max(params.d,[],2);
    dmgValsMap = round((dmgVals - min(dmgVals))/(max(dmgVals)-min(dmgVals)) * (nMapCols-1) + 1);
    valsMap = dmgValsMap;
else
    % From nodeCVals, mapped linearly from [min, max]. With
    % params.graphPlot.cmapLimit set, the limits are read but valsMap is
    % not assigned, and the function stops at all(isnan(valsMap)) below
    % (Rev1 defect, reported in tracker row 40; left unchanged, D49).
    if nargin > 2 && isfield(params.graphPlot, "cmapLimit") && ~isempty(params.graphPlot.cmapLimit)
        upperLim = params.graphPlot.cmapLimit(2); %#ok<NASGU> unused (note above)
        lowerLim = params.graphPlot.cmapLimit(1); %#ok<NASGU> unused (note above)
    else
        upperLim = max(nodeCVals);
        lowerLim = min(nodeCVals);
        valsMap = round((nodeCVals -lowerLim)/(upperLim-lowerLim) * (nMapCols-1) + 1);
    end
end

% One colour for all if the mapping gave NaN everywhere (all values equal)
if all(isnan(valsMap))
    valsMap = ones(height(G.Nodes),1);
end

% Stations by decreasing colour index (ties in node order), for the
% arrows; then the graph, stations coloured, edges black
[valsSorted, vsi] = sort(valsMap, "descend");
colsSorted = cmap(valsSorted,:);
xySorted = xy_zscore(vsi,:);
GcScalePlot = plot(G, 'XData', xy_zscore(:,1), 'YData', xy_zscore(:,2), "NodeColor", cmap(valsMap,:), "EdgeColor", "k");

% Marker size: fixed, or rescaled from nodeCVals to [2, 8]
if isnumeric(params.graphPlot.markerSize)
    GcScalePlot.MarkerSize = params.graphPlot.markerSize;
elseif string(class(params.graphPlot.markerSize)) == "string" && params.graphPlot.markerSize == "proportional"
    mSize = rescale(nodeCVals, 2, 8);
    GcScalePlot.MarkerSize = mSize;
end


% Title, colour bar (label from params, if given) and hidden axes
title("Northeast Rail Corridor", "Interpreter", "latex")
cb4 = colorbar;
cb4.Label.Interpreter = "latex";
cb4.TickLabelInterpreter = "latex";
cb4.Label.FontSize = 14;
if isfield(params.graphPlot, "colorBarLabelString")
    cb4.Label.String = params.graphPlot.colorBarLabelString;
end
colormap(fig, cmap)
ax5 = gca;
ax5.TickLabelInterpreter = "latex";
ax5.YTick = [];
ax5.XTick = [];
ax5.XAxis.Visible = "off";
ax5.YAxis.Visible = "off";

% Figure position: tall with four inputs or fewer, wide with splt
if nargin < 5
    fig.Position = [ 78 47 1220 1064];
else
    fig.Position = [ 30 271 1789 773];
end

% Text arrows at the ten stations with the largest colour index, placed
% by mapping data coordinates into the normalized figure units of
% annotation. The names, ranks and offsets are written for Rev1's values
% (under "betweenness" the 5th to 7th arrows read #6, #7 and #5).
pos = gca().Position;
xapf = @(x,pos,xl) pos(3)*(x-min(xl))/diff(xl)+pos(1); % 'x' Annotation Position Function
yapf = @(y,pos,yl) pos(4)*(y-min(yl))/diff(yl)+pos(2); % 'y' Annotation Position Function
annArr = cell(10,1);

switch params.graphPlot.nodeVar
    case "efficiency"
        annArr{1} = annotation('textarrow', xapf(xySorted(1,1)+[0.7,0], pos, xlim), yapf(xySorted(1,2)+[-1,-0.02], pos, ylim), 'String', ["\textbf{\#1: Newark Penn Station}"; "Newark, NJ"; "Regional, Intercity"], "Interpreter", "latex");
        annArr{2} = annotation('textarrow', xapf(xySorted(2,1)+[-0.55,0],pos, xlim), yapf(xySorted(2,2)+[1,0.02], pos, ylim), 'String', ["\textbf{\#2: Liberty Int'l Airport}"; "Newark, NJ";  "Regional, Intercity"], "Interpreter", "latex");
        annArr{3} = annotation('textarrow', xapf(xySorted(3,1)+[0.3,0.02],pos, xlim), yapf(xySorted(3,2)+[-0.7,-0.02], pos, ylim), 'String', ["\textbf{\#3: Metropark}"; "Iselin, NJ"; "Regional, Intercity"], "Interpreter", "latex");
        annArr{4} = annotation('textarrow', xapf(xySorted(4,1)+[-0.55,0],pos, xlim), yapf(xySorted(4,2)+[0.65,0.0], pos, ylim), 'String', ["\textbf{\#4: New Brunswick}"; "New Brunswick, NJ";  "Regional, Intercity"], "Interpreter", "latex");
        annArr{5} = annotation('textarrow', xapf(xySorted(5,1)+[-0.5,-0.03],pos, xlim), yapf(xySorted(5,2)+[0.39,0.02], pos, ylim), 'String', ["\textbf{\#5: Princeton Junction}"; "Princeton Junction, NJ";  "Regional, Intercity"], "Interpreter", "latex");
        annArr{6} = annotation('textarrow', xapf(xySorted(6,1)+[0.1,0],pos, xlim), yapf(xySorted(6,2)+[-1,-0.1], pos, ylim), 'String', ["\textbf{\#6: Back Bay}"; "Boston, MA";  "Urban, Regional, Intercity"], "Interpreter", "latex");
        annArr{7} = annotation('textarrow', xapf(xySorted(7,1)+[0.7,0],pos, xlim), yapf(xySorted(7,2)+[-0.6,-0.0], pos, ylim), 'String', ["\textbf{\#7: Newark (Delaware)}"; "Newark, DE";  "Regional, Intercity"], "Interpreter", "latex");
        annArr{8} = annotation('textarrow', xapf(xySorted(8,1)+[0.5,0.03],pos, xlim), yapf(xySorted(8,2)+[-1,-0.05], pos, ylim), 'String', ["\textbf{\#8: Aberdeen}"; "Aberdeen, MD";  "Regional, Intercity"], "Interpreter", "latex");
        annArr{9} = annotation('textarrow', xapf(xySorted(9,1)+[0.45,0.01],pos, xlim), yapf(xySorted(9,2)+[-1.45,-0.01], pos, ylim), 'String', ["\textbf{\#9: Baltimore Penn Station}"; "Baltimore, MD";  "Urban, Regional, Intercity"], "Interpreter", "latex");
        annArr{10} = annotation('textarrow', xapf(xySorted(10,1)+[0.7,0.01],pos, xlim), yapf(xySorted(10,2)+[-0.5,-0.01], pos, ylim), 'String', ["\textbf{\#10: New York Penn Station}"; "Manhattan, NY"; "Urban, Regional, Intercity"], "Interpreter", "latex");
        cb4.Label.String = "\textbf{Node importance: efficiency}";
    case "betweenness"
        annArr{1} = annotation('textarrow', xapf(xySorted(1,1)+[1,0], pos, xlim), yapf(xySorted(1,2)+[-.5,-0.01], pos, ylim), 'String', ["\textbf{\#1: New York Penn Station}"; "Manhattan, NY"; "Urban, Regional, Intercity"], "Interpreter", "latex");
        annArr{2} = annotation('textarrow', xapf(xySorted(2,1)+[1.2,0], pos, xlim), yapf(xySorted(2,2)+[-1,-0.0], pos, ylim), 'String', ["\textbf{\#2: Newark Penn Station}"; "Newark, NJ"; "Regional, Intercity"], "Interpreter", "latex");
        annArr{3} = annotation('textarrow', xapf(xySorted(3,1)+[0.34,0.02],pos, xlim), yapf(xySorted(3,2)+[-0.7,-0.02], pos, ylim), 'String', ["\textbf{\#3: Metropark}"; "Iselin, NJ"; "Regional, Intercity"], "Interpreter", "latex");
        annArr{4} = annotation('textarrow', xapf(xySorted(4,1)+[-0.55,0],pos, xlim), yapf(xySorted(4,2)+[1.2,0.0], pos, ylim), 'String', ["\textbf{\#4: Liberty Int'l Airport}"; "Newark, NJ";  "Regional, Intercity"], "Interpreter", "latex");
        annArr{5} = annotation('textarrow', xapf(xySorted(5,1)+[-0.55,0],pos, xlim), yapf(xySorted(5,2)+[0.85,0.0], pos, ylim), 'String', ["\textbf{\#6: New Brunswick}"; "New Brunswick, NJ";  "Regional, Intercity"], "Interpreter", "latex");
        annArr{6} = annotation('textarrow', xapf(xySorted(6,1)+[-0.5,-0.02],pos, xlim), yapf(xySorted(6,2)+[0.5,0.02], pos, ylim), 'String', ["\textbf{\#7: Princeton Junction}"; "Princeton Junction, NJ";  "Regional, Intercity"], "Interpreter", "latex");
        annArr{7} = annotation('textarrow', xapf(xySorted(7,1)+[-0.5,-0.03],pos, xlim), yapf(xySorted(7,2)+[0.3,0.02], pos, ylim), 'String', ["\textbf{\#5: Trenton Transit Center}"; "Trenton, NJ";  "Regional, Intercity"], "Interpreter", "latex");
        annArr{8} = annotation('textarrow', xapf(xySorted(8,1)+[-0.1,-0.01],pos, xlim), yapf(xySorted(8,2)+[-0.7,-0.02], pos, ylim), 'String', ["\textbf{\#8: North Philadelphia}"; "Philadelphia, PA";  "Urban, Regional, Intercity"], "Interpreter", "latex");
        annArr{9} = annotation('textarrow', xapf(xySorted(9,1)+[0.6,-0.01],pos, xlim), yapf(xySorted(9,2)+[-0.8,-0.02], pos, ylim), 'String', ["\textbf{\#9: Cornwell Heights}"; "Cornwell Heights, PA";  "Regional, Intercity"], "Interpreter", "latex");
        annArr{10} = annotation('textarrow', xapf(xySorted(10,1)+[-0.7,-0.01],pos, xlim), yapf(xySorted(10,2)+[1.6,0.01], pos, ylim), 'String', ["\textbf{\#10: New Rochelle}"; "New Rochelle, NY";  "Regional, Intercity"], "Interpreter", "latex");
        cb4.Label.String = "\textbf{Node importance: betweenness}";
    case "none"
        % no arrows
end

% Arrow text in the colour of its station, if params.graphPlot.textColor
if isfield(params.graphPlot, "textColor") && params.graphPlot.textColor
    for i = 1:numel(annArr)
        annArr{i}.TextColor = colsSorted(i,:);
    end
end

end