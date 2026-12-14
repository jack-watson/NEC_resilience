function plotScaleSystemDonut(G, fig, splt, net, style)
%PLOTSCALESYSTEMDONUT  Nested donut chart of station counts by scale and system.
%
%   PLOTSCALESYSTEMDONUT(G, fig, splt) draws two rings of slices. The inner
%   ring divides the stations by the set of scales they serve, in seven
%   categories (Urban, Regional, Intercity, and the four combinations of
%   two or three scales); the outer ring divides each single scale by
%   system. Each slice is labelled with its name, its count and its share
%   of the stations counted (LaTeX). Each single scale has its own hue,
%   dark to light across its systems (red urban, purple regional, blue
%   intercity), and the combinations are shades of orange. The counts come
%   from the scale and system fields of G.Nodes, as Rev1 did. A station
%   whose scale entry is a one-element cell matches no category and is
%   left out (19 of 1,659 stations on the graph of 21 June 2026; tracker
%   row 19). The outer labels of the single scales are written in the code
%   for Rev1's systems, in the alphabetical order of their names.
%
%   PLOTSCALESYSTEMDONUT(G, fig, splt, net) counts them from the layer
%   lists of net (loadNetwork.m): each station once, in the category of the
%   set of its layers' scales, and, within one scale, under its layer or,
%   if it serves several layers of that scale, in an interchange slice of
%   the scale ("Urban interchanges"; tracker row 22, necConfig's
%   outputs.donut = "layers"). Drawn this way
%   (Supplementary Fig. 8 of the Rev2 Supplement; tracker row 55), the
%   chart names the systems as Table 1 does (necNames tableName, D58),
%   leaves out empty categories, labels in the inner ring only the
%   categories of at least 6% of the stations (the smaller ones are named
%   by their outer slices), writes a name of more than 12 characters in a
%   slice on two lines, labels the outer slices of less than 3% outside
%   the ring, one line each, joined to their slices by leader lines and
%   spaced so that they do not overlap, and is titled by stations rather
%   than nodes.
%
%   PLOTSCALESYSTEMDONUT(G, fig, splt, net, style) takes, in the struct
%   style, regional: a 2-by-3 RGB pair, dark then light, for the regional
%   ramp in place of Rev1's purple, so that the chart's scales take the
%   hues of the other figures and of the artwork, regional in green (the
%   print style of the display items, decision D65).
%
%   Supplementary Fig. 8 (supplementaryFigure8.m) is this chart of the
%   corridor graph, in the form that necConfig's outputs.donut selects.
%
% INPUT
%   G     station graph with node variables scale and system: per station a
%         character vector, or a cell array of them for a station of
%         several scales; not read when net is given
%   fig   figure to draw in; omitted or empty: a new figure
%   splt  subplot position passed to subplot, e.g. 121; omitted or empty:
%         the current axes of the figure
%   net   network struct of loadNetwork.m, with layers (K-row table with
%         the string variables scale and system) and member (N-by-K
%         logical: station i belongs to layer k)
%
% See also SUPPLEMENTARYFIGURE8, LOADNETWORK, NECCONFIG.

% Counts: from the layer lists of net (local_countLayers), or as in Rev1
% from the fields of G
layersPath = nargin > 3 && ~isempty(net);
if layersPath
    [scaleCats, countsScale, systemCats, countsSystem, systemCatLbls] = local_countLayers(net);
else
% Extract scale categories. (Rev1) This loop writes the scale names, with
% National renamed Intercity, into a new table variable Scale (capital S)
% that nothing reads: the counts below match G.Nodes.scale, and the labels
% rename the scales (scaleCatLbls). It has no effect on the chart.
for k = 1:height(G.Nodes)
    sck = G.Nodes.scale{k};
    if ischar(sck) || (isstring(sck) && isscalar(sck))
        G.Nodes.Scale{k} = strrep(sck, 'National', 'Intercity');
    elseif iscell(sck)
        G.Nodes.Scale{k} = cellfun(@(x) strrep(x, 'National', 'Intercity'), sck, UniformOutput=false);
    end
end

% The seven categories: the three scales, the three pairs and all three;
% and each station's scales, sorted, to match the combinations
scaleCats = {'Urban','Commuter','National'};
scCombs = nchoosek(scaleCats, 2);
combPairs = cellfun(@(x,y) {x,y}, scCombs(:,1), scCombs(:,2), "UniformOutput", false);
scaleCats = [scaleCats, combPairs', {scaleCats}];
scaleStrs = cellfun(@(x) sort(string(x), 'descend'), G.Nodes.scale, 'UniformOutput', false);

numScale   = numel(scaleCats);
countsScale = zeros(1,numScale);
systemCats  = cell(1,numScale);
countsSystem= cell(1,numScale);

% Stations of each category: the same set of scales (combinations) or a
% scale entry equal to the name (single scales; a one-element cell matches
% nothing). The single scales are divided by system.
for i = 1:numScale
    if iscell(scaleCats{i})
        idx = false(height(G.Nodes),1);
        sci = string(scaleCats{i});
        for j = 1:numel(scaleStrs)
            if numel(sci) == numel(scaleStrs{j})
                idx(j) = all(strcmp(sort(sci', 'descend'), scaleStrs{j})); %#ok<UDIM> kept as in Rev1 (D49)
            else
                idx(j) = false;
            end
        end
    else
        idx = strcmp(G.Nodes.scale, scaleCats{i});
    end
    countsScale(i) = sum(idx);
    if iscell(scaleCats{i})
        if numel(sci) == 2
            systemCats{i} = {strjoin(scaleCats{i}, ' & ')};
        elseif numel(sci) == 3
            systemCats{i} = {'Urban, Regional, & Intercity'};
        end
    else
        systemCats{i}  = unique(G.Nodes.system(idx));
    end
    countsSystem{i} = zeros(1,numel(systemCats{i}));
    if isscalar(systemCats{i}) 
        countsSystem{i}(1) = sum(idx);
    else
        for j = 1:numel(systemCats{i})
            countsSystem{i}(j) = sum(idx & strcmp(G.Nodes.system, systemCats{i}{j}));
        end
    end
end

% Outer labels: of the single scales, in the alphabetical order of Rev1's
% system names (unique above), and of the combinations
systemCatLbls = cell(1,numel(systemCats));
systemCatLbls{1} = {'MTA (Baltimore)'; 'MBTA (Boston)'; 'MTA (New York)'; ...
    'PATH (New York/New Jersey)'; 'SEPTA (Philadelphia)'; 'WMATA (Washington, DC)'};
systemCatLbls{2} = {'CT Rail (Connecticut)'; 'Long Island Rail Road (New York)'; 'Maryland Area Rail Commuter';...
    'MBTA Commuter Rail (Massachusetts)'; 'Metro-North (New York)'; 'New Jersey Transit';...
    'SEPTA (Philadelphia)'; 'Virginia Railway Express'};
systemCatLbls{3} = {'Amtrak'};
systemCatLbls(4:end) = {{'Urban & Regional'}, {'Urban & Intercity'}, {'Regional & Intercity'}, {'Urban, Regional, & Intercity'}};
end
numScale = numel(scaleCats);

% Define palettes (dark to light) for each scale
palettes = { ...
    [0.6,0,0],   [1,0.6,0.6]; ...  % Urban: dark red --> light red
    [0.4,0,0.6], [0.8,0.6,1]; ...  % Commuter: dark purple --> light purple
    [0,0,0.6],   [0.6,0.6,1]; ...       % National: dark blue --> light blue
    hex2rgb("#f1bb66"), hex2rgb("#f1bb66"); ... % Urban & Commuter
    hex2rgb("#efb04d"), hex2rgb("#efb04d");... % Urban & National
    hex2rgb("#e79f2e") , hex2rgb("#e79f2e"); ... % Commuter & National
    hex2rgb("#d08c22"), hex2rgb("#d08c22") % All 3 scales
};
% A regional ramp given in style (D65) replaces Rev1's purple
if nargin > 4 && isstruct(style) && isfield(style, "regional")
    palettes(2, :) = {style.regional(1, :), style.regional(2, :)};
end
% Inner colour of each category: the middle of its palette; outer
% colours: the palette spread over its systems
innerColors = zeros(numScale,3);
outerColors = cell(1,numScale);
for i = 1:numScale
    cDark = palettes{i,1};
    cLight= palettes{i,2};
    innerColors(i,:) = (cDark + cLight)/2;
    m = numel(systemCats{i});
    outerColors{i} = [ ...
        linspace(cDark(1),cLight(1),m)', ...
        linspace(cDark(2),cLight(2),m)', ...
        linspace(cDark(3),cLight(3),m)'  ...
    ];
end

% Create figure
if nargin < 2 || isempty(fig)
    figure;
else
    figure(fig)
end

if nargin > 2 && ~isempty(splt)
    subplot(splt)
end

axis equal off;
hold on;

% Radii definitions
rInner0 = 0;    rInner1 = 0.3;
rOuter0 = 0.35; rOuter1 = 1;

% Angles of the categories in proportion to their counts, from the
% positive x axis; scaleCatLbls names the scales as the paper does
% (Regional, Intercity)
totalNodes = sum(countsScale);
thetaInner = [0, cumsum(countsScale/totalNodes)*2*pi];
scaleCatLbls = {'Urban', 'Regional', 'Intercity', 'Urban & Regional', 'Urban & Intercity', 'Regional & Intercity', 'Urban, Regional, & Intercity'};
hTxtArr = cell(numScale,1);
% Plot inner ring: one slice per category, labelled with its name, count
% and share (white text on Intercity)
for i = 1:numScale
    % Layer counts: no slice and no label for an empty category, and no
    % inner label below 6% of the stations
    if layersPath && (countsScale(i) == 0 || countsScale(i) / totalNodes < 0.06)
        if countsScale(i) > 0
            t = linspace(thetaInner(i), thetaInner(i+1), 200);
            patch([rInner0*cos(t), fliplr(rInner1*cos(t))], ...
                [rInner0*sin(t), fliplr(rInner1*sin(t))], ...
                innerColors(i,:), 'EdgeColor','none');
        end
        continue
    end
    t = linspace(thetaInner(i), thetaInner(i+1), 200);
    % draw slice
    patch([rInner0*cos(t), fliplr(rInner1*cos(t))], ...
        [rInner0*sin(t), fliplr(rInner1*sin(t))], ...
        innerColors(i,:), 'EdgeColor','none');
    % label slice
    mid     = (thetaInner(i)+thetaInner(i+1))/2;
    xm      = (rInner0+rInner1)/2 * cos(mid);
    ym      = (rInner0+rInner1)/2 * sin(mid);
    pct     = countsScale(i)/totalNodes*100;
    lbl     = ["$\textbf{" + string(scaleCatLbls{i}) + "}$"; ...
        "$\mathbf{" + num2str(countsScale(i)) + " \textrm{ } (" + num2str(round(pct,1)) + "\%)}$"];
    lbl(1) = strrep(lbl(1), "&", "\&");
    if  string(scaleCats{i}) == "National"
        txtCol = "w";
    else
        txtCol = "k";
    end
    hTxt    = text(xm, ym, lbl, 'HorizontalAlignment','center', ...
        'Interpreter','latex', "Color", txtCol, 'FontSize', 16);
    hTxtArr{i} = hTxt;
    % ensure text is on top
    uistack(hTxt, 'top');
end

for ii = 1:numel(hTxtArr)
    if ~isempty(hTxtArr{ii})
        uistack(hTxtArr{ii}, 'top')
    end
end


% Handles of the outer labels (allocated larger than needed)
hTxtArr = cell(numScale*sum(cellfun(@(x) numel(x), countsSystem)),1);
hTxtIdx = 1;
% Layer counts: the outer slices labelled outside the ring (angle, label)
outside = struct("mid", {}, "lbl", {});

% Plot outer ring: each category's angle divided among its systems
% (white text on the LIRR, MARC and MBTA commuter slices and on the
% Baltimore urban slice)

for i = 1:numScale
    cumFrac = [0, cumsum(countsSystem{i}/countsScale(i))];
    for j = 1:numel(countsSystem{i})
        t0 = thetaInner(i) + cumFrac(j)*(thetaInner(i+1)-thetaInner(i));
        t1 = thetaInner(i) + cumFrac(j+1)*(thetaInner(i+1)-thetaInner(i));
        t  = linspace(t0, t1, 200);
        % draw slice
        patch([rOuter0*cos(t), fliplr(rOuter1*cos(t))], ...
              [rOuter0*sin(t), fliplr(rOuter1*sin(t))], ...
              outerColors{i}(j,:), 'EdgeColor','none');
        % label slice
        mid  = (t0 + t1)/2;
        xm   = (rOuter0+rOuter1)/2 * cos(mid);
        ym   = (rOuter0+rOuter1)/2 * sin(mid);
        pct  = countsSystem{i}(j)/totalNodes*100;
        lbl  = ["$\textbf{" + string(systemCatLbls{i}{j}) + "}$"; ...
                "$\mathbf{" + num2str(countsSystem{i}(j)) + " \textrm{ } (" + num2str(round(pct,1)) + "\%)}$"];
        lbl(1) = strrep(lbl(1), "&", "\&");
        % Layer counts: a long name on two lines, no wider than its slice
        if layersPath
            lbl = ["$\textbf{" + strrep(local_wrap(string(systemCatLbls{i}{j})), "&", "\&") + "}$"; lbl(2)];
        end
        % Layer counts: an empty slice gets no label, a small one a label
        % outside the ring (placed after the loop)
        if layersPath && (countsSystem{i}(j) == 0 || pct < 3)
            if countsSystem{i}(j) > 0
                outside(end + 1) = struct("mid", mid, "lbl", ...
                    strrep(string(systemCatLbls{i}{j}), "&", "\&") + ": " + countsSystem{i}(j) + ...
                    " (" + num2str(round(pct, 1)) + "\%)"); %#ok<AGROW>
            end
            continue
        end
        if any(string(systemCats{i}{j}) == ["LIRR", "MARC", "MBTA"]) && string(scaleCats{i}) == "Commuter"
            txtCol = "w";
        elseif string(systemCats{i}{j}) == "Baltimore" && string(scaleCats{i}) == "Urban"
            txtCol = "w";
        else
            txtCol = "k";
        end
         hTxt = text(xm, ym, lbl, 'HorizontalAlignment','center', ...
                     'Interpreter','latex', "Color", txtCol);
         hTxtArr{hTxtIdx} = hTxt;
        hTxtIdx = hTxtIdx + 1;
        uistack(hTxt, 'top');
    end
end

for ii = 1:numel(hTxtArr)
    if ~isempty(hTxtArr{ii})
        uistack(hTxtArr{ii}, 'top')
    end
end

% Layer counts: the small slices' labels outside the ring, right and left
% of the chart, each side sorted from top to bottom and spaced at least
% 0.085 apart, with a leader line from the slice's outer edge
if layersPath && ~isempty(outside)
    for side = [1, -1]
        s = outside(sign(cos([outside.mid])) == side | (cos([outside.mid]) == 0 & side == 1));
        if isempty(s)
            continue
        end
        [~, o] = sort(sin([s.mid]), "descend");
        s = s(o);
        y = 1.12 * sin([s.mid]);
        for q = 2:numel(y)
            y(q) = min(y(q), y(q - 1) - 0.085);
        end
        for q = 1:numel(s)
            x0 = rOuter1 * cos(s(q).mid);
            y0 = rOuter1 * sin(s(q).mid);
            xt = side * max(1.08, abs(1.05 * cos(s(q).mid)) + 0.06);
            plot([x0, xt - side * 0.015], [y0, y(q)], "-", Color=[0.4 0.4 0.4], LineWidth=0.5);
            if side == 1
                ha = "left";
            else
                ha = "right";
            end
            text(xt, y(q), "$\textbf{" + s(q).lbl + "}$", Interpreter="latex", ...
                HorizontalAlignment=ha, VerticalAlignment="middle", FontSize=9);
        end
    end
    xlim([-1.75, 1.75]); ylim([-1.15, 1.15]);
end

% Title (layer counts: stations, the paper's word)
if layersPath
    title('$\textbf{Stations by scale and system}$', 'Interpreter','latex', 'FontSize',14);
else
title('$\textbf{Node counts by scale and system}$', ...
      'Interpreter','latex', 'FontSize',14);
end

hold off;

end


function [scaleCats, countsScale, systemCats, countsSystem, systemCatLbls] = local_countLayers(net)
%LOCAL_COUNTLAYERS  Counts of the donut from the layer lists of net.
%   net is the network struct of loadNetwork.m (layers, member). The
%   outputs are those of the Rev1 branch above, for the same seven scale
%   categories: scaleCats (1-by-7 cell), countsScale (1-by-7 counts) and,
%   per category (1-by-7 cells), the outer ring's systemCats (system
%   names), countsSystem (counts) and systemCatLbls (labels). Each station
%   counts once, in the category that matches the set of its layers'
%   scales; a single-scale station counts under its layer if it serves one
%   layer, else in an "Interchanges" slice of its scale.
L = net.layers;
M = net.member;
nSt = size(M, 1);
scaleCats = {'Urban','Commuter','National'};
scCombs = nchoosek(scaleCats, 2);
combPairs = cellfun(@(x,y) {x,y}, scCombs(:,1), scCombs(:,2), "UniformOutput", false);
scaleCats = [scaleCats, combPairs', {scaleCats}];
% Each station's set of scales, sorted, and its number of layers
stScales = cell(nSt, 1);
for k = 1:nSt
    stScales{k} = sort(unique(L.scale(M(k,:))), 'descend');
end
nLayers = sum(M, 2);
numScale = numel(scaleCats);
countsScale = zeros(1, numScale);
systemCats = cell(1, numScale);
countsSystem = cell(1, numScale);
% Labels of the layers: the names of Table 1 (necNames tableName, D58),
% by scale and system
nmL = necNames().layers;
labelOf = @(sc, sy) arrayfun(@(s) nmL.tableName(nmL.scale == sc & nmL.system == s), sy);
% The scales as the paper names them, for the interchange slices
scaleWord = ["Urban", "Regional", "Intercity"];
systemCatLbls = cell(1, numScale);
for i = 1:numScale
    sci = sort(string(scaleCats{i}), 'descend');
    idx = cellfun(@(s) isequal(s(:), sci(:)), stScales);
    countsScale(i) = nnz(idx);
    if i <= 3
        % A single scale: one slice per layer, alphabetical by system,
        % with the stations of that layer only, then the interchanges
        layersI = find(L.scale == scaleCats{i});
        [systems, o] = sort(L.system(layersI));
        layersI = layersI(o);
        counts = arrayfun(@(k) nnz(idx & nLayers == 1 & M(:, k)), layersI).';
        lbl = labelOf(string(scaleCats{i}), systems);
        nInter = nnz(idx & nLayers > 1);
        if nInter > 0
            systems(end + 1) = "Interchanges"; %#ok<AGROW>
            lbl(end + 1) = scaleWord(i) + " interchanges"; %#ok<AGROW>
            counts(end + 1) = nInter; %#ok<AGROW>
        end
        systemCats{i} = cellstr(systems);
        countsSystem{i} = counts;
        systemCatLbls{i} = cellstr(lbl);
    else
        % A combination: one slice
        if numel(sci) == 2
            systemCats{i} = {strjoin(scaleCats{i}, ' & ')};
        else
            systemCats{i} = {'Urban, Regional, & Intercity'};
        end
        countsSystem{i} = countsScale(i);
    end
end
systemCatLbls(4:end) = {{'Urban & Regional'}, {'Urban & Intercity'}, {'Regional & Intercity'}, {'Urban, Regional, & Intercity'}};
end


function s = local_wrap(s)
%LOCAL_WRAP  A name of more than 12 characters broken at the space
%   nearest its middle into two lines (a 2-by-1 string); a shorter name,
%   or one without a space, unchanged.
if strlength(s) <= 12 || ~contains(s, " ")
    return
end
pos = strfind(s, " ");
[~, q] = min(abs(pos - strlength(s) / 2));
s = [extractBefore(s, pos(q)); extractAfter(s, pos(q))];
end