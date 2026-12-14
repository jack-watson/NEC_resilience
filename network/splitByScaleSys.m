function [S, paramsS, G] = splitByScaleSys(G, params)
%SPLITBYSCALESYS  Rev1's rail layers, from the scale and system fields of G.
%
%   [S, paramsS] = SPLITBYSCALESYS(G, params) splits the NEC station graph G
%   into one subgraph per (scale, system) pair: the rail layers of Rev1
%   (bosWashMain.m Section 4). Each entry of G.Nodes.scale and
%   G.Nodes.system is a char vector or string (one value) or a cell array of
%   them (a station of several scales or systems); values are compared in
%   lower case.
%     - A layer is made for every (scale, system) pair that a station with
%       one scale and one system carries.
%     - Station i belongs to layer (s, sys) when its scale list includes s
%       and its system list includes sys. A station with several scales and
%       several systems thus joins every pair of the cross product, also
%       pairs it does not serve (buildPEG.m flags such memberships as
%       suspectPhantom).
%     - S{k} is the subgraph of G on the stations of layer k, in G order.
%       It keeps every G edge between them, so the edges of other systems
%       that join two stations of the layer (express links, for instance)
%       are then removed by hard-coded lists, given by layer position k for
%       the 15 NEC layers (see LAYER ORDER).
%   Each S{k} gets the edge variable hubEnds, true where the scale or system
%   entry of each end station is a cell array of two or more values (both
%   ends are interchanges).
%
%   [S, paramsS, G] = SPLITBYSCALESYS(G, params) also adds two node
%   variables to G before the split, so that every S{k} carries them too:
%     scaleSysPair  n-by-2 cell: the lower-case scale list and system list
%                   of each station (string columns)
%     pairIndex     n-by-1: the layer index k of a station with one scale
%                   and one system, 0 for the other stations
%
%   splitByLayers.m calls this function for a graph without layer lists:
%   the Rev1 graph of 21 June 2026, on which the rev1 preset reproduces
%   Rev1. The graphs of 24 October 2026 and later list the layers of every
%   station and link, and splitByLayers.m reads those lists instead.
%
% INPUT
%   G       graph of the NEC stations with node variables Name, scale and
%           system
%   params  struct copied to every paramsS(k). The fields betweenness,
%           rwBetweenness, degree, closeness, efficiencyDelta and domirank,
%           if present, hold a vector .NoN over the stations of G, which is
%           restricted to the stations of layer k.
%
% OUTPUT
%   S        P-by-1 cell of graphs, one per (scale, system) pair, in the
%            order of the sorted lower-case pairs (unique(..., "rows"))
%   paramsS  1-by-P struct array: params with numNodes and G set to S{k}
%            and the .NoN vectors restricted to layer k
%   G        the input graph; with the two node variables above when the
%            third output is requested
%   If no station has one scale and one system, S is {} and paramsS is not
%   assigned, so a call that requests paramsS stops with an error.
%
% LAYER ORDER
%   For the NEC the sorted pairs are the 15 layers of necNames().layers:
%     1-8    Commuter: CT Line, LIRR, MARC, MBTA, MetroNorth, NJT,
%            Philadelphia (SEPTA Regional Rail), VRE
%     9      National: Amtrak
%     10-15  Urban: Baltimore, MBTA, NYC, PATH, Philadelphia (SEPTA Metro),
%            WMATA
%   The lists of edges to remove (edgesToRm) follow this order.
%
% See also SPLITBYLAYERS, LOADNETWORK, BUILDPEG, NECNAMES, SUBGRAPH.

% --- 1. Scale and system lists of every station, in lower case -------------
n            = numnodes(G);
nodeScales   = cell(n,1);
nodeSystems  = cell(n,1);

for i = 1:n
    nodeScales{i}  = toStringVec(G.Nodes.scale{i});
    nodeSystems{i} = toStringVec(G.Nodes.system{i});
end

% --- 2. Layers: the pairs of the stations with one scale and one system ----
% unique sorts the pairs, which sets the layer order (see LAYER ORDER).
atomicPairs = cell(n,2);
hasScalarPair = false(n,1);

for i = 1:n
    atomicPairs{i,1} = nodeScales{i};
    atomicPairs{i,2} = nodeSystems{i};
    if isscalar(nodeScales{i}) && isscalar(nodeSystems{i})
        hasScalarPair(i) = true;
    end
end

[pairs, ~, pidx] = unique(string(atomicPairs(hasScalarPair,:)), "rows");   % P-by-2 string array, sorted
if isempty(pairs)
    S = {};   % nothing to split
    return
elseif nargout >= 3
    % Third output: the lists and the layer index go into G before the
    % split, so that every S{k} carries them as well.
    G.Nodes.scaleSysPair = atomicPairs;
    G.Nodes.pairIndex = zeros(n,1);
    G.Nodes.pairIndex(hasScalarPair) = pidx;
end

% --- 3. Edges of other systems to remove from each layer -------------------
% subgraph keeps every G edge between two stations of a layer, including the
% edges of other systems (express links that skip the layer's stops, for
% instance). Each list names such edges by their end stations, one row per
% edge, numbered by layer position k.
% 1. CT Rail
e2rmCTR = ["Bridgeport", "New Haven"; "Old Saybrook", "New Haven"; "Bridgeport", "Stamford"];

% 2. LIRR: none

% 3. MARC
e2rmMARC = ["Martinsburg", "Harpers Ferry"; "Harpers Ferry", "Rockville"; "Union Station, Washington, DC", "Rockville";...
    "Penn Station, Baltimore", "BWI Airport"; "BWI Airport", "New Carrollton"; "Penn Station, Baltimore", "Aberdeen"];

% 4. MBTA Commuter Rail: none

% 5. Metro-North
e2rmMNR = ["Croton-Harmon", "Poughkeepsie"; "Croton-Harmon", "Yonkers"; "New Rochelle", "Stamford"; "Stamford", "South Norwalk";...
    "Stamford", "Bridgeport"; "South Norwalk", "Bridgeport"; "Bridgeport", "New Haven"];

% 6. NJ Transit
e2rmNJT = ["Trenton", "Princeton Junction"; "Princeton Junction", "New Brunswick"; "New Brunswick", "Metropark";...
    "Metropark", "Liberty International"; "Penn Station Newark", "Penn Station NYC"];

% 7. SEPTA Regional
e2rmSEPR = ["Trenton", "Cornwells Heights"; "Cornwells Heights", "North Philadelphia"; "Trenton", "Princeton Junction";...
    "30th St", "Wilmington"; "Wilmington", "Newark, DE"];


% 8. VRE
e2rmVRE = ["Quantico", "Woodbridge"; "Quantico", "Fredericksburg"; "Woodbridge", "Alexandria"; ...
    "Backlick Road_ 723", "Burke Centre_ 724"; "Alexandria", "Union Station, Washington, DC"];

% 9. Amtrak: none

% 10. Baltimore MTA
e2rmBMR = ["Cherry Hill Light Rail Station_ 1518", "Mt Vernon Light Rail Station_ 1503"; "Camden Yards", "Penn Station, Baltimore"];

% 11. MBTA Subway
e2rmTSub = ["Braintree", "Quincy Center"; "Quincy Center", "JFK UMass"; "JFK UMass", "South Station"; "South Station", "Back Bay";...
    "Back Bay", "Ruggles"; "Forest Hills", "Ruggles"; "North Station", "Porter Square"; "North Station", "Malden Center"];

% 12. NYC Subway
e2rmNYC = ["Penn Station NYC", "Woodside"; "Grand Central Station", "125th St"; "Atlantic Ave/Barclays Center", "Nostrand Ave";...
    "Nostrand Ave", "Broadway"; "Broadway", "Jamaica"; "Forest Hills, NY", "Woodside"; "Woodside", "Hunters Point"];

% 13. PATH
e2rmPATH = ["Penn Station Newark", "Hoboken"];

% 14. SEPTA Metro (15th St - 30th St is listed in both directions)
e2rmSEPM = ["30th St", "Pennsauken"; "15th St", "30th St"; "30th St", "15th St"];

% 15. DC Metro
e2rmDCM = ["Alexandria", "Franconia/Springfield"; "Alexandria", "Crystal City"; "Crystal City", "L'Enfants Plaza";...
    "Union Station, Washington, DC", "Alexandria"; "Union Station, Washington, DC", "L'Enfants Plaza"; "Union Station, Washington, DC", "New Carrollton";...
    "Silver Springs", "Union Station, Washington, DC"; "Union Station, Washington, DC", "Rockville"];

% One entry per layer, in the order of LAYER ORDER; [] where none
edgesToRm = {e2rmCTR, [], e2rmMARC, [], e2rmMNR, e2rmNJT, e2rmSEPR, e2rmVRE, [], e2rmBMR, e2rmTSub, e2rmNYC, e2rmPATH, e2rmSEPM, e2rmDCM};


% --- 4. One subgraph per layer --------------------------------------------

S = cell(size(pairs,1),1);

for k = 1:size(pairs,1)
    scale_k = pairs{k,1};
    syst_k  = pairs{k,2};
    % Stations of layer k: scale list includes scale_k, system list
    % includes syst_k (the cross-product rule of the help text)
    include = false(n,1);
    for i = 1:n
        include(i) = any(nodeScales{i}  == scale_k) && ...
            any(nodeSystems{i} == syst_k);
    end
    % Every G edge among the stations, in G order; hubEnds is set in step 5
    Sk = subgraph(G, find(include));
    Sk.Edges.hubEnds = false(height(Sk.Edges),1);

    % Remove the listed edges of other systems (step 3)
    e2rmk = edgesToRm{k};
    if ~isempty(e2rmk)
        stk = reshape(findnode(Sk, e2rmk), size(e2rmk));
        Sk = rmedge(Sk, findedge(Sk, stk(:,1), stk(:,2)));
    end
    S{k} = Sk;
    % Parameters of layer k: params with numNodes and G of S{k}, and the
    % station vectors .NoN of the metrics restricted to its stations
    pk = params;
    pk.numNodes = height(S{k}.Nodes);
    pk.G = S{k};
    if isfield(pk, "betweenness")
        pk.betweenness.NoN = pk.betweenness.NoN(include);
    end
    if isfield(pk, "rwBetweenness")
        pk.rwBetweenness.NoN = pk.rwBetweenness.NoN(include);
    end
    if isfield(pk, "degree")
        pk.degree.NoN =  pk.degree.NoN(include);
    end
    if isfield(pk, "closeness")
        pk.closeness.NoN =  pk.closeness.NoN(include);
    end
    if isfield(pk, "efficiencyDelta")
        pk.efficiencyDelta.NoN = pk.efficiencyDelta.NoN(include);
    end
    if isfield(pk, "domirank")
        pk.domirank.NoN = pk.domirank.NoN(include);
    end
    if k == 1
        paramsS = pk;
    else
        paramsS = [paramsS, pk]; %#ok<AGROW> 15 layers; Rev1 code, kept as run
    end
end

% --- 5. hubEnds: both end stations are interchanges ----------------------
% An end station is an interchange when its raw system or scale entry is a
% cell array of two or more values (a cell array of one value is not).
for k = 1:numel(S)
    Sk = S{k};
    for ki = 1:height(Sk.Edges)
        eki = Sk.Edges(ki,:);
        nski = findnode(Sk, eki.EndNodes);
        Tnski = Sk.Nodes(nski,:);

        if all(cellfun(@(x,y) (iscell(x) && ~isscalar(x)) || (iscell(y) && ~isscalar(y)), Tnski.system, Tnski.scale)) % if both EndNodes are interscale hubs connecting systems k, kj1, kj2...
            Sk.Edges.hubEnds(ki) = true;
        else
            Sk.Edges.hubEnds(ki) = false;
        end
    end
    S{k} = Sk;
end


end


function vec = toStringVec(val)
%TOSTRINGVEC  One scale or system entry as a lower-case string vector.
%   A cell array gives one element per value, as a column; a char vector or
%   a string scalar gives one element.
    if iscell(val)
        vec = lower(string(val(:)));   % cell --> column string array
    else
        vec = lower(string(val));      % char or string scalar
    end
end

