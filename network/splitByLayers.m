function [S, paramsS, G, keys] = splitByLayers(G, params)
%SPLITBYLAYERS  Rail layers of the NEC station graph, from its layer lists.
%
%   [S, paramsS] = SPLITBYLAYERS(G, params) returns one subgraph per rail
%   layer (urban, regional or intercity system), in the same order and with
%   the same paramsS structure as splitByScaleSys.m. Station and link
%   memberships are read from G.Nodes.layers and G.Edges.layers, written by
%   fixBosWashGraph_24Oct2026.m, instead of being inferred from the
%   scale-by-system cross-product and the hard-coded lists of foreign links
%   in splitByScaleSys.m. The graphs of 24 October 2026 and later
%   (BosWash_graph_24Oct2026.mat, _27Oct2026 and _04Nov2026) hold these
%   lists.
%
%   [S, paramsS, G] = SPLITBYLAYERS(G, params) also returns G with the node
%   variables scaleSysPair (n-by-1 cell: the layer keys of each station)
%   and pairIndex (layer index of single-layer stations, 0 otherwise). They
%   are added after the split, so the subgraphs S{k} do not carry them;
%   splitByScaleSys.m adds variables of these names before its split, with
%   scaleSysPair n-by-2 (the scale and system lists).
%
%   [S, paramsS, G, keys] = SPLITBYLAYERS(G, params) also returns the K-by-1
%   layer keys "<scale>|<system>" of S, as written in G.Nodes.layers.
%
%   If G has no layer lists (the Rev1 graph BosWash_graph_21Jun2026.mat),
%   the call is passed on to splitByScaleSys(G, params) unchanged, with the
%   warning splitByLayers:noLayers, so that loadNetwork.m and buildPEG.m
%   call this function for every graph. The keys of such a split are read
%   from the stations of each layer that have one scale and one system: in
%   splitByScaleSys.m they define the layer's (scale, system) pair.
%
% -------------------------------------------------------------------------
% INPUTS
% -------------------------------------------------------------------------
%   G       MATLAB graph of the NEC with
%             G.Nodes.layers  cell; entry i is a string column of the layer
%                             keys "<scale>|<system>" serving station i
%             G.Edges.layers  cell; entry e lists the layers operating link e
%                             (empty for pedestrian bridge links)
%           Memberships are read from these lists only (tracker row 19);
%           the node variables system and scale are read only to name the
%           layers of a graph without them (splitByScaleSys.m).
%   params  Optional struct, as passed to splitByScaleSys.m. Every field is
%           copied to each paramsS(k); the fields betweenness, rwBetweenness,
%           degree, closeness, efficiencyDelta and domirank, if present, must
%           hold a vector .NoN over the stations of G, which is restricted to
%           the stations of layer k. Default: struct().
%
% -------------------------------------------------------------------------
% OUTPUTS
% -------------------------------------------------------------------------
%   S        K-by-1 cell array of graphs. S{k} contains the stations of
%            layer k (in G's node order) and exactly the links whose
%            Edges.layers include layer k. A link between two stations of
%            layer k that belongs to another layer (e.g. an Amtrak link
%            between two shared stations) is therefore not in S{k}. The
%            edge variable hubEnds is true where both end stations are
%            interchanges (stations in more than one layer), as in
%            splitByScaleSys.m.
%   paramsS  1-by-K struct array: params with numNodes and G set to S{k}
%            and the .NoN vectors listed above restricted to layer k.
%   G        Input graph; with Nodes.scaleSysPair and Nodes.pairIndex added
%            when the third output is requested.
%   keys     K-by-1 string array, the layer keys of S.
%
% -------------------------------------------------------------------------
% LAYER ORDER
% -------------------------------------------------------------------------
%   Layers are sorted by lower-case (scale, system), the order produced by
%   splitByScaleSys.m and the order of necNames().layers, which
%   loadNetwork.m checks:
%     1-8   Commuter: CT Line, LIRR, MARC, MBTA, MetroNorth, NJT,
%           Philadelphia (SEPTA Regional Rail), VRE
%     9     National: Amtrak
%     10-15 Urban: Baltimore, MBTA, NYC, PATH, Philadelphia (SEPTA Metro),
%           WMATA
%
% -------------------------------------------------------------------------
% ERRORS
% -------------------------------------------------------------------------
%   splitByLayers:stationWithoutLayer  a station with an empty layer list
%   splitByLayers:badKey            a layer key not of the form
%                                   "<scale>|<system>"
%   splitByLayers:unknownEdgeLayer  a link layer that no station has
%   splitByLayers:linkLayer         a link lists a layer that one of its end
%                                   stations lacks
%   splitByLayers:missingLink       a link of layer k is not found in its
%                                   subgraph (internal check)
%   splitByLayers:layerKey          without layer lists, with four outputs:
%                                   the one-system stations of a layer do
%                                   not share one (scale, system) pair
%
% See also FIXBOSWASHGRAPH_24OCT2026, SPLITBYSCALESYS, LOADNETWORK, NECNAMES,
%          SUBGRAPH.

% --- 0. Inputs --------------------------------------------------------------
if nargin < 2 || isempty(params)
    params = struct();
end
nodeVars = string(G.Nodes.Properties.VariableNames);
edgeVars = string(G.Edges.Properties.VariableNames);

% Graphs without explicit layers (Rev1 data): use the original function,
% with a warning.
if ~ismember("layers", nodeVars) || ~ismember("layers", edgeVars)
    warning("splitByLayers:noLayers", ...
        "G has no Nodes.layers/Edges.layers; calling splitByScaleSys(G, params) instead.");
    if nargout >= 3
        [S, paramsS, G] = splitByScaleSys(G, params);
    else
        [S, paramsS] = splitByScaleSys(G, params);
    end
    if nargout >= 4
        keys = local_atomicKeys(S);
    end
    return
end

n = numnodes(G);
m = numedges(G);

% --- 1. Layer keys of every station and link ----------------------------------
% Each entry becomes a string column; empty entries become 0-by-1.
nodeKeys = cellfun(@local_keys, G.Nodes.layers, 'UniformOutput', false);
edgeKeys = cellfun(@local_keys, G.Edges.layers, 'UniformOutput', false);
if any(cellfun(@isempty, nodeKeys))
    error("splitByLayers:stationWithoutLayer", "Every station needs at least one layer; none at: %s", ...
        strjoin(string(G.Nodes.Name(cellfun(@isempty, nodeKeys))), "; "));
end

% --- 2. Layer order, as in splitByScaleSys.m -------------------------------------
% splitByScaleSys sorts the lower-case (scale, system) pairs with
% unique(..., "rows"); sortrows on the same lower-case pairs gives the same
% order.
keys  = unique(vertcat(nodeKeys{:}));                 % distinct layer keys
parts = split(keys, "|");                             % K-by-2: scale, system
if size(parts, 2) ~= 2
    error("splitByLayers:badKey", "Layer keys must have the form ""<scale>|<system>"".");
end
[~, order] = sortrows(lower(parts));
keys = keys(order);
K = numel(keys);

% --- 3. Membership matrices ------------------------------------------------------
% Mn(i,k): station i is in layer k.  Me(e,k): link e belongs to layer k.
Mn = false(n, K);
Me = false(m, K);
for k = 1:K
    Mn(:, k) = cellfun(@(x) any(x == keys(k)), nodeKeys);
    Me(:, k) = cellfun(@(x) any(x == keys(k)), edgeKeys);
end
unknown = setdiff(vertcat(edgeKeys{:}), keys);
if ~isempty(unknown)
    error("splitByLayers:unknownEdgeLayer", "Link layer(s) that no station has: %s", strjoin(unknown, ", "));
end
% A link may only belong to layers of both of its end stations.
[sE, tE] = findedge(G);
bad = find(any(Me & ~(Mn(sE, :) & Mn(tE, :)), 2));
if ~isempty(bad)
    error("splitByLayers:linkLayer", "Link %s -- %s lists a layer that an end station lacks.", ...
        G.Edges.EndNodes{bad(1), 1}, G.Edges.EndNodes{bad(1), 2});
end

% Interchanges, for the hubEnds flag: stations in more than one layer.
% splitByScaleSys.m marks the stations whose system or scale entry is a cell
% array of more than one element; on the graphs of 24 Oct, 27 Oct and
% 4 Nov 2026 the two rules mark the same stations (tracker row 19, which
% reads memberships from the layer lists only).
multiLabel = sum(Mn, 2) > 1;

% --- 4. One subgraph per layer -----------------------------------------------------
S = cell(K, 1);
for k = 1:K
    include = Mn(:, k);                               % stations of layer k
    Sk = subgraph(G, find(include));                  % all links among them, G order
    % Keep only the links of layer k: find them in Sk by their end names
    % and remove every other link (as splitByScaleSys removes foreign links).
    eG  = find(Me(:, k));
    eSk = findedge(Sk, G.Edges.EndNodes(eG, 1), G.Edges.EndNodes(eG, 2));
    if any(eSk == 0)
        error("splitByLayers:missingLink", "A link of layer %s was not found in its subgraph.", keys(k));
    end
    Sk = rmedge(Sk, setdiff((1:numedges(Sk)).', eSk));
    % hubEnds: both end stations are multi-label interchanges.
    [~, gIdx] = ismember(string(Sk.Nodes.Name), string(G.Nodes.Name));
    [s, t] = findedge(Sk);
    Sk.Edges.hubEnds = multiLabel(gIdx(s)) & multiLabel(gIdx(t));
    S{k} = Sk;

    % Parameter struct of layer k (same fields and rules as splitByScaleSys).
    pk = params;
    pk.numNodes = numnodes(Sk);
    pk.G = Sk;
    for f = ["betweenness", "rwBetweenness", "degree", "closeness", "efficiencyDelta", "domirank"]
        if isfield(pk, f)
            pk.(f).NoN = pk.(f).NoN(include);
        end
    end
    if k == 1
        paramsS = pk;
    else
        paramsS = [paramsS, pk]; %#ok<AGROW> 15 layers; fields follow params
    end
end

% --- 5. Optional third output ------------------------------------------------------
if nargout >= 3
    G.Nodes.scaleSysPair = nodeKeys;
    pairIndex = zeros(n, 1);
    single = sum(Mn, 2) == 1;
    [~, kk] = max(Mn(single, :), [], 2);
    pairIndex(single) = kk;
    G.Nodes.pairIndex = pairIndex;
end
end


function v = local_keys(x)
%LOCAL_KEYS  Layer-list entry (string, cellstr, char or empty) as a string column.
%   x is one entry of G.Nodes.layers or G.Edges.layers; v holds its
%   nonempty keys, 0-by-1 for an empty entry.
if isempty(x)
    v = strings(0, 1);
else
    v = string(x);
    v = v(:);
    v = v(strlength(v) > 0);
end
end


function keys = local_atomicKeys(S)
%LOCAL_ATOMICKEYS  Keys "<scale>|<system>" of the layers of a splitByScaleSys
%   split. splitByScaleSys.m makes one layer per (scale, system) pair of the
%   stations whose scale and system entries each hold one value, so those
%   stations of S{k} all carry the pair of layer k (compared case-
%   insensitively there, kept in the case of G here). S is the K-by-1
%   cell of layer subgraphs; keys is K-by-1 string.
K = numel(S);
keys = strings(K, 1);
for k = 1:K
    sc = cellfun(@local_keys, S{k}.Nodes.scale,  "UniformOutput", false);
    sy = cellfun(@local_keys, S{k}.Nodes.system, "UniformOutput", false);
    atomic = cellfun(@isscalar, sc) & cellfun(@isscalar, sy);
    pairs = unique([vertcat(sc{atomic}), vertcat(sy{atomic})], "rows", "stable");
    if size(unique(lower(pairs), "rows"), 1) ~= 1
        error("splitByLayers:layerKey", ...
            "Layer %d has no single (scale, system) pair among its one-system stations.", k);
    end
    keys(k) = pairs(1, 1) + "|" + pairs(1, 2);
end
end
