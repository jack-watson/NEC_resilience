function net = loadNetwork(cfg)
%LOADNETWORK  Load the NEC station graph, its rail layers and its ridership.
%
%   net = LOADNETWORK(cfg) reads the graph file cfg.graphFile (necConfig)
%   and prepares it as bosWashMain.m Sections 1, 2 and 4 did. It is the
%   first step of the pipeline (runPipeline.m, NEC_main.m Section 1) and
%   replaces initBosWashGraph.m (this file, renamed in tracker row 18).
%
%   net = LOADNETWORK(graphFile) does the same with the settings of the
%   rev2 preset for every other field, e.g.
%       net = loadNetwork(fullfile("data", "BosWash_graph_21Jun2026.mat"));
%   net = LOADNETWORK() uses the rev2 preset.
%
% INPUT
%   cfg   configuration (necConfig), of which the step reads
%           graphFile            .mat file holding the graph G; a relative
%                                path is taken from the repository root
%           edgeWeights          costs of G: "segment" or "haversine"
%           efficiencyWeights    costs of Geff: "haversine" or "segment"
%           ridership.connected  "sum" or "largest" (ridershipVectors.m)
%
% OUTPUT  net, the network part of the run state R:
%   file        graph file, as read (absolute path)
%   Ghav        G with the edge weights of Rev1's loader: haversine edge
%               length (addEdgeDistances.m), rescaled to [1, 2]. This is
%               what initBosWashGraph returned and what bosWashMain.m
%               stored as params.G. tripDemand.m's first stage uses it
%               under cfg.gravity.firstStage = "haversine" (D44).
%   G           analysis graph: Ghav with Weight = rescale(segment_km, 1, 2)
%               for cfg.edgeWeights = "segment" (both presets), or Ghav
%               itself for "haversine"
%   Geff        graph whose weights the connected-lens efficiency loss uses
%               (cfg.efficiencyWeights): Ghav for "haversine", as Rev1 ran it,
%               or G for "segment" (decision D18)
%   N0          number of stations of the intact graph; the denominator
%               N0*(N0-1) of every corridor efficiency
%   S           K-by-1 cell of layer subgraphs of G, stations in G order:
%               splitByLayers.m, which calls splitByScaleSys.m for a graph
%               without layer lists (the Rev1 graph)
%   layers      K-row table from necNames, in the order of S, with nStations
%   stationIdx  K-by-1 cell: indices in G of the stations of S{k}, in S{k} order
%   member      N0-by-K logical: station i belongs to layer k
%   rshp        N0-by-1 connected-lens ridership under the rule
%               cfg.ridership.connected (ridershipVectors.m, D17; tracker
%               row 27): the station totals G.Nodes.rshp for "sum" (on the
%               harmonized graphs, the sum over the station's systems); for
%               "largest", each multi-system station's largest system value.
%               G.Nodes.rshp itself is not changed.
%   ridership   what ridershipVectors.m reports: the rule, the stations it
%               changes and the boardings it removes
%   rshpLayer   K-by-1 cell: ridership of the stations of S{k} in layer k,
%               from column layers.rshpVar(k), missing values kept as NaN;
%               the isolated lens, which neither rule changes
%   fieldsMatchLayers  true if every station's scale and system fields name
%               exactly the scales and systems of its layers (graphs with
%               layer lists only; empty otherwise). Code that still reads
%               G.Nodes.scale or G.Nodes.system then sees the memberships
%               of splitByLayers (tracker row 19). A mismatch gives the
%               warning loadNetwork:fieldsDisagree.
%
% ERRORS
%   loadNetwork:noFile, loadNetwork:noGraph   no graph file, or no graph
%               named G in it
%   loadNetwork:edgeWeights, loadNetwork:efficiencyWeights   an unknown
%               weight setting
%   loadNetwork:layers   the layers are not the 15 of necNames, in its order
%   loadNetwork:stationOrder   the stations of a layer are not in G order
%   ridershipVectors:inconsistent   "largest" on a graph whose station
%               totals are not the sums of its system values (the Rev1
%               graph)
%
% See also NECCONFIG, SPLITBYLAYERS, NECNAMES, RUNPIPELINE, BUILDREPRESENTATION,
%          ADDEDGEDISTANCES, RIDERSHIPVECTORS.

% Rev1 loader: initBosWashGraph.m (this file's history).

% --- 0. Settings: the rev2 preset without cfg; a file name sets graphFile ---
% root is the repository root; necPaths(Add=false) leaves the path as it is.
if nargin < 1 || isempty(cfg)
    cfg = necConfig("rev2");
elseif ~isstruct(cfg)
    cfg = necConfig("rev2", "graphFile", string(cfg));
end
root = necPaths(Add=false);

% --- 1. Graph file; a relative path is taken from the repository root ------
file = string(cfg.graphFile);
if ~local_isAbsolute(file)
    file = fullfile(root, file);
end
if ~isfile(file)
    error("loadNetwork:noFile", "Graph file not found: %s", file);
end
B = load(file, "G");
if ~isfield(B, "G") || ~isa(B.G, "graph")
    error("loadNetwork:noGraph", "%s holds no graph named G.", file);
end
G = B.G;

% --- 2. Edge weights, as initBosWashGraph.m and bosWashMain.m Section 2 -------
% Rev1's loader: haversine edge length, rescaled to [1, 2].
G = addEdgeDistances(G, "lat", "lon", "Weight");
G.Edges.Weight = rescale(G.Edges.Weight, 1, 2);
Ghav = G;
% Analysis costs (cfg.edgeWeights): rail-segment lengths rescaled to [1, 2],
% or the haversine weights of Ghav.
switch cfg.edgeWeights
    case "segment"
        G.Edges.Weight = rescale(G.Edges.segment_km, 1, 2);
    case "haversine"
        % keep Ghav's weights
    otherwise
        error("loadNetwork:edgeWeights", "Unknown edgeWeights ""%s"".", cfg.edgeWeights);
end
% Costs of the connected-lens efficiency loss (cfg.efficiencyWeights)
switch cfg.efficiencyWeights
    case "haversine"
        Geff = Ghav;       % as Rev1 ran it: params.G kept the loader's weights
    case "segment"
        Geff = G;          % D18
    otherwise
        error("loadNetwork:efficiencyWeights", "Unknown efficiencyWeights ""%s"".", cfg.efficiencyWeights);
end

% --- 3. Layers -----------------------------------------------------------------
% splitByLayers.m returns the layer subgraphs and their keys. For a graph
% without layer lists it warns and calls splitByScaleSys.m; the warning is
% off for the call, and clearing cleanup restores its state.
hasLayers = ismember("layers", string(G.Nodes.Properties.VariableNames));
warnState = warning("off", "splitByLayers:noLayers");   % the Rev1 graph has no layer lists
cleanup = onCleanup(@() warning(warnState));
[S, ~, ~, keys] = splitByLayers(G, struct());
clear cleanup
% The layers must be the 15 of necNames, in its order, and the stations of
% each a subset of G in G order (stationIdx, member).
names = necNames();
L = names.layers;
K = numel(S);
if K ~= height(L) || ~isequal(lower(keys(:)), lower(L.key))
    error("loadNetwork:layers", ...
        "The layers of %s are not the 15 NEC layers in the order of necNames: %s", ...
        file, strjoin(keys, ", "));
end
N0 = numnodes(G);
stationIdx = cell(K, 1);
member = false(N0, K);
for k = 1:K
    stationIdx{k} = findnode(G, S{k}.Nodes.Name);
    if any(stationIdx{k} == 0) || ~issorted(stationIdx{k})
        error("loadNetwork:stationOrder", "Layer %d: stations are not a subset of G in G order.", k);
    end
    member(stationIdx{k}, k) = true;
end
L.nStations = cellfun(@numnodes, S);

% --- 4. Ridership ---------------------------------------------------------------
% Isolated lens: each layer's own values. Connected lens: the station totals,
% or the complete-overlap bound at multi-system stations (D17).
rshpLayer = cell(K, 1);
for k = 1:K
    rshpLayer{k} = double(S{k}.Nodes.(L.rshpVar(k)));
end
[rshp, ridership] = ridershipVectors(struct("G", G, "stationIdx", {stationIdx}, ...
    "rshpLayer", {rshpLayer}, "layers", L), cfg.ridership.connected);

% --- 5. Scale and system fields against the layer lists -------------------------
% Graphs with layer lists only (tracker row 19).
fieldsMatch = [];
if hasLayers
    fieldsMatch = local_fieldsMatchLayers(G);
    if ~fieldsMatch
        warning("loadNetwork:fieldsDisagree", ...
            "The scale or system field of some stations does not name the scales and systems of their layers.");
    end
end

% --- 6. The network part of the run state ----------------------------------------
net = struct("file", file, "Ghav", Ghav, "G", G, "Geff", Geff, "N0", N0, ...
    "S", {S}, "layers", L, "stationIdx", {stationIdx}, "member", member, ...
    "rshp", rshp, "ridership", ridership, "rshpLayer", {rshpLayer}, ...
    "fieldsMatchLayers", fieldsMatch);
end


function tf = local_fieldsMatchLayers(G)
%LOCAL_FIELDSMATCHLAYERS  True if, for every station, the set of scales in
%   G.Nodes.scale and the set of systems in G.Nodes.system equal the scales
%   and systems of its layer keys (case-insensitive). G holds the layer
%   lists G.Nodes.layers; tf is false at the first station that differs or
%   whose keys are not of the form "<scale>|<system>".
tf = true;
for i = 1:numnodes(G)
    keys = local_str(G.Nodes.layers{i});
    parts = split(keys, "|", 2);
    if size(parts, 2) ~= 2
        tf = false;
        return
    end
    sameScale = isequal(unique(lower(parts(:, 1))), unique(lower(local_str(G.Nodes.scale{i}))));
    sameSystem = isequal(unique(lower(parts(:, 2))), unique(lower(local_str(G.Nodes.system{i}))));
    if ~(sameScale && sameSystem)
        tf = false;
        return
    end
end
end


function v = local_str(x)
%LOCAL_STR  A char, string or cell entry as a string column.
%   Empty texts are dropped.
if ischar(x)
    v = string(x);
else
    v = string(x);
    v = v(:);
end
v = v(strlength(v) > 0);
end


function tf = local_isAbsolute(p)
%LOCAL_ISABSOLUTE  True for "C:\...", "\\server\..." or "/..." paths: p is
%   a char vector or string scalar, tf a logical scalar.
p = char(p);
tf = ~isempty(regexp(p, '^([A-Za-z]:[\\/]|[\\/])', 'once'));
end
