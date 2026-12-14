function [H, peg] = buildPEG(G, tau, opts)
%BUILDPEG  Platform-expanded L-space graph (PEG) of the NEC station graph.
%
%   [H, peg] = BUILDPEG(G, tau) expands the single-layer L-space station
%   graph G into a multilayer L-space graph H. Every station becomes one
%   "platform" node per rail system (layer) that serves it; each system's
%   consecutive-stop edges are copied onto that system's platforms; and the
%   platforms of each station are joined by transfer edges of cost tau.
%   Changing systems therefore costs tau, which the consolidated graph G
%   cannot represent (comment 3), and one system can be removed
%   from a shared station by deleting a single platform node (comment 4).
%
%   [H, peg] = BUILDPEG(G, tau, Name=Value) sets the options listed below.
%
%   The PEG stays in L-space at platform resolution. Merging the platforms
%   of each station (contracting the transfer edges) returns G exactly, so
%   station adjacency, connected components and whole-station GCC are the
%   same as in G; tau changes path costs only. At tau = 0 every
%   station-to-station distance on H equals the distance on G, which
%   peg.validation checks.
%
% -------------------------------------------------------------------------
% CONSTRUCTION
% -------------------------------------------------------------------------
%   Layer      One per layer subgraph S{k} of splitByLayers.m (the layer
%              lists of the graphs of 24 Oct 2026 and later) or, for the
%              Rev1 graph, of splitByScaleSys.m (one per (scale, system)
%              pair), labelled by its (scale, system) pair, e.g.
%              "Commuter|NJT" (NJ Transit) or "Urban|NYC" (NYC Subway): 15
%              layers for the NEC. Layer k is the subgraph S{k} that the
%              isolated lens already uses.
%   Platform   Node (i,k) for every station i that belongs to layer k
%              (appears in S{k}). A station in m layers has m platforms; a
%              single-system station has exactly one.
%   intra      Edge (i,k)-(j,k) for every edge {i,j} of S{k}, with the G
%              cost of {i,j}. A G edge used by several systems (e.g. PATH
%              and the NYC Subway under Sixth Avenue) gets one parallel
%              copy per layer.
%   transfer   Edge between every pair of platforms of one station (a
%              clique), cost tau(k,l). With a scalar tau, any change of
%              system at a station costs exactly tau.
%   connector  G edges whose two stations share no layer: transfers between
%              separate station nodes that were never consolidated (e.g.
%              WTC PATH - Chambers St, Grand Central Madison - Grand
%              Central Terminal). Each such G edge joins every platform of
%              one station to every platform of the other; the cost is set
%              by ConnectorMode (default: G cost + tau).
%   excluded within-layer edges
%              G edges in no S{k} whose stations share a layer: on the Rev1
%              graph, edges that the hard-coded lists of splitByScaleSys.m
%              remove and no other layer has, e.g. Backlick Road - Burke
%              Centre (VRE); none on the graph of 4 Nov 2026. By default
%              they are kept as intra edges of the shared layer (flag
%              inSk = false) so that the PEG still merges back to G
%              (ExcludedEdgeMode).
%
% -------------------------------------------------------------------------
% INPUTS
% -------------------------------------------------------------------------
%   G    MATLAB graph (undirected, no parallel edges or self-loops): the
%        NEC at station resolution, e.g. net.G of loadNetwork.m, whose
%        Weight is rescale(G.Edges.segment_km, 1, 2) (cfg.edgeWeights =
%        "segment", both presets).
%        Required node variables: Name, scale, system (cell entries that
%        are char or cell arrays of char, as read by splitByScaleSys.m);
%        scale and system label the layers (Section 1.2).
%        Node variables used if present: rshp and rshp_<layer> (ridership),
%        and those listed in CopyNodeVars.
%        Required edge variable: the cost named by WeightVar (finite and
%        positive).
%
%   tau  Transfer penalty, in the units of the G edge costs (rescaled
%        segment length in [1, 2], i.e. roughly hop-equivalents):
%          - nonnegative scalar: same penalty for every transfer; or
%          - K-by-K symmetric nonnegative matrix, K = number of layers in
%            the order of peg.layers: tau(k,l) is the penalty for a
%            transfer between layers k and l (diagonal ignored). Use this
%            for scale- or operator-specific penalties. With unequal
%            entries, a transfer may be cheaper through a third platform of
%            the same station; shortest paths take that route.
%        tau = 0 reproduces Rev1 and is fully supported by distances() and
%        the station-level functions (pegStationDistances,
%        pegStationCentrality). Only MATLAB's own centrality(H, ...,
%        'Cost', w), which requires positive costs, and
%        adjacency(H, 'weighted'), which drops zero-weight edges, cannot
%        be applied to H directly at tau = 0.
%
% -------------------------------------------------------------------------
% NAME-VALUE OPTIONS  (default in brackets)
% -------------------------------------------------------------------------
%   Layers            [{}] Cell array S of layer subgraphs returned by
%                     splitByLayers(G, params). Pass the pipeline's S so
%                     that the PEG layers are exactly the isolated-lens
%                     subgraphs. If empty, S = splitByLayers(G, struct()),
%                     which calls splitByScaleSys(G, struct()) for a graph
%                     without layer lists (the Rev1 graph).
%   WeightVar         ["Weight"] G edge variable copied as the cost of intra
%                     and connector edges.
%   ConnectorMode     ["addTau"] Cost of connector edges:
%                       "addTau"   G cost + tau(k,l). Exact Rev1 reproduction
%                                  at tau = 0; every inter-system transfer
%                                  pays tau once.
%                       "keep"     G cost only (Rev1 cost at every tau).
%                       "tauOnly"  tau(k,l) only, like a transfer inside a
%                                  consolidated station; NOT exact at tau=0.
%   ExcludedEdgeMode  ["keep"] "keep": excluded within-layer G edges become
%                     intra edges of every layer shared by their stations.
%                     "drop": omit them (the PEG then merges back to G minus
%                     these edges, and Rev1 is not reproduced exactly).
%   DropPlatforms     [none] Platforms to omit. Either the keyword
%                     "suspectPhantom" (all platforms flagged in
%                     peg.diagnostics.suspectPhantom) or an n-by-2 string
%                     array [stationName, layer], where layer is a short
%                     code (e.g. "SEPTAReg") or a key (e.g.
%                     "Commuter|Philadelphia"). Default: none
%                     (strings(0, 2); "" and "none" also mean none), so
%                     that layer k of H equals S{k}.
%   LayerInfo         [built-in] Table with one row per known layer and
%                     variables scale, system, short, name, rshpVar; matched
%                     to the layers by (scale, system), never by order. The
%                     built-in table (local_defaultLayerInfo, end of file)
%                     holds the 15 NEC layers with the values of
%                     necNames().layers, the codes of bosWashMain.m
%                     (rshpVarNames, sysNames). A layer missing from the
%                     table gets a code made from its labels and no
%                     ridership column (warning buildPEG:layerInfo).
%   CopyNodeVars      [["index","lat","lon","line"]] Station-level G node
%                     variables copied onto every platform of the station
%                     (names absent from G are skipped).
%   NameSep           [" | "] Separator in platform names,
%                     "<station><NameSep><layer short code>".
%   Validate          [true] Run the checks described under VALIDATION
%                     (about 0.3 s for the NEC; 0.1 s without).
%   Verbose           [true] Print a construction summary.
%
% -------------------------------------------------------------------------
% OUTPUTS
% -------------------------------------------------------------------------
%   H    MATLAB graph, the PEG.
%        H.Nodes (one row per platform, ordered by station, then layer):
%          Name            "<station> | <short>", unique
%          station         station name in G
%          stationIdx      station index in G.Nodes (the projection pi)
%          layer           layer index k (row of peg.layers)
%          layerShort      short layer code, e.g. "NJT"
%          layerName       display name, e.g. "NJ Transit"
%          scale, system   the layer's labels, e.g. "Commuter", "NJT"
%          nPlatforms      number of platforms at the station
%          isInterchange   nPlatforms >= 2
%          rshpLayer       this system's ridership at the station
%                          (G.Nodes.rshp_<short>; NaN if missing)
%          rshpStation     station total G.Nodes.rshp (connected lens; NaN
%                          if G has no rshp). buildRepresentation.m sets it
%                          to the run's connected-lens ridership (D17).
%          suspectPhantom  membership flagged as a cross-product artifact
%          <CopyNodeVars>  station-level variables copied from G (named
%                          G_<name> if the name is taken)
%        H deliberately has no variable named rshp, so gravityMdl(H)
%        stops with an error instead of counting interchange ridership
%        once per platform. Demand stays at station level.
%        H.Edges:
%          EndNodes        platform names
%          Weight          PEG path cost (used by distances, shortestpath)
%          edgeType        categorical: intra | transfer | connector
%          layer           k for intra edges, 0 otherwise
%          layerA, layerB  layers of the two end platforms
%          GEdge           G edge this edge projects onto (0 for transfer)
%          wG              G cost of that edge (NaN for transfer)
%          tauAdded        part of Weight that is transfer penalty
%          inSk            true if the edge is an edge of S{layer}
%          multiLayer      true if the G edge has intra copies in >1 layer
%          <G edge vars>   the other G edge variables, e.g. segment_km,
%                          havdist_km (missing for transfer; named G_<name>
%                          if the name is taken)
%
%   peg  Struct of maps, diagnostics and checks:
%          pi              numnodes(H)-by-1 station index of each platform
%          P               sparse N-by-numnodes(H) incidence, P(i,p) = 1 if
%                          platform p belongs to station i
%          platformOf      N-by-K, platform index of (station i, layer k);
%                          0 if station i is not in layer k
%          platforms       N-by-1 cell, platform indices of each station
%          stationNames    G.Nodes.Name as strings
%          layers          table, one row per layer: k, key, scale, system,
%                          short, name, rshpVar, nStationsInSk, nPlatforms,
%                          nIntra, nIntraNotInSk
%          tau, tauMatrix  tau as given and the K-by-K matrix applied
%          options         options used: those passed, without Layers,
%                          and LayersSource, where S came from
%          counts          node and edge counts: nStations, nPlatforms,
%                          nInterchanges, nLayers, nGEdges,
%                          nGEdgesMultiLayer, nGEdgesConnector,
%                          nGEdgesExcluded, nIntra, nIntraNotInSk,
%                          nTransfer, nConnector, nEdges, nSuspectPhantom,
%                          nDroppedPlatforms
%          diagnostics     tables:
%            uncoveredEdges     G edges in no S{k}: class and handling
%            multiLayerEdges    G edges with intra copies in >1 layer
%            suspectPhantom     platforms flagged as cross-product artifacts
%            droppedPlatforms   platforms removed through DropPlatforms
%            platformsNoEdges   platforms with no intra or connector edge
%            ridershipMismatch  stations where rshp differs from the sum
%                               of the system columns rshp_<short>
%            ridershipNoLayer   system ridership recorded at a station
%                               that has no platform in that system
%          stationMin      handle to pegStationMin.m,
%                          Ds = peg.stationMin(Dp, platforms): station-level
%                          minimum of a platform-level matrix
%          validation      results of VALIDATION (a struct with no fields
%                          if Validate = false)
%
% -------------------------------------------------------------------------
% VALIDATION  (peg.validation)
% -------------------------------------------------------------------------
%   Station distance on the PEG is the minimum over platform pairs,
%       d_ij(tau) = min over p in pi^-1(i), q in pi^-1(j) of d^PEG_pq(tau).
%   edgeProjection   every intra/connector edge joins the two stations of
%                    its G edge; every transfer edge stays inside a station
%   edgeWeights      intra cost = G cost; transfer cost = tau(k,l);
%                    connector cost as set by ConnectorMode
%   edgeCoverage     every G edge has at least one PEG edge (except edges
%                    dropped on purpose); nGEdgesNotRepresented counts the
%                    G edges without one
%   samePairsConnected  the same station pairs are connected in H and in G
%   exactAtTau0      d_ij(0) = distances(G) for every station pair, with the
%                    same disconnected pairs (tau removed via tauAdded;
%                    distances accepts zero costs), within the tolerance
%                    1e-9 * max(1, largest finite G distance)
%   exactExpected    false when options make exactness impossible
%                    (ConnectorMode "tauOnly", dropped platforms or edges)
%   maxAbsDevTau0    max |d_ij(0) - d^G_ij|
%   devAtTau         max, mean, median and min of d_ij(tau) - d^G_ij over
%                    connected station pairs, and the share of pairs whose
%                    distance increased by more than the tolerance
%   passed           all applicable checks hold; otherwise the warning
%                    buildPEG:validation
%
% -------------------------------------------------------------------------
% ERRORS AND WARNINGS
% -------------------------------------------------------------------------
%   Errors buildPEG:<id> stop on inputs the PEG cannot represent:
%     nodeVars, weightVar, weights   G lacks Name, scale or system, or the
%                     WeightVar edge variable, or a cost is not finite and
%                     positive
%     notSimple       parallel edges or self-loops in G
%     noSplit, layers, layerLabel, layerCodes, layerNodes, layerEdges,
%     noLayer         layers that cannot be split, labelled or matched to
%                     G, and stations in no layer
%     tauSize, tauSymmetry   a tau matrix of the wrong size, or not symmetric
%     dropFormat, dropPlatform, dropAll, dropEdges   a DropPlatforms request
%                     that is malformed, names no platform, or removes every
%                     platform of a station or every copy of a G edge
%     names           platform names that are not unique (NameSep)
%     multigraph      parallel PEG edges (internal check)
%   Warnings: buildPEG:layerInfo (a layer missing from LayerInfo),
%   buildPEG:zeroTau (transfer edges of cost 0) and buildPEG:validation.
%
% -------------------------------------------------------------------------
% EXAMPLES
% -------------------------------------------------------------------------
%   % G and S as the pipeline prepares them (loadNetwork.m): the graph of
%   % 4 Nov 2026, costs rescale(segment_km, 1, 2), the 15 layers
%   net = loadNetwork(necConfig("rev2"));
%   G = net.G;
%   S = net.S;
%
%   % The PEG at tau = 0, whose station distances are those of G, and at
%   % tau = 2
%   [H0, peg0] = buildPEG(G, 0, Layers=S);
%   [H2, peg2] = buildPEG(G, 2, Layers=S);
%
%   % Station-to-station distances (1,641-by-1,641)
%   Ds = peg2.stationMin(distances(H2), peg2.platforms);
%
%   % Layer-only closure (comment 4) and whole-station closure (Rev1
%   % semantics) of NJ Transit at New York Penn Station
%   i = find(peg2.stationNames == "Penn Station NYC");
%   k = find(peg2.layers.short == "NJT");
%   alive = true(numnodes(H2), 1);
%   alive(peg2.platformOf(i, k)) = false;   % NJT only; LIRR, Amtrak and
%   Hlayer = subgraph(H2, find(alive));      % the Subway still serve i
%   alive(peg2.platforms{i}) = false;        % every system at i
%   Hstation = subgraph(H2, find(alive));
%   % stationIdx travels with the nodes, so the platform lists of a
%   % reduced graph Hx can be rebuilt as
%   %   plx = accumarray(Hx.Nodes.stationIdx, (1:numnodes(Hx))', ...
%   %                    [numel(peg2.platforms) 1], @(x) {x});
%   % (removed stations get empty lists, i.e. Inf rows in stationMin).
%
% -------------------------------------------------------------------------
% NOTES
% -------------------------------------------------------------------------
%   * Use the station-level functions for importance metrics:
%     pegStationCentrality (degree, closeness, betweenness, RWBC,
%     efficiency loss, DomiRank), pegStationDistances and
%     pegNetworkEfficiency. They count each station once per path; do not
%     sum centrality(H, ...) over the platforms of a station.
%   * Rev1 data anomalies are replicated by default and listed in
%     peg.diagnostics. For BosWash_graph_21Jun2026.mat: 13 connector G
%     edges, 3 excluded within-layer G edges, and 7 suspected cross-product
%     platforms (NJT stations placed in SEPTA Regional Rail). For
%     BosWash_graph_04Nov2026.mat with splitByLayers: 7 connector G edges
%     and none of the other two.
%
% See also SPLITBYLAYERS, SPLITBYSCALESYS, LOADNETWORK, DISTANCES, SUBGRAPH, GRAPH.

% =========================================================================
% 0. ARGUMENTS
% =========================================================================
arguments
    % Station-level L-space graph (undirected MATLAB graph object).
    G (1,1) graph
    % Transfer penalty: nonnegative scalar or K-by-K matrix. Its size is
    % checked in Section 2, once the number of layers K is known.
    tau {mustBeNumeric, mustBeReal, mustBeFinite, mustBeNonnegative}
    % Name-value options; see the header for full descriptions.
    opts.Layers cell = {}
    opts.WeightVar (1,1) string = "Weight"
    opts.ConnectorMode (1,1) string {mustBeMember(opts.ConnectorMode, ...
        ["addTau", "keep", "tauOnly"])} = "addTau"
    opts.ExcludedEdgeMode (1,1) string {mustBeMember(opts.ExcludedEdgeMode, ...
        ["keep", "drop"])} = "keep"
    opts.DropPlatforms string = strings(0, 2)
    opts.LayerInfo table = table()
    opts.CopyNodeVars (1,:) string = ["index", "lat", "lon", "line"]
    opts.NameSep (1,1) string = " | "
    opts.Validate (1,1) logical = true
    opts.Verbose (1,1) logical = true
end

% --- 0.1 Variables available in G ----------------------------------------
nodeVars = string(G.Nodes.Properties.VariableNames);  % node variable names
edgeVars = string(G.Edges.Properties.VariableNames);  % edge variable names

% Name identifies stations; scale and system label the layers (Section 1.2)
% and are read as splitByScaleSys.m reads them.
if ~all(ismember(["Name", "scale", "system"], nodeVars))
    error("buildPEG:nodeVars", ...
        "G.Nodes must contain the variables Name, scale and system.");
end
% The cost copied onto intra and connector edges.
if ~ismember(opts.WeightVar, edgeVars)
    error("buildPEG:weightVar", ...
        "G.Edges has no variable named ""%s"" (option WeightVar).", opts.WeightVar);
end

% --- 0.2 Basic sizes and the endpoints of every G edge --------------------
N  = numnodes(G);                      % stations (1,641; Rev1: 1,659)
nE = numedges(G);                      % station-level edges (1,797; Rev1: 1,822)
stationNames = string(G.Nodes.Name);   % station names, string column
[sE, tE] = findedge(G);                % end-station indices of each G edge (G.Edges order)

% --- 0.3 The PEG assumes a simple station graph ----------------------------
% Parallel G edges would produce parallel PEG edges with the same G index,
% and self-loops have no meaning for station-to-station paths.
if ismultigraph(G) || any(sE == tE)
    error("buildPEG:notSimple", ...
        "G has parallel edges or self-loops; the PEG assumes a simple station graph.");
end

% --- 0.4 Station-level costs ------------------------------------------------
% These are the costs of all intra edges (and of connector edges, before the
% penalty is added). Both presets use rescale(segment_km, 1, 2)
% (loadNetwork.m), i.e. values in [1, 2].
wGall = double(G.Edges.(opts.WeightVar));
if any(~isfinite(wGall) | wGall <= 0)
    error("buildPEG:weights", ...
        "G.Edges.%s must be finite and positive.", opts.WeightVar);
end


% =========================================================================
% 1. LAYERS: THE SUBGRAPHS S{k} OF splitByLayers.m (OR splitByScaleSys.m)
% =========================================================================

% --- 1.1 Layer subgraphs S{k} ----------------------------------------------
% Using the same S as the isolated lens guarantees that layer k of the PEG
% contains exactly the stations and edges of S{k}: the links listed for
% layer k (splitByLayers.m) or, on the Rev1 graph, the subgraph without the
% other systems' edges hard-coded in splitByScaleSys.m.
if isempty(opts.Layers)
    if exist("splitByLayers", "file") ~= 2
        error("buildPEG:noSplit", ...
            "splitByLayers.m is not on the path; run necPaths or pass Layers=S.");
    end
    S = splitByLayers(G, struct());     % the split of loadNetwork.m
    layersSource = "splitByLayers(G, struct())";
else
    S = opts.Layers;                    % the caller's S (e.g. from the pipeline)
    layersSource = "Layers option";
end
S = S(:);                               % column cell array, one graph per layer
K = numel(S);                           % number of layers (15 for the NEC)
if K == 0 || ~all(cellfun(@(x) isa(x, "graph"), S))
    error("buildPEG:layers", "Layers must be a nonempty cell array of graph objects.");
end

% --- 1.2 (scale, system) label of each layer --------------------------------
% Each layer is labelled by the pair of its "atomic" stations, those whose
% scale and system lists each have one entry. In splitByScaleSys.m these
% pairs define the layers; on graphs with layer lists the fields of every
% station name its layers (loadNetwork.m checks this: fieldsMatchLayers).
% Labels are compared case-insensitively, as in splitByScaleSys.m, and kept
% in their original case for display.
layerScale  = strings(K, 1);
layerSystem = strings(K, 1);
for k = 1:K
    % Scale and system lists of every station in S{k}, as string columns.
    sc = cellfun(@local_toStrVec, S{k}.Nodes.scale,  "UniformOutput", false);
    sy = cellfun(@local_toStrVec, S{k}.Nodes.system, "UniformOutput", false);
    % Atomic stations: exactly one scale and one system.
    atomic = cellfun(@isscalar, sc) & cellfun(@isscalar, sy);
    if ~any(atomic)
        error("buildPEG:layerLabel", ...
            "Layer %d has no single-system station from which to read its label.", k);
    end
    scA = vertcat(sc{atomic});          % their scale labels
    syA = vertcat(sy{atomic});          % their system labels
    % All atomic stations of a layer must carry the same pair.
    if size(unique(lower([scA, syA]), "rows"), 1) ~= 1
        error("buildPEG:layerLabel", ...
            "Layer %d contains more than one (scale, system) pair.", k);
    end
    layerScale(k)  = scA(1);
    layerSystem(k) = syA(1);
end
layerKey = layerScale + "|" + layerSystem;   % e.g. "Commuter|NJT"

% --- 1.3 Short codes, display names and ridership columns -------------------
% Matched to LayerInfo by key, never by position, so a change in the order of
% S cannot attach the wrong ridership column to a layer.
LI = opts.LayerInfo;
if width(LI) == 0
    LI = local_defaultLayerInfo();           % 15 NEC layers (end of file)
end
liKey = lower(string(LI.scale) + "|" + string(LI.system));
[hasInfo, liRow] = ismember(lower(layerKey), liKey);
layerShort   = strings(K, 1);                % e.g. "NJT"; used in platform names
layerName    = strings(K, 1);                % e.g. "NJ Transit"
layerRshpVar = strings(K, 1);                % e.g. "rshp_NJT"
for k = 1:K
    if hasInfo(k)
        layerShort(k)   = string(LI.short(liRow(k)));
        layerName(k)    = string(LI.name(liRow(k)));
        layerRshpVar(k) = string(LI.rshpVar(liRow(k)));
    else
        % Layer not described in LayerInfo: build a code from its labels and
        % attach no ridership column.
        layerShort(k)   = string(matlab.lang.makeValidName(layerSystem(k) + "_" + layerScale(k)));
        layerName(k)    = layerScale(k) + " " + layerSystem(k);
        layerRshpVar(k) = "";
        warning("buildPEG:layerInfo", ...
            "Layer ""%s"" is not in LayerInfo; using code ""%s"" and no ridership column.", ...
            layerKey(k), layerShort(k));
    end
end
if numel(unique(lower(layerShort))) < K
    error("buildPEG:layerCodes", "Layer short codes must be unique.");
end


% =========================================================================
% 2. TRANSFER-PENALTY MATRIX
% =========================================================================
% tauMat(k,l) is the cost of the transfer edge between the layer-k and
% layer-l platforms of a station. A scalar tau gives every layer pair the
% same cost. The diagonal is unused: a station has one platform per layer.
if isscalar(tau)
    tauMat = double(tau) * ones(K);
elseif isequal(size(tau), [K, K])
    tauMat = double(tau);
    if any(tauMat ~= tauMat.', "all")
        error("buildPEG:tauSymmetry", ...
            "A tau matrix must be symmetric (transfer edges are undirected).");
    end
else
    error("buildPEG:tauSize", ...
        "tau must be a scalar or a %d-by-%d matrix ordered as peg.layers.", K, K);
end
tauMat(1:K+1:end) = 0;


% =========================================================================
% 3. LAYER MEMBERSHIP OF EACH STATION
% =========================================================================
% M(i,k) is true when station i belongs to layer k (appears in S{k}). Each
% true entry becomes one platform node (i,k) in Section 8.
M = false(N, K);
for k = 1:K
    % Locate the stations of S{k} in G by name.
    [inG, loc] = ismember(string(S{k}.Nodes.Name), stationNames);
    if ~all(inG)
        error("buildPEG:layerNodes", "Layer %s contains stations not in G: %s", ...
            layerShort(k), strjoin(string(S{k}.Nodes.Name(~inG)), "; "));
    end
    M(loc, k) = true;
end
% A station in no layer would have no platform and vanish from the PEG, so
% the PEG would no longer merge back to G.
noLayer = find(~any(M, 2));
if ~isempty(noLayer)
    error("buildPEG:noLayer", "Stations in no layer: %s", ...
        strjoin(stationNames(noLayer), "; "));
end


% =========================================================================
% 4. INTRA-LAYER EDGES COPIED FROM EACH S{k}
% =========================================================================
% Every edge {i,j} of S{k} gives one PEG edge between platforms (i,k) and
% (j,k). Here each copy is stored as a (G edge index, layer) pair; platform
% indices are attached in Section 9. Costs are always read from G (wGall),
% so S{k} does not need to carry current weights.
icG = cell(K, 1);                        % icG{k}: G edge index of each S{k} edge
for k = 1:K
    if numedges(S{k}) == 0
        icG{k} = zeros(0, 1);
        continue
    end
    en = string(S{k}.Edges.EndNodes);    % end-station names (m_k-by-2)
    [~, u] = ismember(en(:, 1), stationNames);
    [~, v] = ismember(en(:, 2), stationNames);
    g = findedge(G, u, v);               % matching G edge index (0 if none)
    if any(g == 0)
        error("buildPEG:layerEdges", "Layer %s contains edges that are not in G.", ...
            layerShort(k));
    end
    icG{k} = g(:);
end
icEdge  = vertcat(icG{:});                           % G edge of each intra copy
icLayer = repelem((1:K).', cellfun(@numel, icG));    % layer of each intra copy
icInSk  = true(size(icEdge));                        % all are edges of their S{k}

% Number of layers containing each G edge in the original split:
% 0 = edge in no S{k} (Section 7); >1 = edge shared by several systems.
nCopies0 = accumarray(icEdge, 1, [nE, 1]);


% =========================================================================
% 5. LAYER RIDERSHIP AND SUSPECTED CROSS-PRODUCT MEMBERSHIPS
% =========================================================================

% --- 5.1 System ridership at each station -----------------------------------
% R(i,k) = ridership of system k at station i, read from G.Nodes.(rshpVar),
% e.g. rshp_NJT. NaN where the column is absent or empty.
R = nan(N, K);
for k = 1:K
    if layerRshpVar(k) ~= "" && ismember(layerRshpVar(k), nodeVars)
        R(:, k) = double(G.Nodes.(layerRshpVar(k)));
    end
end

% --- 5.2 Flag memberships that look like artifacts --------------------------
% splitByScaleSys.m puts a station in layer (s, sys) when its scale list
% contains s AND its system list contains sys. For an interchange whose two
% lists are not paired entry by entry, this cross-product can create a
% membership with no service (e.g. NJT stations placed in SEPTA Regional
% Rail). Platform (i,k) is flagged when all three hold:
%   (a) station i is an interchange (two or more layers);
%   (b) system k has no ridership at i (NaN or 0), although layer k has
%       ridership data at other stations;
%   (c) every layer-k edge at i is also an edge of another layer, so the
%       membership adds no track of its own (vacuously true with no edges).
% The flag is diagnostic only; nothing is removed unless DropPlatforms asks.
% With splitByLayers.m the memberships come from the layer lists, and no
% platform of the graph of 4 Nov 2026 is flagged.
nLayers0 = sum(M, 2);                    % number of layers of each station
suspect  = false(N, K);
for k = 1:K
    if all(isnan(R(:, k)))
        continue                         % no ridership data for layer k: (b) undefined
    end
    cand = find(M(:, k) & nLayers0 >= 2 & ~(R(:, k) > 0));   % (a) and (b)
    gk = icG{k};                                             % G edges of layer k
    for i = cand.'
        atI = gk(sE(gk) == i | tE(gk) == i);                 % layer-k edges at i
        suspect(i, k) = all(nCopies0(atI) >= 2);             % (c)
    end
end


% =========================================================================
% 6. OPTIONAL REMOVAL OF PLATFORMS (DropPlatforms)
% =========================================================================
% Default: none, so that layer k of the PEG equals S{k} and the PEG
% reproduces Rev1 exactly at tau = 0.
drop = false(N, K);                      % drop(i,k) = omit platform (i,k)
dp = opts.DropPlatforms;
if isscalar(dp) && strcmpi(dp, "suspectPhantom")
    drop = suspect;                      % every flagged platform
elseif ~isempty(dp) && ~(isscalar(dp) && any(strcmpi(dp, ["", "none"])))
    if size(dp, 2) ~= 2
        error("buildPEG:dropFormat", ...
            "DropPlatforms must be ""suspectPhantom"" or an n-by-2 string array [station, layer].");
    end
    for r = 1:size(dp, 1)
        i = find(stationNames == dp(r, 1));                                  % station
        k = find(strcmpi(layerShort, dp(r, 2)) | strcmpi(layerKey, dp(r, 2)));% layer
        if isempty(i) || isempty(k) || ~M(i, k)
            error("buildPEG:dropPlatform", ...
                "DropPlatforms row %d (""%s"", ""%s"") is not a platform of G.", ...
                r, dp(r, 1), dp(r, 2));
        end
        drop(i, k) = true;
    end
end

M1 = M & ~drop;                          % membership after drops: defines the platforms
if any(~any(M1, 2))
    error("buildPEG:dropAll", ...
        "DropPlatforms would remove every platform of: %s", ...
        strjoin(stationNames(~any(M1, 2)), "; "));
end

% Remove intra copies that touch a dropped platform. Every G edge that had a
% copy must keep at least one; otherwise the PEG no longer merges back to G.
keepIC = M1(sub2ind([N, K], sE(icEdge), icLayer)) & ...
         M1(sub2ind([N, K], tE(icEdge), icLayer));
icEdge  = icEdge(keepIC);
icLayer = icLayer(keepIC);
icInSk  = icInSk(keepIC);
nCopies1 = accumarray(icEdge, 1, [nE, 1]);
lost = find(nCopies0 >= 1 & nCopies1 == 0);
if ~isempty(lost)
    error("buildPEG:dropEdges", ...
        "DropPlatforms removes every copy of G edge(s) %s.", strjoin(string(lost), ", "));
end


% =========================================================================
% 7. G EDGES THAT BELONG TO NO LAYER
% =========================================================================
% Two kinds, told apart by whether the two stations share a layer:
%   "connector"           no shared layer: a transfer between separate
%                         station nodes of different systems that were never
%                         consolidated (e.g. WTC PATH - Chambers St). Turned
%                         into connector edges in Section 9.3.
%   "excludedWithinLayer" a shared layer exists, but the split left the edge
%                         out of every S{k} (on the Rev1 graph, through the
%                         hard-coded lists of splitByScaleSys.m). G, and
%                         therefore the Rev1 corridor lens, still uses it.
unc = find(nCopies0 == 0);               % G edges with no intra copy
nU  = numel(unc);
uncClass    = strings(nU, 1);            % one of the two kinds above
uncHandling = strings(nU, 1);            % what this call did with the edge
uncShared   = strings(nU, 1);            % layers shared by its two stations
conEdge  = zeros(0, 1);                  % G edges handled as connectors
addEdge  = cell(nU, 1);                  % intra copies added for kept
addLayer = cell(nU, 1);                  %   excluded within-layer edges
for r = 1:nU
    e = unc(r);
    i = sE(e);
    j = tE(e);
    shared0 = find(M(i, :) & M(j, :));   % layers containing both stations (before drops)
    uncShared(r) = strjoin(layerShort(shared0), ", ");
    if isempty(shared0)
        uncClass(r)    = "connector";
        uncHandling(r) = "connector edges (" + opts.ConnectorMode + ")";
        conEdge(end + 1, 1) = e; %#ok<AGROW> (at most a few dozen)
    else
        uncClass(r) = "excludedWithinLayer";
        if opts.ExcludedEdgeMode == "keep"
            shared1 = find(M1(i, :) & M1(j, :));   % shared layers still present after drops
            if isempty(shared1)
                error("buildPEG:dropEdges", ...
                    "DropPlatforms removes every shared layer of excluded G edge %d.", e);
            end
            addEdge{r}  = repmat(e, numel(shared1), 1);
            addLayer{r} = shared1(:);
            uncHandling(r) = "kept as intra edge of " + strjoin(layerShort(shared1), ", ");
        else
            uncHandling(r) = "dropped (ExcludedEdgeMode = ""drop"")";
        end
    end
end
% Append kept excluded edges to the intra list, flagged as not in S{k}.
newEdge  = vertcat(zeros(0, 1), addEdge{:});
newLayer = vertcat(zeros(0, 1), addLayer{:});
icEdge   = [icEdge;  newEdge];
icLayer  = [icLayer; newLayer];
icInSk   = [icInSk;  false(numel(newEdge), 1)];


% =========================================================================
% 8. PLATFORM NODES
% =========================================================================
% One node per true entry of M1, ordered by station (G order) and then by
% layer, so that the platforms of a station are contiguous.
[pStation, pLayer] = find(M1);           % station and layer of every platform
[~, ord] = sortrows([pStation, pLayer]); % station first, then layer
pStation = pStation(ord);
pLayer   = pLayer(ord);
nP = numel(pStation);                    % number of platform nodes

platformOf = zeros(N, K);                % (station, layer) -> platform; 0 = none
platformOf(sub2ind([N, K], pStation, pLayer)) = (1:nP).';
nPlat = accumarray(pStation, 1, [N, 1]); % platforms per station
platforms = mat2cell((1:nP).', nPlat);   % N-by-1 cell: platform indices of each station


% =========================================================================
% 9. PEG EDGES
% =========================================================================
% All three edge types are built as tables with the same variables and then
% stacked. Columns: end platforms (a, b), cost, type, layer of an intra
% edge, layers of the two ends (filled after the graph is built), G edge,
% G cost, penalty part of the cost, membership of S{k}, multi-layer flag.
edgeCols = {'a', 'b', 'Weight', 'edgeType', 'layer', 'layerA', 'layerB', ...
            'GEdge', 'wG', 'tauAdded', 'inSk', 'multiLayer'};

% --- 9.1 intra: platform (i,k) -- platform (j,k), cost = G cost of {i,j} ----
nI = numel(icEdge);
iA = platformOf(sub2ind([N, K], sE(icEdge), icLayer));   % platform at one end
iB = platformOf(sub2ind([N, K], tE(icEdge), icLayer));   % platform at the other end
nCopiesF = accumarray(icEdge, 1, [nE, 1]);               % final copies per G edge
intraT = table(iA, iB, wGall(icEdge), repmat("intra", nI, 1), icLayer, ...
    zeros(nI, 1), zeros(nI, 1), icEdge, wGall(icEdge), zeros(nI, 1), ...
    icInSk, nCopiesF(icEdge) > 1, 'VariableNames', edgeCols);

% --- 9.2 transfer: every pair of platforms of one station, cost tau(k,l) ----
% A clique, so that any change of system at a station uses exactly one
% transfer edge and, with a scalar tau, costs exactly tau.
xStations = find(nPlat >= 2);            % interchange stations
xa = cell(numel(xStations), 1);
xb = cell(numel(xStations), 1);
for r = 1:numel(xStations)
    pl = platforms{xStations(r)};        % platforms of this station (2 or more)
    pr = nchoosek(pl, 2);                % all unordered pairs
    xa{r} = pr(:, 1);
    xb{r} = pr(:, 2);
end
xa = vertcat(zeros(0, 1), xa{:});
xb = vertcat(zeros(0, 1), xb{:});
nX = numel(xa);
xTau = tauMat(sub2ind([K, K], pLayer(xa), pLayer(xb)));   % penalty for each pair
transT = table(xa, xb, xTau, repmat("transfer", nX, 1), zeros(nX, 1), ...
    zeros(nX, 1), zeros(nX, 1), zeros(nX, 1), nan(nX, 1), xTau, ...
    false(nX, 1), false(nX, 1), 'VariableNames', edgeCols);

% --- 9.3 connector: every platform of i -- every platform of j --------------
% For a G edge {i,j} whose stations share no layer. A traveller can walk
% from any system at i to any system at j and pays the penalty once; no
% further transfer edge is needed at either end.
ca = cell(numel(conEdge), 1);
cb = cell(numel(conEdge), 1);
cg = cell(numel(conEdge), 1);
for r = 1:numel(conEdge)
    e = conEdge(r);
    [pa, pb] = ndgrid(platforms{sE(e)}, platforms{tE(e)});  % all cross pairs
    ca{r} = pa(:);
    cb{r} = pb(:);
    cg{r} = repmat(e, numel(pa), 1);
end
ca = vertcat(zeros(0, 1), ca{:});
cb = vertcat(zeros(0, 1), cb{:});
cg = vertcat(zeros(0, 1), cg{:});
nC = numel(ca);
cTau = tauMat(sub2ind([K, K], pLayer(ca), pLayer(cb)));   % penalty for each pair
switch opts.ConnectorMode
    case "addTau"     % Rev1 walking cost plus one transfer penalty
        cW = wGall(cg) + cTau;
        cTauAdded = cTau;
    case "keep"       % Rev1 walking cost only
        cW = wGall(cg);
        cTauAdded = zeros(nC, 1);
    case "tauOnly"    % penalty only, as inside a consolidated station
        cW = cTau;
        cTauAdded = cTau;
end
connT = table(ca, cb, cW, repmat("connector", nC, 1), zeros(nC, 1), ...
    zeros(nC, 1), zeros(nC, 1), cg, wGall(cg), cTauAdded, ...
    false(nC, 1), false(nC, 1), 'VariableNames', edgeCols);

% --- 9.4 Stack the three edge types ----------------------------------------
E = [intraT; transT; connT];
E.edgeType = categorical(E.edgeType, ["intra", "transfer", "connector"]);

% --- 9.5 Copy the remaining G edge variables --------------------------------
% e.g. segment_km, havdist_km, matchTF, measure_status. Intra and connector
% edges take the values of their G edge; transfer edges (GEdge = 0) take a
% missing value of the same class (NaN, <missing>, false, '').
attrVars = setdiff(edgeVars, ["EndNodes", "Weight", opts.WeightVar], "stable");
gRow = E.GEdge;
gRow(gRow == 0) = nE + 1;                % row nE+1 = appended missing row
for v = attrVars
    col = G.Edges.(v);
    colExt = [col; local_missingLike(col, 1)];
    outName = v;
    if ismember(outName, string(E.Properties.VariableNames))
        outName = "G_" + v;              % avoid clashing with PEG variables
    end
    E.(outName) = colExt(gRow, :);
end


% =========================================================================
% 10. NODE TABLE
% =========================================================================
lin = sub2ind([N, K], pStation, pLayer); % linear index of each platform in N-by-K arrays
Nodes = table();
Nodes.Name          = cellstr(stationNames(pStation) + opts.NameSep + layerShort(pLayer));
Nodes.station       = stationNames(pStation);   % station name in G
Nodes.stationIdx    = pStation;                 % projection pi: platform -> station
Nodes.layer         = pLayer;                   % layer index k
Nodes.layerShort    = layerShort(pLayer);
Nodes.layerName     = layerName(pLayer);
Nodes.scale         = layerScale(pLayer);
Nodes.system        = layerSystem(pLayer);
Nodes.nPlatforms    = nPlat(pStation);
Nodes.isInterchange = Nodes.nPlatforms >= 2;
Nodes.rshpLayer     = R(lin);                   % this system's ridership at the station
if ismember("rshp", nodeVars)
    Nodes.rshpStation = double(G.Nodes.rshp(pStation));   % connected-lens total
else
    Nodes.rshpStation = nan(nP, 1);
end
Nodes.suspectPhantom = suspect(lin);
% Station-level variables copied to every platform of the station.
for v = opts.CopyNodeVars
    if ~ismember(v, nodeVars)
        continue
    end
    outName = v;
    if ismember(outName, string(Nodes.Properties.VariableNames))
        outName = "G_" + v;                     % avoid clashing with PEG variables
    end
    Nodes.(outName) = G.Nodes.(v)(pStation, :);
end
if numel(unique(Nodes.Name)) < nP
    error("buildPEG:names", ...
        "Platform names are not unique; choose a NameSep that does not occur in station names.");
end


% =========================================================================
% 11. ASSEMBLE THE GRAPH
% =========================================================================
EdgeTable = E;
EdgeTable.EndNodes = [E.a, E.b];                % numeric platform indices
EdgeTable = removevars(EdgeTable, ["a", "b"]);
EdgeTable = movevars(EdgeTable, "EndNodes", "Before", 1);
H = graph(EdgeTable, Nodes);                    % graph() re-sorts the edges

% Parallel PEG edges would mean a G edge was copied twice into one layer.
if ismultigraph(H)
    error("buildPEG:multigraph", "Internal error: the PEG has parallel edges.");
end

% Layers of the two end platforms, read after construction because graph()
% may reorder edges and their end nodes.
[hs, ht] = findedge(H);                         % end platforms of each PEG edge
H.Edges.layerA = H.Nodes.layer(hs);
H.Edges.layerB = H.Nodes.layer(ht);

% Zero-cost transfers are valid for distances() and the peg* station-level
% functions, but not for MATLAB's centrality(H,...) or weighted adjacency.
% Silence with warning('off', 'buildPEG:zeroTau').
if any(H.Edges.edgeType == "transfer" & H.Edges.Weight == 0)
    warning("buildPEG:zeroTau", ...
        "Transfer edges cost 0: use distances() or the peg* station-level " + ...
        "functions; centrality(H,...,'Cost',w) and adjacency(H,'weighted') " + ...
        "cannot handle zero-cost edges.");
end


% =========================================================================
% 12. DIAGNOSTICS
% =========================================================================
dgn = struct();

% --- 12.1 G edges in no S{k}: class and handling ----------------------------
dgn.uncoveredEdges = table(unc, stationNames(sE(unc)), stationNames(tE(unc)), ...
    local_layerList(M(sE(unc), :), layerShort), local_layerList(M(tE(unc), :), layerShort), ...
    uncShared, uncClass, uncHandling, wGall(unc), ...
    'VariableNames', {'GEdge', 'station1', 'station2', 'layers1', 'layers2', ...
                      'sharedLayers', 'class', 'handling', 'wG'});

% --- 12.2 G edges with intra copies in more than one layer ------------------
ml = find(nCopiesF >= 2);
mlLayers = strings(numel(ml), 1);
for r = 1:numel(ml)
    mlLayers(r) = strjoin(layerShort(sort(icLayer(icEdge == ml(r)))), ", ");
end
dgn.multiLayerEdges = table(ml, stationNames(sE(ml)), stationNames(tE(ml)), ...
    nCopiesF(ml), mlLayers, ...
    'VariableNames', {'GEdge', 'station1', 'station2', 'nLayers', 'layers'});

% --- 12.3 Suspected cross-product memberships (Section 5.2) -----------------
[si, sk] = find(suspect);
nAt = zeros(numel(si), 1);               % layer-k edges at the station, in S{k}
for r = 1:numel(si)
    gk = icG{sk(r)};
    nAt(r) = sum(sE(gk) == si(r) | tE(gk) == si(r));
end
dgn.suspectPhantom = table(stationNames(si), layerShort(sk), layerName(sk), ...
    R(sub2ind([N, K], si, sk)), nAt, drop(sub2ind([N, K], si, sk)), ...
    'VariableNames', {'station', 'layer', 'layerName', 'rshpLayer', ...
                      'nLayerEdges', 'dropped'});

% --- 12.4 Platforms removed through DropPlatforms ---------------------------
[di, dk] = find(drop);
dgn.droppedPlatforms = table(stationNames(di), layerShort(dk), suspect(sub2ind([N, K], di, dk)), ...
    'VariableNames', {'station', 'layer', 'suspectPhantom'});

% --- 12.5 Platforms reachable only through transfer edges, or isolated ------
isLine  = H.Edges.edgeType ~= "transfer";          % intra and connector edges
degLine = accumarray([hs(isLine); ht(isLine)], 1, [nP, 1]);
np = find(degLine == 0);
dgn.platformsNoEdges = table(string(H.Nodes.Name(np)), H.Nodes.station(np), ...
    H.Nodes.layerShort(np), H.Nodes.nPlatforms(np), ...
    'VariableNames', {'platform', 'station', 'layer', 'nPlatforms'});

% --- 12.6 Ridership consistency ---------------------------------------------
% (a) Stations whose connected-lens total rshp differs from the sum of the
%     system columns by more than one trip. Methods states that the
%     connected value is that sum.
if ismember("rshp", nodeVars)
    rS   = double(G.Nodes.rshp);
    rSum = sum(R, 2, "omitnan");
    mm   = find(abs(rS - rSum) > 1);
    dgn.ridershipMismatch = table(stationNames(mm), rS(mm), rSum(mm), rS(mm) ./ rSum(mm), ...
        local_layerList(M(mm, :), layerShort), ...
        'VariableNames', {'station', 'rshp', 'sumSystemRshp', 'ratio', 'layers'});
else
    dgn.ridershipMismatch = table();
end
% (b) System ridership recorded at a station that has no platform in that
%     system (e.g. a value in the wrong rshp_<short> column).
[ri, rk] = find(R > 0 & ~M);
dgn.ridershipNoLayer = table(stationNames(ri), layerShort(rk), R(sub2ind([N, K], ri, rk)), ...
    local_layerList(M(ri, :), layerShort), ...
    'VariableNames', {'station', 'rshpColumn', 'value', 'stationLayers'});


% =========================================================================
% 13. OUTPUT STRUCT
% =========================================================================
peg = struct();
peg.pi           = H.Nodes.stationIdx;                          % platform -> station
peg.P            = sparse(peg.pi, (1:nP).', 1, N, nP);          % station-by-platform incidence
peg.platformOf   = platformOf;                                  % (station, layer) -> platform
peg.platforms    = platforms;                                   % station -> platforms
peg.stationNames = stationNames;
peg.layers = table((1:K).', layerKey, layerScale, layerSystem, layerShort, ...
    layerName, layerRshpVar, sum(M, 1).', sum(M1, 1).', ...
    accumarray(icLayer, 1, [K, 1]), accumarray(icLayer(~icInSk), 1, [K, 1]), ...
    'VariableNames', {'k', 'key', 'scale', 'system', 'short', 'name', 'rshpVar', ...
                      'nStationsInSk', 'nPlatforms', 'nIntra', 'nIntraNotInSk'});
peg.tau       = tau;
peg.tauMatrix = tauMat;
optsOut = rmfield(opts, "Layers");       % do not store a second copy of S
optsOut.LayersSource = layersSource;
peg.options = optsOut;
peg.counts = struct( ...
    "nStations",          N, ...
    "nPlatforms",         nP, ...
    "nInterchanges",      nnz(nPlat >= 2), ...
    "nLayers",            K, ...
    "nGEdges",            nE, ...
    "nGEdgesMultiLayer",  numel(ml), ...
    "nGEdgesConnector",   numel(conEdge), ...
    "nGEdgesExcluded",    nnz(uncClass == "excludedWithinLayer"), ...
    "nIntra",             nI, ...
    "nIntraNotInSk",      nnz(~icInSk), ...
    "nTransfer",          nX, ...
    "nConnector",         nC, ...
    "nEdges",             numedges(H), ...
    "nSuspectPhantom",    nnz(suspect), ...
    "nDroppedPlatforms",  nnz(drop));
peg.diagnostics = dgn;
peg.stationMin  = @pegStationMin;       % Ds = peg.stationMin(Dp, platforms)
peg.validation  = struct();


% =========================================================================
% 14. VALIDATION
% =========================================================================
if opts.Validate
    V = struct();
    isT = H.Edges.edgeType == "transfer";
    g   = H.Edges.GEdge;
    ps  = peg.pi(hs);                    % station of the first end platform
    pt  = peg.pi(ht);                    % station of the second end platform

    % --- 14.1 Projection of every PEG edge -----------------------------------
    % Intra and connector edges must join the two stations of their G edge
    % (in either order); transfer edges must stay inside one station.
    okLine = (ps(~isT) == sE(g(~isT)) & pt(~isT) == tE(g(~isT))) | ...
             (ps(~isT) == tE(g(~isT)) & pt(~isT) == sE(g(~isT)));
    okTrans = ps(isT) == pt(isT);
    V.edgeProjection = all(okLine) && all(okTrans);

    % --- 14.2 Costs of every PEG edge ----------------------------------------
    % intra: the G cost exactly; transfer: tau(k,l) of its two layers;
    % connector: G cost + tau(k,l), G cost, or tau(k,l) by ConnectorMode.
    isI = H.Edges.edgeType == "intra";
    isC = H.Edges.edgeType == "connector";
    tauEdge = tauMat(sub2ind([K, K], H.Edges.layerA, H.Edges.layerB));
    switch opts.ConnectorMode
        case "addTau",  wConn = H.Edges.wG(isC) + tauEdge(isC);
        case "keep",    wConn = H.Edges.wG(isC);
        case "tauOnly", wConn = tauEdge(isC);
    end
    V.edgeWeights = all(H.Edges.Weight(isI) == wGall(g(isI))) && ...
                    all(H.Edges.Weight(isT) == tauEdge(isT)) && ...
                    all(H.Edges.Weight(isC) == wConn);

    % --- 14.3 Coverage of every G edge ---------------------------------------
    represented = false(nE, 1);
    represented(g(~isT)) = true;
    droppedOnPurpose = false(nE, 1);
    if opts.ExcludedEdgeMode == "drop"
        droppedOnPurpose(unc(uncClass == "excludedWithinLayer")) = true;
    end
    V.edgeCoverage = all(represented | droppedOnPurpose);
    V.nGEdgesNotRepresented = nnz(~represented);

    % --- 14.4 Station distances at tau = 0 -----------------------------------
    % Remove the penalty from every edge (Weight - tauAdded), compute all
    % platform distances, reduce them to stations, and compare with G.
    Gw = G;
    Gw.Edges.Weight = wGall;             % G costs, whatever WeightVar is
    DG = distances(Gw);                  % station distances on G
    H0 = H;
    H0.Edges.Weight = H.Edges.Weight - H.Edges.tauAdded;
    D0 = pegStationMin(distances(H0), platforms);
    finG = isfinite(DG);
    fin0 = isfinite(D0);
    V.samePairsConnected = isequal(finG, fin0);
    both = finG & fin0;
    V.maxAbsDevTau0 = max([0; abs(D0(both) - DG(both))]);
    tol = 1e-9 * max(1, max(DG(finG)));  % floating-point tolerance
    V.exactAtTau0 = V.samePairsConnected && V.maxAbsDevTau0 <= tol;
    V.exactExpected = opts.ConnectorMode ~= "tauOnly" && ~any(drop(:)) && ...
        ~(opts.ExcludedEdgeMode == "drop" && any(uncClass == "excludedWithinLayer"));

    % --- 14.5 Effect of the requested tau ------------------------------------
    % Station distance minus G distance over connected, distinct station
    % pairs; positive values are the cost of the transfers on the new
    % shortest paths.
    Dt  = pegStationMin(distances(H), platforms);
    off = finG & ~eye(N);
    dev = Dt(off) - DG(off);
    V.devAtTau = struct("max", max(dev), "mean", mean(dev), ...
        "median", median(dev), "min", min(dev), ...
        "shareIncreased", mean(dev > tol));

    V.passed = V.edgeProjection && V.edgeWeights && V.edgeCoverage && ...
        (V.exactAtTau0 || ~V.exactExpected);
    peg.validation = V;
    if ~V.passed
        warning("buildPEG:validation", ...
            "PEG validation failed; inspect peg.validation and peg.diagnostics.");
    end
end


% =========================================================================
% 15. SUMMARY
% =========================================================================
if opts.Verbose
    if isscalar(tau)
        tauTxt = sprintf("tau = %g", tau);
    else
        offDiag = tauMat(~eye(K));
        tauTxt = sprintf("tau matrix, %g to %g", min(offDiag), max(offDiag));
    end
    fprintf("buildPEG: %d stations -> %d platforms in %d layers (%d interchanges); %s\n", ...
        N, nP, K, nnz(nPlat >= 2), tauTxt);
    fprintf("  intra edges     : %d (%d from S^k, %d excluded within-layer G edges kept)\n", ...
        nI, nnz(icInSk), nnz(~icInSk));
    fprintf("  transfer edges  : %d\n", nX);
    fprintf("  connector edges : %d for %d G edges (%s)\n", nC, numel(conEdge), opts.ConnectorMode);
    fprintf("  G edges in >1 layer: %d; suspected cross-product platforms: %d (%d dropped)\n", ...
        numel(ml), nnz(suspect), nnz(drop));
    if opts.Validate
        fprintf("  validation      : projection %s, costs %s, coverage %s; tau = 0 distances %s G (max |dev| %.3g)\n", ...
            local_okTxt(V.edgeProjection), local_okTxt(V.edgeWeights), local_okTxt(V.edgeCoverage), ...
            local_tf(V.exactAtTau0, "equal", "differ from"), V.maxAbsDevTau0);
        fprintf("                    at requested tau: station distances +%.4g on average, +%.4g at most; %.1f%% of station pairs longer\n", ...
            V.devAtTau.mean, V.devAtTau.max, 100 * V.devAtTau.shareIncreased);
    end
end

end


% =========================================================================
% LOCAL FUNCTIONS
% =========================================================================

function T = local_defaultLayerInfo()
%LOCAL_DEFAULTLAYERINFO  Codes, names and ridership columns of the 15 NEC
%   layers, keyed by the (scale, system) labels used in G.Nodes: the values
%   of necNames().layers. Short codes match the rshp_<code> node variables
%   (rshpVarNames in bosWashMain.m); display names match sysNames there.
scale  = ["Commuter"; "Commuter"; "Commuter"; "Commuter"; "Commuter"; ...
          "Commuter"; "Commuter"; "Commuter"; "National"; "Urban"; ...
          "Urban"; "Urban"; "Urban"; "Urban"; "Urban"];
system = ["CT Line"; "LIRR"; "MARC"; "MBTA"; "MetroNorth"; ...
          "NJT"; "Philadelphia"; "VRE"; "Amtrak"; "Baltimore"; ...
          "MBTA"; "NYC"; "PATH"; "Philadelphia"; "WMATA"];
short  = ["CTRail"; "LIRR"; "MARC"; "MBTACom"; "MNR"; ...
          "NJT"; "SEPTAReg"; "VRE"; "Amtrak"; "Baltimore"; ...
          "T"; "NYC"; "PATH"; "SEPTAMetro"; "WMATA"];
name   = ["CT Rail"; "LIRR"; "MARC"; "MBTA Commuter"; "Metro-North"; ...
          "NJ Transit"; "SEPTA Regional"; "VRE"; "Amtrak"; "MTA (Baltimore)"; ...
          "MBTA Subway"; "NYC Subway"; "PATH"; "SEPTA Metro"; "Washington Metro"];
rshpVar = "rshp_" + short;
T = table(scale, system, short, name, rshpVar);
end

function v = local_toStrVec(val)
%LOCAL_TOSTRVEC  One station's scale or system entry as a string column: a
%   char gives one element, a cell array one element per entry.
if iscell(val)
    v = string(val(:));
else
    v = string(val);
end
end

function col = local_missingLike(col0, n)
%LOCAL_MISSINGLIKE  n rows of "missing" values of the same class and width
%   as the table variable col0 (NaN, <missing>, <undefined>, NaT, false,
%   0 for integers, '' for cells).
col = col0(ones(n, 1), :);
if iscell(col)
    col(:) = {''};
elseif islogical(col)
    col(:) = false;
elseif isinteger(col)
    col(:) = 0;
else
    col(:) = missing;
end
end

function s = local_layerList(mask, shorts)
%LOCAL_LAYERLIST  For each row of a logical station-by-layer mask, the
%   comma-separated short codes of the true layers.
s = strings(size(mask, 1), 1);
for r = 1:size(mask, 1)
    s(r) = strjoin(shorts(mask(r, :)), ", ");
end
end

function t = local_okTxt(tf)
%LOCAL_OKTXT  "OK" or "FAILED" for the summary line.
t = local_tf(tf, "OK", "FAILED");
end

function t = local_tf(tf, a, b)
%LOCAL_TF  a if tf is true, b otherwise.
if tf
    t = a;
else
    t = b;
end
end
