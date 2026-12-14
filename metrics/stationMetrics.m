function m = stationMetrics(R, cfg, opts)
%STATIONMETRICS  The six station metrics in the connected and isolated lenses.
%
%   m = STATIONMETRICS(R, cfg) is the fourth pipeline step (NEC_main.m
%   Section 4). It needs R.net (loadNetwork), R.rep (buildRepresentation)
%   and R.od (tripDemand), and computes, as bosWashMain.m Sections 3, 4
%   and 6 did:
%     degree           centrality(G, "degree")
%     closeness        centrality(G, "closeness", Cost = G.Edges.Weight)
%     efficiencyDelta  1 - E(G without i) / E(G): single-station efficiency
%                      loss (calcNodeRmImportance, networkEfficiency), with
%                      the denominator N0*(N0-1) of the intact graph
%     betweenness      centrality(G, "betweenness", Cost = G.Edges.Weight)
%     rwbc             ridership-weighted betweenness, rwbc(G, T)
%     domirank         DomiRank with automatic sigma (domirankStation.m,
%                      settings cfg.domirank): Rev1's domirank(G,
%                      "Analytical", false) under the rev1 preset; binary
%                      adjacency (D22), the analytical solve (D34) and the
%                      rounded search (D37) under rev2
%   The connected lens computes them on the corridor graph G and restricts
%   them to each layer; the isolated lens computes them on each layer
%   subgraph S{k} alone, with the layer's own trips. The connected-lens
%   efficiency loss uses the weights of net.Geff (cfg.efficiencyWeights:
%   haversine as Rev1 ran it, or segment lengths, D18); that of the
%   isolated lens the costs of S{k} (segment lengths) in both presets, with
%   the layer's own station count in its denominator.
%
%   With representation "PEG" (D30) the connected lens is computed on the
%   platform-expanded graph at transfer penalty tau instead
%   (pegStationCentrality.m on R.rep.H, with the corridor trips R.od, which
%   tripDemand.m computes on the PEG's station distances): the same six
%   metrics, defined on stations, with every change of system costing
%   tau; the efficiency loss on R.rep.Heff for haversine weights. The
%   isolated lens is the same in both representations: a layer alone has
%   no transfers between systems. At tau = 0 the two representations agree
%   within the tier 2 bound (tests/testRepresentationEquivalence.m).
%
%   With representation "G" and the rev1 settings the results equal the
%   Rev1 values bit for bit (decision D32, tier 1). DomiRank depends only
%   on which stations are linked (D7), so the PEG path computes it on the
%   station graph merged from the platforms, which links the same pairs as
%   G: under binary adjacency the two paths give the same scores bit for bit
%   (tracker row 31).
%
%   m = STATIONMETRICS(R, cfg, Metrics=names) computes only the named
%   metrics (necNames().metrics.name), in both lenses: the experiment
%   runner's gravity configurations need RWBC alone, the one metric the
%   gravity model changes (decision D43; tracker row 35). Each metric is
%   computed as in a full call, so its values are the same bit for bit.
%
%   Errors: stationMetrics:metric for an unknown metric name,
%   stationMetrics:representation for a representation other than "G" or
%   "PEG", and stationMetrics:pegSize when the PEG path returns a vector
%   that is not N0-by-1.
%
% INPUT
%   R     run state with R.net (loadNetwork), R.rep (buildRepresentation)
%         and R.od (tripDemand: corridor.T, the corridor trips of RWBC, and
%         layer(k).T, each layer's own)
%   cfg   configuration (necConfig): domirank, and parallel (the efficiency
%         loss on the PEG on a parallel pool); efficiencyWeights acts
%         through R.net.Geff and R.rep.Heff
%
% OUTPUT  m, the metrics part of the run state R:
%   names       1-by-6 metric names, in the order of necNames().metrics (the
%               named ones only with Metrics)
%   connected   struct of N0-by-1 vectors over the stations of G
%   isolated    K-by-1 struct array; vectors over the stations of S{k}
%   connectedInLayer  K-by-1 struct array: connected values of the stations
%               of S{k} (bosWashMain.m's pS(k).<metric>.NoN)
%   ratio       K-by-1 struct array: isolated-to-connected ratios, as
%               bosWashMain.m Section 6 defines them (pS(k).<metric>.ratio)
%   efficiencyRemoval  struct: P, N0-by-1 corridor efficiency without each
%               station (on the PEG, E0*(1 - efficiency loss)), and E0, the
%               intact corridor efficiency
%   info        diagnostics: rwbc (the corridor's RWBC info, from rwbc.m or
%               pegBrandes.m), domirank (the corridor's converged and info),
%               domirankLayersConverged (K-by-1), timings (seconds by step),
%               and on the PEG peg, pegStationCentrality's info without its
%               DomiRank part
%   domirankDiagnostics  table, one row per network (the corridor, then the
%               15 layers of the isolated lens): its size, the settings, the
%               spectrum (lambda_min, lambda_max), the paper's bound, the
%               chosen sigma, its share of the bound and the tied minima,
%               the search objective, and the convergence of the final
%               solve (domirankStation.m; D22, tracker row 31)
%   domirankSearch  (K+1)-by-1 struct array, in the table's order: network,
%               the sigma grid and the objective at each of its values
%   (Without DomiRank among the metrics, the two DomiRank fields are empty,
%   and without the efficiency loss efficiencyRemoval holds NaN.)
%
% See also RANKSTATIONS, TRIPDEMAND, RWBC, NETWORKEFFICIENCY,
%          PEGSTATIONCENTRALITY, DOMIRANKSTATION, NECNAMES.

arguments
    R (1,1) struct
    cfg (1,1) struct
    opts.Metrics (1,:) string = strings(1, 0)
end

% Only the representations "G" and "PEG".
if ~ismember(R.rep.kind, ["G", "PEG"])
    error("stationMetrics:representation", "Unknown representation ""%s"".", R.rep.kind);
end

% The metrics to compute: all six, or those named, in necNames order.
net = R.net;
nm = necNames();
names = nm.metrics.name.';
if ~isempty(opts.Metrics)
    bad = setdiff(opts.Metrics, names);
    if ~isempty(bad)
        error("stationMetrics:metric", "Unknown metric(s): %s.", strjoin(bad, ", "));
    end
    names = names(ismember(names, opts.Metrics));
end
want = @(name) any(names == name);
% The corridor graph, its station count and the layers.
G = net.G;
N0 = net.N0;
K = numel(net.S);
info = struct("timings", struct());
dgC = [];                     % the corridor's DomiRank diagnostics

if R.rep.kind == "PEG"
    % --- 1. Connected lens: the PEG at tau (D30) ---------------------------
    [c, P, E0, info, dgC] = local_pegConnected(R, cfg, info, names);
else
    % --- 1. Connected lens: the corridor graph G (bosWashMain.m Sections 3-4)
    % RWBC on the corridor trips.
    if want("rwbc")
        t0 = tic;
        [rwBC, info.rwbc] = rwbc(G, R.od.corridor.T, false);
        info.timings.rwbc = toc(t0);
    end

    % Efficiency without each station (P) and intact (E0), on net.Geff's
    % costs; NaN without the efficiency loss.
    P = nan(N0, 1);
    E0 = NaN;
    if want("efficiencyDelta")
        t0 = tic;
        pEff = local_effParams(net.Geff, N0);
        P = calcNodeRmImportance(G, pEff, @networkEfficiency);   % efficiency without each station
        E0 = networkEfficiency(ones(N0, 1), pEff);
        info.timings.efficiencyDelta = toc(t0);
    end

    % MATLAB's centrality() on G's costs, and efficiencyDelta = 1 - P/E0.
    t0 = tic;
    c = struct();
    if want("degree")
        c.degree = centrality(G, "degree");
    end
    if want("closeness")
        c.closeness = centrality(G, "closeness", Cost = G.Edges.Weight);
    end
    if want("efficiencyDelta")
        c.efficiencyDelta = 1 - (P ./ E0);
    end
    if want("betweenness")
        c.betweenness = centrality(G, "betweenness", Cost = G.Edges.Weight);
    end
    if want("rwbc")
        c.rwbc = rwBC;
    end
    info.timings.centrality = toc(t0);
    % DomiRank (domirankStation.m, cfg.domirank) and its diagnostics.
    if want("domirank")
        t0 = tic;
        [c.domirank, dgC] = domirankStation(G, cfg.domirank);
        info.domirank = struct("converged", dgC.converged, "info", dgC.info);
        info.timings.domirank = toc(t0);
    end
end

% --- 2. Isolated lens: each layer alone (bosWashMain.m Section 6) -----------
t0 = tic;
% Per layer: the isolated values, the connected values of its stations and
% their ratios.
iso = repmat(local_emptyMetrics(names), K, 1);
inLayer = iso;
ratio = iso;
info.domirankLayersConverged = false(K, 1);
dgL = cell(K, 1);
for k = 1:K
    gk = net.S{k};
    % The metrics on S{k} alone, with the layer's own trips for RWBC and
    % its own station count in the efficiency loss's denominator.
    pk = local_effParams(gk, numnodes(gk));
    x = struct();
    if want("betweenness")
        x.betweenness = centrality(gk, "betweenness", Cost = gk.Edges.Weight);
    end
    if want("rwbc")
        [x.rwbc, ~] = rwbc(gk, R.od.layer(k).T, false);
    end
    if want("closeness")
        x.closeness = centrality(gk, "closeness", Cost = gk.Edges.Weight);
    end
    if want("efficiencyDelta")
        x.efficiencyDelta = 1 - (calcNodeRmImportance(gk, pk, @networkEfficiency) ./ ...
            networkEfficiency(ones(height(gk.Nodes), 1), pk));
    end
    if want("degree")
        x.degree = centrality(gk, "degree");
    end
    if want("domirank")
        [x.domirank, dgL{k}] = domirankStation(gk, cfg.domirank);
        info.domirankLayersConverged(k) = dgL{k}.converged;
    end

    % Isolated values, the connected values of the layer's stations (idx,
    % their indices in G), and the ratios (bosWashMain.m Section 6).
    idx = net.stationIdx{k};
    for name = names
        iso(k).(name) = x.(name);
        inLayer(k).(name) = c.(name)(idx);
    end
    ratio(k) = local_ratios(iso(k), inLayer(k), names);
end
info.timings.isolated = toc(t0);

% The metrics part of the run state.
m = struct();
m.names = names;
m.connected = c;
m.isolated = iso;
m.connectedInLayer = inLayer;
m.ratio = ratio;
m.efficiencyRemoval = struct("P", P, "E0", E0);
m.info = info;
% The DomiRank table and searches; empty without DomiRank.
if want("domirank")
    [m.domirankDiagnostics, m.domirankSearch] = local_domirankTable(dgC, dgL, R);
else
    m.domirankDiagnostics = table();
    m.domirankSearch = struct("network", {}, "sigma", {}, "objective", {});
end
end


function [T, search] = local_domirankTable(dgC, dgL, R)
%LOCAL_DOMIRANKTABLE  The DomiRank diagnostics of the corridor (connected
%   lens) and of the 15 layers (isolated lens) as one table, and the sigma
%   searches as a struct array, in the same order.
%   dgC is the corridor's diagnostics struct and dgL the K-by-1 cell of the
%   layers'; T has the columns lens, network and graph, then those of cols.
if R.rep.kind == "PEG"
    corridor = "stations merged from the PEG";
else
    corridor = "G";
end
% One row per network: its lens, name and graph, then the diagnostics.
nets = ["corridor"; string(R.net.layers.name(:))];
lens = ["connected"; repmat("isolated", numel(dgL), 1)];
graphs = [corridor; repmat("S{k}", numel(dgL), 1)];
dgs = [{dgC}; dgL(:)];
cols = ["nStations", "nLinks", "nComponents", "adjacency", "solver", "bound", "search", ...
    "lambdaMin", "lambdaMax", "bipartite", "sigmaBound", "gridTop", "sigma", "share", ...
    "gridIndex", "gridPoints", "atGridTop", "tiedMinima", "objective", "gridSolved", ...
    "converged", "iterations", "residual", "deviation", "message", "seconds"];
rows = cell(numel(dgs), 1);
for i = 1:numel(dgs)
    s = dgs{i};
    v = cell(1, numel(cols));
    for j = 1:numel(cols)
        v{j} = s.(cols(j));
    end
    rows{i} = cell2table(v, VariableNames=cols);
end
T = [table(lens, nets, graphs, VariableNames=["lens", "network", "graph"]), vertcat(rows{:})];
search = struct("network", cellstr(nets), "sigma", cellfun(@(s) s.grid, dgs, UniformOutput=false), ...
    "objective", cellfun(@(s) s.objectiveCurve, dgs, UniformOutput=false));
end


function [c, P, E0, info, dg] = local_pegConnected(R, cfg, info, names)
%LOCAL_PEGCONNECTED  The connected-lens metrics named in names (all six in a
%   full run) on the PEG at R.rep.tau (pegStationCentrality.m), as N0-by-1
%   vectors in the node order of G, and the DomiRank diagnostics of the
%   merged station graph ([] without DomiRank).
%   R, cfg and info are those of the main function, and names the metrics
%   to compute; P and E0 are the efficiency without each station and
%   intact (NaN without the efficiency loss), and info gains timings.peg,
%   rwbc, domirank and peg.
rep = R.rep;
N0 = R.net.N0;
% pegStationCentrality's options: the corridor trips, the DomiRank
% settings and cfg.parallel.
args = {"OD", R.od.corridor.T, "DomiRank", cfg.domirank, ...
    "UseParallel", cfg.parallel, "Verbose", false};
% The metrics on H, and the efficiency loss too unless it has its own
% graph Heff (haversine weights, D18), handled after.
want = ["degree", "closeness", "betweenness", "rwbc", "domirank"];
want = want(ismember(want, names));
needEff = any(names == "efficiencyDelta");
sameGraph = isempty(rep.Heff);          % segment weights: the efficiency loss on H too
if sameGraph && needEff
    want = [want, "efficiencyDelta"];
end
t0 = tic;
M = struct();
pinfo = struct("timings", struct());
if ~isempty(want)
    [M, pinfo] = pegStationCentrality(rep.H, rep.peg, args{:}, "Metrics", want);
end
% The efficiency loss on Heff, with Heff's E0.
if ~sameGraph && needEff
    [Me, einfo] = pegStationCentrality(rep.Heff, rep.pegEff, "Metrics", "efficiencyDelta", ...
        "UseParallel", cfg.parallel, "Verbose", false);
    M.efficiencyDelta = Me.efficiencyDelta;
    pinfo.E0 = einfo.E0;
    pinfo.timings.efficiencyDelta = einfo.timings.efficiencyDelta;
end
info.timings.peg = toc(t0);
% N0-by-1 vectors in necNames order; another size is an error.
c = struct();
for name = ["degree", "closeness", "efficiencyDelta", "betweenness", "rwbc", "domirank"]
    if ~any(names == name)
        continue
    end
    c.(name) = M.(name)(:);
    if numel(c.(name)) ~= N0
        error("stationMetrics:pegSize", "pegStationCentrality returned %d values of %s for %d stations.", ...
            numel(c.(name)), name, N0);
    end
end
% Efficiency without each station, from the loss: P = E0*(1 - loss).
E0 = NaN;
P = nan(N0, 1);
if needEff
    E0 = pinfo.E0;
    P = E0 * (1 - c.efficiencyDelta);  % efficiency without each station
end
% Diagnostics: RWBC's, DomiRank's (moved out of info.peg), and the rest of
% pegStationCentrality's info.
if isfield(pinfo, "rwbc")
    info.rwbc = pinfo.rwbc;
end
dg = [];
if isfield(pinfo, "domirank")
    dg = pinfo.domirank;
    info.domirank = struct("converged", dg.converged, "info", dg.info);
    pinfo = rmfield(pinfo, "domirank");
end
info.peg = pinfo;
end


function p = local_effParams(G, N0)
%LOCAL_EFFPARAMS  The fields networkEfficiency.m reads: the graph whose
%   distances it sums, the station count of the intact graph, and the
%   switch for ridership weighting (off in Rev1).
p = struct("G", G, "numNodes", N0);
p.resOpts.weightByRshpTF = false;
end


function s = local_emptyMetrics(names)
%LOCAL_EMPTYMETRICS  Struct with one empty field per metric name.
s = struct();
for name = names
    s.(name) = [];
end
end


function r = local_ratios(x, n, names)
%LOCAL_RATIOS  Isolated-to-connected ratios exactly as bosWashMain.m
%   Section 6: betweenness, RWBC, closeness and DomiRank are rescaled to
%   [0, 1] within the layer first; degree and efficiency loss are not. A
%   station whose two values are both 0 gets the ratio 1. Only the metrics
%   in names (all six in a full run), in the order of necNames().metrics.
%   x holds the isolated values and n the connected ones, each a struct
%   with one vector per metric; r has one ratio vector per metric.
r = struct();
for name = names
    if ismember(name, ["degree", "efficiencyDelta"])
        a = x.(name);
        b = n.(name);
    else
        a = rescale(x.(name), 0, 1);
        b = rescale(n.(name), 0, 1);
    end
    v = a ./ b;
    v(a == 0 & b == 0) = 1;
    r.(name) = v;
end
end
