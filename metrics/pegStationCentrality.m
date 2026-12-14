function [M, info] = pegStationCentrality(H, peg, opts)
%PEGSTATIONCENTRALITY  Station-level importance metrics on a PEG.
%
%   [M, info] = PEGSTATIONCENTRALITY(H, peg) computes, for every station of
%   the NEC, the six importance metrics of the Rev1 connected lens on the
%   platform-expanded graph H (buildPEG.m), with transfer penalty tau:
%
%     degree           number of distinct neighbouring stations
%     closeness        MATLAB's closeness, (A/(N-1))^2 / sum of distances,
%                      on station distances d_ij(tau)
%     betweenness      MATLAB's (unordered-pair) betweenness, counting
%                      shortest station sequences at their cheapest
%                      realization, exact ties as in centrality()
%     rwbc             ridership-weighted betweenness as in rwbc.m
%                      (ordered pairs, OD weights, share of all trips), on
%                      the trips OD, or the gravity model's on d_ij(tau)
%     efficiencyDelta  single-node efficiency loss 1 - E(-i)/E, removing
%                      every platform of station i (Rev1 semantics)
%     domirank         DomiRank on the station graph obtained by merging
%                      each station's platforms (domirankStation.m; Rev1's
%                      settings unless DomiRank is given)
%
%   [M, info] = PEGSTATIONCENTRALITY(H, peg, Name=Value) sets options.
%
%   At tau = 0 on the intact PEG every metric reproduces the Rev1 value on
%   G (tests/testPEGStationMetrics.m). Degree and DomiRank do not depend on
%   tau: they read which stations are joined (weighted DomiRank also the G
%   cost of each link), never the transfer penalty; after a single-system
%   closure they reflect the edges that system no longer runs. H may have
%   platforms removed: stations with no platform left get NaN, and a
%   station keeps its value while any platform remains.
%
%   Errors: pegStationCentrality:metric for an unknown metric name; the
%   functions it calls raise their own (pegBrandes:cost, domirankStation).
%
% -------------------------------------------------------------------------
% INPUTS
% -------------------------------------------------------------------------
%   H    PEG graph from buildPEG.m (scalar tau for betweenness and rwbc),
%        or a subgraph of it with platforms removed.
%   peg  Struct from buildPEG.m for the intact network.
%
% NAME-VALUE OPTIONS  (default in brackets)
%   Metrics            [all six] string array, any of "degree",
%                      "closeness", "betweenness", "rwbc",
%                      "efficiencyDelta", "domirank".
%   OD                 [] N-by-N trips for rwbc; its diagonal and the rows
%                      and columns of removed stations are set to 0. Empty:
%                      the gravity model on the current station distances
%                      (gravityOD with Rev1's model: power law, alpha 1.5,
%                      doubly constrained), i.e. recomputed for each tau.
%                      stationMetrics.m passes the run's corridor trips.
%   Ridership          [] N-by-1 station productions for the gravity model.
%                      Empty: H.Nodes.rshpStation, the station totals
%                      G.Nodes.rshp as buildPEG.m writes them, or the run's
%                      connected-lens ridership net.rshp in a PEG of
%                      buildRepresentation.m (D17; tracker row 27).
%   BetweennessTol     [0] tie tolerance for betweenness; 0 = exact, as in
%                      MATLAB's centrality().
%   RWBCTol            [] tie tolerance for rwbc. Empty: the rwbc.m rule,
%                      1e-12 * max(1, max G cost) * max(1, N).
%   EfficiencyMode     ["station"] "station": remove all platforms of each
%                      station (Rev1). "platform": also remove each platform
%                      alone and return M.efficiencyDeltaPlatform (one value
%                      per platform: the layer-only loss of comment 4).
%   UseParallel        [false] parfor over the removals of the efficiency
%                      loss (Parallel Computing Toolbox). Workers sum with
%                      one computational thread, so the values can differ
%                      from the serial ones in the last bits (tier 2).
%   DomiRank           [struct()] DomiRank settings, the fields of
%                      cfg.domirank (necConfig.m), passed to
%                      domirankStation.m; missing fields take Rev1's values:
%                      the adjacency weighted by the G cost, the Euler
%                      recursion and automatic sigma, as Rev1's
%                      domirank(G, 'Analytical', false). The merged graph's
%                      edges carry the G cost, so "binary" (D22) and
%                      "weighted" read the same graph (tracker row 31).
%   Verbose            [true] print timings.
%
% -------------------------------------------------------------------------
% OUTPUTS
% -------------------------------------------------------------------------
%   M     struct: one N-by-1 field per requested metric (NaN for removed
%         stations), plus
%           D        N-by-N station distances d_ij(tau)
%           alive    N-by-1 stations with a platform left
%           OD       N-by-N trips used for rwbc (with rwbc only)
%           efficiencyDeltaPlatform  numnodes(H)-by-1 (platform mode only)
%   info  struct: tau (peg.tau) and timings (seconds by step); with
%         betweenness or rwbc, stateGraph (nStates, nTransitions); with
%         betweenness, betweenness (pegBrandes's info: tol, nSources,
%         nStates, nTransitions, maxSigma); with rwbc, rwbc (the same, and
%         totalTrips) and, when the trips are modeled, gravity (gravityOD's
%         info); with efficiencyDelta, E0 (the station efficiency of H);
%         with domirank, domirank (domirankStation.m's diagnostics).
%
% EXAMPLE
%   [H, peg] = buildPEG(net.G, 2, Layers=net.S);
%   M = pegStationCentrality(H, peg);
%   x = M.rwbc(net.stationIdx{k});   % connected lens of layer k
%
% See also BUILDPEG, PEGSTATIONDISTANCES, PEGSTATEGRAPH, PEGBRANDES,
%          GRAVITYOD, PEGNETWORKEFFICIENCY, DOMIRANKSTATION, RWBC.

arguments
    H (1,1) graph
    peg (1,1) struct
    opts.Metrics (1,:) string = ["degree", "closeness", "betweenness", ...
        "rwbc", "efficiencyDelta", "domirank"]
    opts.OD = []
    opts.Ridership = []
    opts.BetweennessTol (1,1) double {mustBeNonnegative} = 0
    opts.RWBCTol = []
    opts.EfficiencyMode (1,1) string {mustBeMember(opts.EfficiencyMode, ...
        ["station", "platform"])} = "station"
    opts.UseParallel (1,1) logical = false
    opts.DomiRank (1,1) struct = struct()
    opts.Verbose (1,1) logical = true
end

% The requested metrics; an unknown name is an error.
known = ["degree", "closeness", "betweenness", "rwbc", "efficiencyDelta", "domirank"];
bad = setdiff(opts.Metrics, known);
if ~isempty(bad)
    error("pegStationCentrality:metric", "Unknown metric(s): %s", strjoin(bad, ", "));
end
want = @(name) any(opts.Metrics == name);

% M and info are filled section by section.
N = numel(peg.platforms);                 % stations of the intact network
info = struct("tau", peg.tau, "timings", struct());
M = struct();

% =========================================================================
% 1. STATION DISTANCES (all path-based metrics start here)
% =========================================================================
t0 = tic;
[D, alive, plat] = pegStationDistances(H, peg);
aliveIx = find(alive);
M.D = D;
M.alive = alive;
info.timings.distances = toc(t0);

% =========================================================================
% 2. STATION GRAPH OBTAINED BY MERGING PLATFORMS (degree, DomiRank)
% =========================================================================
% Two present stations are adjacent when at least one intra or connector
% edge joins their platforms. The edge carries the G cost (wG), the
% smallest of the joining edges', never the transfer penalty: these
% metrics describe which stations are joined.
[ha, hb] = findedge(H);
isLine = H.Edges.edgeType ~= "transfer";
si = H.Nodes.stationIdx(ha(isLine));
sj = H.Nodes.stationIdx(hb(isLine));
[uP, ~, g] = unique([min(si, sj), max(si, sj)], "rows");
wP = accumarray(g, H.Edges.wG(isLine), [size(uP, 1), 1], @min);

% --- 2.1 Degree ------------------------------------------------------------
if want("degree")
    deg = accumarray([uP(:, 1); uP(:, 2)], 1, [N, 1]);
    deg(~alive) = NaN;
    M.degree = deg;
end

% --- 2.2 DomiRank ----------------------------------------------------------
if want("domirank")
    t0 = tic;
    map = zeros(N, 1);
    map(aliveIx) = 1:numel(aliveIx);      % station -> node of the merged graph
    % Edges weighted by the G cost; domirankStation reads the weights
    % ("weighted", as Rev1) or only the links ("binary", D22).
    Gm = graph(map(uP(:, 1)), map(uP(:, 2)), wP, numel(aliveIx));
    [gam, info.domirank] = domirankStation(Gm, opts.DomiRank);
    dr = nan(N, 1);
    dr(aliveIx) = gam;
    M.domirank = dr;
    info.timings.domirank = toc(t0);
end

% =========================================================================
% 3. CLOSENESS (MATLAB's definition on station distances)
% =========================================================================
% c(i) = (A_i/(n-1))^2 / C_i, with A_i the number of stations reachable
% from i, C_i the sum of their distances and n the number of present
% stations; 0 when nothing is reachable (as centrality() returns).
if want("closeness")
    Da = D(alive, alive);
    na = size(Da, 1);
    Da(1:na + 1:end) = Inf;               % exclude i itself
    fin = isfinite(Da);
    Ai = sum(fin, 2);
    Dz = Da;
    Dz(~fin) = 0;
    Ci = sum(Dz, 2);
    cc = zeros(na, 1);
    pos = Ai > 0;
    cc(pos) = (Ai(pos) / (na - 1)) .^ 2 ./ Ci(pos);
    clo = nan(N, 1);
    clo(aliveIx) = cc;
    M.closeness = clo;
end

% =========================================================================
% 4. BETWEENNESS AND RWBC (station-path counting on the state graph)
% =========================================================================
if want("betweenness") || want("rwbc")
    t0 = tic;
    SG = pegStateGraph(H, peg);
    info.stateGraph = struct("nStates", SG.nStates, "nTransitions", numel(SG.src));
    info.timings.stateGraph = toc(t0);
end

% --- 4.1 Betweenness: unit weights, exact ties, unordered pairs -----------
if want("betweenness")
    t0 = tic;
    [Cb, binfo] = pegBrandes(SG, [], opts.BetweennessTol);
    M.betweenness = Cb / 2;               % MATLAB counts each unordered pair once
    info.betweenness = binfo;
    info.timings.betweenness = toc(t0);
end

% --- 4.2 RWBC: OD weights, rwbc.m tolerance, share of all trips ----------
if want("rwbc")
    t0 = tic;
    OD = opts.OD;
    if isempty(OD)
        rs = opts.Ridership;
        if isempty(rs)
            % Station ridership from the platforms (every platform of a
            % station carries the same station total).
            rs = nan(N, 1);
            rs(H.Nodes.stationIdx) = H.Nodes.rshpStation;
        end
        rs(~alive) = 0;                    % removed stations produce no trips
        [OD, ginfo] = gravityOD(D, rs, true);
        info.gravity = ginfo;
    end
    OD = full(double(OD));
    OD(1:N + 1:end) = 0;                   % no self-trips
    OD(~alive, :) = 0;                     % trips of removed stations are ignored
    OD(:, ~alive) = 0;
    tolR = opts.RWBCTol;
    if isempty(tolR)
        wMax = max([1; H.Edges.wG(isLine)]);
        tolR = 1e-12 * wMax * max(1, N);   % rwbc.m: 1e-12 * max(1,max w) * max(1,n)
    end
    [Cr, rinfo] = pegBrandes(SG, OD, tolR);
    totalTrips = sum(OD, "all");
    M.rwbc = Cr / totalTrips;              % fraction of all trips, as rwbc.m
    M.OD = OD;
    info.rwbc = rinfo;
    info.rwbc.totalTrips = totalTrips;
    info.timings.rwbc = toc(t0);
end

% =========================================================================
% 5. SINGLE-NODE EFFICIENCY LOSS
% =========================================================================
% Rev1: efficiencyDelta = 1 - E(G without i) / E(G), fixed denominator
% N0*(N0-1). Here E is the station-level PEG efficiency and "without i"
% removes every platform of station i.
if want("efficiencyDelta")
    t0 = tic;
    E0 = pegNetworkEfficiency(H, peg);
    info.E0 = E0;
    nP = numnodes(H);
    ed = nan(N, 1);
    edLoc = nan(numel(aliveIx), 1);
    platLoc = plat(aliveIx);
    % Each present station's platforms removed in turn, on the workers of a
    % parallel pool (UseParallel) or in this session.
    if opts.UseParallel
        parfor r = 1:numel(aliveIx)
            keep = true(nP, 1);
            keep(platLoc{r}) = false;
            edLoc(r) = 1 - pegNetworkEfficiency(subgraph(H, find(keep)), peg) / E0;
        end
    else
        for r = 1:numel(aliveIx)
            keep = true(nP, 1);
            keep(platLoc{r}) = false;
            edLoc(r) = 1 - pegNetworkEfficiency(subgraph(H, find(keep)), peg) / E0;
        end
    end
    ed(aliveIx) = edLoc;
    M.efficiencyDelta = ed;

    % Optional: each platform alone (single-system closure of one station).
    if opts.EfficiencyMode == "platform"
        edp = nan(nP, 1);
        if opts.UseParallel
            parfor p = 1:nP
                keep = true(nP, 1);
                keep(p) = false;
                edp(p) = 1 - pegNetworkEfficiency(subgraph(H, find(keep)), peg) / E0;
            end
        else
            for p = 1:nP
                keep = true(nP, 1);
                keep(p) = false;
                edp(p) = 1 - pegNetworkEfficiency(subgraph(H, find(keep)), peg) / E0;
            end
        end
        M.efficiencyDeltaPlatform = edp;
    end
    info.timings.efficiencyDelta = toc(t0);
end

% =========================================================================
% 6. SUMMARY
% =========================================================================
if opts.Verbose
    tt = info.timings;
    fn = string(fieldnames(tt)).';
    parts = strings(1, numel(fn));
    for q = 1:numel(fn)
        parts(q) = sprintf("%s %.1f s", fn(q), tt.(fn(q)));
    end
    fprintf("pegStationCentrality: tau = %s, %d of %d stations present; %s\n", ...
        mat2str(peg.tau), numel(aliveIx), N, strjoin(parts, ", "));
end
end
