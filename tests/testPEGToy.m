classdef testPEGToy < matlab.unittest.TestCase
%TESTPEGTOY  Brute-force check of the station-level PEG functions.
%
%   results = runtests("tests/testPEGToy.m");
%   table(results)
%
%   Builds an 11-station, 3-system toy network that contains every case the
%   station-level functions must handle, and compares pegStationDistances,
%   pegNetworkEfficiency and pegStationCentrality (degree, closeness,
%   betweenness, RWBC) with an independent brute-force computation that
%   enumerates every simple station path, prices it at its minimum number
%   of transfers by dynamic programming over systems, and counts shortest
%   paths directly.
%
%   Cases covered
%     * a G edge run by two systems in parallel (X-Y, systems A and B);
%     * a transfer that can be made at either of two stations (X or Y);
%     * paths tied at tau = 0 whose tie is broken by a transfer at tau > 0
%       (Y-a2-Z on A versus Y-b2-Z on B);
%     * a three-system interchange (Z) and a connector between separate
%       station nodes of different systems (w1-c2);
%     * a layer-only (single-system) closure and a whole-station closure;
%     * an isolated station with no edges (as the NEC's Auto Train station).
%   Edge costs and tau are multiples of 0.25, so every path cost is exact in
%   binary floating point and exact tie tests are safe.
%
%   Tests
%     compareWithBruteForce  for tau in {0, 1, 2, 4, 8} and each removal
%                    (none; system A at Y; station Z): buildPEG's validation
%                    passes; on the stations still present, distances and
%                    degree equal the brute force exactly, efficiency and
%                    closeness within 1e-14, betweenness and RWBC within
%                    1e-12. At tau = 0 betweenness and RWBC are also within
%                    1e-12, and closeness within 1e-14, of MATLAB's
%                    centrality() and rwbc.m on the merged station graph
%                    (the Rev1 functions).
%     spotChecks     by brute force, the tie between Y-a2-Z and Y-b2-Z gives
%                    2 shortest a1 -> Z station paths at tau = 0 and 1 at
%                    tau = 2, and the parallel X-Y edge and the free choice
%                    of transfer station leave one a1 -> b2 path at tau = 2;
%                    with system A closed at Y and tau = 2,
%                    pegStationDistances gives d(a1,Y) = 4.5 and, round
%                    through Z, d(a1,a2) = 10.
%   Reads no file, so it runs in the unit suite (untagged). A few seconds.
%
% See also PEGSTATIONDISTANCES, PEGNETWORKEFFICIENCY, PEGSTATIONCENTRALITY,
% BUILDPEG, RWBC, TESTSTRESSTESTPEG.

    properties (SetAccess = private)
        Toy       % the toy network: N, memb, eA, eB, eC, eConn, G, S, LI, W
    end

    methods (TestClassSetup)
        function setUp(tc)
            %SETUP  The NEC code folders on the path; the toy network.
            import matlab.unittest.fixtures.PathFixture
            root = string(fileparts(fileparts(mfilename("fullpath"))));
            tc.applyFixture(PathFixture(root));       % the repository root, which holds necPaths.m
            [~, folders] = necPaths(Add=false);       % the NEC code folders (tracker row 18)
            tc.applyFixture(PathFixture(folders));

            % Toy network: 11 stations on systems A, B and C
            names  = ["a1"; "X"; "Y"; "a2"; "b1"; "b2"; "Z"; "c1"; "c2"; "w1"; "iso"];
            N = numel(names);
            K = 3;                                       % systems: 1 = A, 2 = B, 3 = C
            % Station membership (N-by-K)
            memb = false(N, K);
            memb([1 2 3 4 7 10 11], 1) = true;           % A: a1 X Y a2 Z w1 iso (iso has no edge)
            memb([2 3 5 6 7], 2)    = true;              % B: X Y b1 b2 Z
            memb([7 8 9], 3)        = true;              % C: Z c1 c2
            % Intra edges per system: [station, station, cost]
            eA = [1 2 1; 2 3 1.5; 3 4 1; 4 7 1.25; 7 10 1];
            eB = [5 2 1.25; 2 3 1.5; 3 6 1; 6 7 1.25];
            eC = [7 8 2; 8 9 2];
            eConn = [10 9 1];                            % connector w1-c2 (no shared system)

            % Station graph G: one edge per station pair, union of all systems
            allE = unique([eA; eB; eC; eConn], "rows");
            [~, iu] = unique(sort(allE(:, 1:2), 2), "rows");
            allE = allE(iu, :);
            scaleOf  = ["Urban", "Commuter", "National"];
            systemOf = ["A", "B", "C"];
            sc = cell(N, 1); sy = cell(N, 1);
            for i = 1:N
                ks = find(memb(i, :));
                if isscalar(ks)
                    sc{i} = char(scaleOf(ks)); sy{i} = char(systemOf(ks));
                else
                    sc{i} = cellstr(scaleOf(ks)).'; sy{i} = cellstr(systemOf(ks)).';
                end
            end
            rshp = [10; 20; 30; 40; 7; 8; 50; 3; 4; 5; 1] * 1000;
            NT = table(cellstr(names), sc, sy, rshp, 'VariableNames', {'Name', 'scale', 'system', 'rshp'});
            G = graph(table(allE(:, 1:2), allE(:, 3), 'VariableNames', {'EndNodes', 'Weight'}), NT);

            % Layer subgraphs, as splitByScaleSys would produce them
            mkLayer = @(e, k) graph(table(cellstr(names(e(:, 1:2))), e(:, 3), ...
                'VariableNames', {'EndNodes', 'Weight'}), NT(memb(:, k), :));
            S = {mkLayer(eA, 1); mkLayer(eB, 2); mkLayer(eC, 3)};
            LI = table(scaleOf.', systemOf.', ["A"; "B"; "C"], ["Sys A"; "Sys B"; "Sys C"], ...
                ["rshp_A"; "rshp_B"; "rshp_C"], 'VariableNames', {'scale', 'system', 'short', 'name', 'rshpVar'});

            % A fixed OD matrix for RWBC (integers, zero diagonal)
            W = magic(N); W(1:N + 1:end) = 0;
            tc.Toy = struct("N", N, "memb", memb, "eA", eA, "eB", eB, "eC", eC, ...
                "eConn", eConn, "G", G, "S", {S}, "LI", LI, "W", W);
        end
    end

    methods (Test)
        function compareWithBruteForce(tc)
            %COMPAREWITHBRUTEFORCE  Each tau and removal against brute force.
            T = tc.Toy;
            N = T.N; memb = T.memb; eA = T.eA; eB = T.eB; eC = T.eC; eConn = T.eConn;
            G = T.G; S = T.S; LI = T.LI; W = T.W;
            taus = [0 1 2 4 8];
            removals = ["none", "layerY_A", "stationZ"];
            for tau = taus
                warning("off", "buildPEG:zeroTau");
                [H, peg] = buildPEG(G, tau, Layers=S, LayerInfo=LI, Verbose=false);
                warning("on", "buildPEG:zeroTau");
                tc.verifyTrue(peg.validation.passed, "buildPEG validation failed");
                for rm = removals
                    % --- the removal, in the PEG and the brute-force inputs ---
                    keep = true(numnodes(H), 1);
                    bm = memb; bA = eA; bB = eB; bC = eC; bConn = eConn;
                    switch rm
                        case "layerY_A"                     % system A closes at Y only
                            keep(peg.platformOf(3, 1)) = false;
                            bm(3, 1) = false;
                            bA(any(bA(:, 1:2) == 3, 2), :) = [];
                        case "stationZ"                     % Z closes for every system
                            keep(peg.platforms{7}) = false;
                            bm(7, :) = false;
                            bA(any(bA(:, 1:2) == 7, 2), :) = [];
                            bB(any(bB(:, 1:2) == 7, 2), :) = [];
                            bC(any(bC(:, 1:2) == 7, 2), :) = [];
                    end
                    Hx = subgraph(H, find(keep));

                    % --- functions under test ---
                    Dx = pegStationDistances(Hx, peg);
                    Ex = pegNetworkEfficiency(Hx, peg);
                    Mx = pegStationCentrality(Hx, peg, Metrics=["degree", "closeness", "betweenness", "rwbc"], ...
                        OD=W, Verbose=false);

                    % --- brute force ---
                    BF = local_bruteForce(N, bm, {bA, bB, bC}, bConn, tau, W);

                    % --- compare ---
                    alive = any(bm, 2);
                    label = sprintf("tau = %g, %s: ", tau, rm);
                    tc.verifyTrue(isequal(Dx(alive, alive), BF.D(alive, alive)), label + "distances");
                    tc.verifyLessThanOrEqual(abs(Ex - BF.E), 1e-14, label + "efficiency");
                    tc.verifyTrue(isequal(Mx.degree(alive), BF.degree(alive)), label + "degree");
                    tc.verifyLessThanOrEqual(max(abs(Mx.closeness(alive) - BF.closeness(alive))), 1e-14, ...
                        label + "closeness");
                    tc.verifyLessThanOrEqual(max(abs(Mx.betweenness(alive) - BF.betweenness(alive))), 1e-12, ...
                        label + "betweenness");
                    tc.verifyLessThanOrEqual(max(abs(Mx.rwbc(alive) - BF.rwbc(alive))), 1e-12, ...
                        label + "rwbc");

                    % --- at tau = 0: the Rev1 functions on the merged graph ---
                    if tau == 0
                        Gm = local_mergedGraph(N, {bA, bB, bC}, bConn, alive);
                        aIx = find(alive);
                        bcM = centrality(Gm, "betweenness", Cost = Gm.Edges.Weight);
                        clM = centrality(Gm, "closeness", Cost = Gm.Edges.Weight);
                        rwM = rwbc(Gm, W(aIx, aIx), false);
                        tc.verifyTrue(max(abs(Mx.betweenness(aIx) - bcM)) <= 1e-12 && ...
                            max(abs(Mx.closeness(aIx) - clM)) <= 1e-14 && ...
                            max(abs(Mx.rwbc(aIx) - rwM)) <= 1e-12, ...
                            label + "matches centrality() and rwbc.m on the merged graph");
                    end
                end
            end
        end

        function spotChecks(tc)
            %SPOTCHECKS  Expected path counts and distances on the toy.
            T = tc.Toy;
            N = T.N; memb = T.memb; eA = T.eA; eB = T.eB; eC = T.eC; eConn = T.eConn;
            G = T.G; S = T.S; LI = T.LI; W = T.W;
            % (a) The tie between Y-a2-Z (system A) and Y-b2-Z (system B)
            %     splits a1->Z paths at tau = 0 and goes to the A route alone
            %     at tau > 0.
            B0 = local_bruteForce(N, memb, {eA, eB, eC}, eConn, 0, W);
            B2 = local_bruteForce(N, memb, {eA, eB, eC}, eConn, 2, W);
            tc.verifyEqual(B0.sigma(1, 7), 2, "a1 -> Z shortest station paths at tau = 0");
            tc.verifyEqual(B2.sigma(1, 7), 1, "a1 -> Z shortest station paths at tau = 2");
            % (b) The parallel X-Y edge and the free choice of transfer
            %     station do not multiply paths: a1 -> b2 has one shortest
            %     station path at tau = 2.
            tc.verifyEqual(B2.sigma(1, 6), 1, "a1 -> b2 shortest station paths at tau = 2");
            % (c) Closing system A at Y keeps Y open for B: a1 still reaches
            %     Y, and a2 (served only by A) is reached round through Z.
            [H2, p2] = buildPEG(G, 2, Layers=S, LayerInfo=LI, Verbose=false);
            keep = true(numnodes(H2), 1);
            keep(p2.platformOf(3, 1)) = false;
            Dl = pegStationDistances(subgraph(H2, find(keep)), p2);
            tc.verifyEqual(Dl(1, 3), 4.5, "tau = 2, A closed at Y: d(a1,Y)");
            tc.verifyEqual(Dl(1, 4), 10, "tau = 2, A closed at Y: d(a1,a2)");
        end
    end
end


function BF = local_bruteForce(N, memb, eLayers, eConn, tau, W)
%LOCAL_BRUTEFORCE  Station distances and centralities by enumerating paths.
%   BF = LOCAL_BRUTEFORCE(N, memb, eLayers, eConn, tau, W) enumerates every
%   simple station path. A path's cost is the sum of its edge costs plus
%   tau times its minimum number of transfers, found by dynamic programming
%   over the systems that run each edge; a connector edge costs its G cost
%   plus tau and lets the traveller continue on any system. Shortest paths
%   are those of minimum cost (exact comparison: all costs are multiples
%   of 0.25).
%   Inputs: N stations; memb, N-by-K logical membership (a station with no
%   system is absent); eLayers, 1-by-K cell of each system's intra edges as
%   rows [station, station, cost]; eConn, the connector edges likewise,
%   used when both ends are present; tau, the transfer cost; W, the N-by-N
%   trips of RWBC.
%   Output BF, a struct: D (N-by-N distances, Inf if unreachable), sigma
%   (N-by-N numbers of shortest station paths), betweenness (unordered
%   pairs, as MATLAB's centrality), rwbc (ordered pairs, share of the trips
%   W between present stations), degree (distinct neighbouring stations),
%   closeness (MATLAB's formula on the present stations, NaN for absent
%   ones) and E (efficiency, with the denominator N*(N-1) of all stations).
K = numel(eLayers);
% Station edges: key -> cost, systems running it, connector flag
adj = cell(N, 1);
E = containers.Map("KeyType", "char", "ValueType", "any");
for k = 1:K
    e = eLayers{k};
    for r = 1:size(e, 1)
        u = min(e(r, 1:2)); v = max(e(r, 1:2)); key = sprintf("%d-%d", u, v);
        if isKey(E, key)
            rec = E(key); rec.sys(k) = true; E(key) = rec;
        else
            E(key) = struct("w", e(r, 3), "sys", (1:K) == k, "conn", false);
            adj{u}(end + 1) = v; adj{v}(end + 1) = u;
        end
    end
end
for r = 1:size(eConn, 1)
    u = min(eConn(r, 1:2)); v = max(eConn(r, 1:2));
    if any(memb(u, :)) && any(memb(v, :))
        E(sprintf("%d-%d", u, v)) = struct("w", eConn(r, 3) + tau, "sys", false(1, K), "conn", true);
        adj{u}(end + 1) = v; adj{v}(end + 1) = u;
    end
end
alive = any(memb, 2);

D = inf(N); sigma = zeros(N); through = zeros(N, N, N);   % through(s,t,v)
for s = find(alive).'
    D(s, s) = 0;
    paths = local_paths(s, adj, N);                       % all simple paths from s
    for q = 1:numel(paths)
        P = paths{q};
        t = P(end);
        c = local_cost(P, E, memb, tau, K);
        if c < D(s, t)
            D(s, t) = c; sigma(s, t) = 0; through(s, t, :) = 0;
        end
        if c == D(s, t)
            sigma(s, t) = sigma(s, t) + 1;
            through(s, t, P(2:end - 1)) = through(s, t, P(2:end - 1)) + 1;
        end
    end
end
% Betweenness (unordered pairs, as MATLAB) and RWBC (ordered, OD-weighted share)
C1 = zeros(N, 1); CW = zeros(N, 1); totW = 0;
for s = find(alive).'
    for t = find(alive).'
        if s == t, continue, end
        totW = totW + W(s, t);
        if sigma(s, t) > 0
            frac = squeeze(through(s, t, :)) / sigma(s, t);
            C1 = C1 + frac;
            CW = CW + W(s, t) * frac;
        end
    end
end
% Degree, closeness and efficiency on present stations
deg = zeros(N, 1);
ks = keys(E);
for q = 1:numel(ks)
    uv = sscanf(ks{q}, "%d-%d");
    deg(uv) = deg(uv) + 1;
end
na = nnz(alive); Da = D(alive, alive); Da(1:na + 1:end) = Inf;
fin = isfinite(Da); Ai = sum(fin, 2); Dz = Da; Dz(~fin) = 0; Ci = sum(Dz, 2);
clo = zeros(na, 1); pos = Ai > 0; clo(pos) = (Ai(pos) / (na - 1)).^2 ./ Ci(pos);
BF = struct();
BF.D = D; BF.sigma = sigma;
BF.betweenness = C1 / 2;
BF.rwbc = CW / totW;
BF.degree = deg;
BF.closeness = nan(N, 1); BF.closeness(alive) = clo;
BF.E = sum(1 ./ Da(fin)) / (N * (N - 1));
end

function paths = local_paths(s, adj, N)
%LOCAL_PATHS  All simple station paths that start at station s.
%   paths = LOCAL_PATHS(s, adj, N) enumerates them depth first: adj{i}
%   lists the stations adjacent to station i, and a path has at most N
%   stations. paths is a cell row of station-index rows, each of two or
%   more stations.
paths = {};
stack = {s};
while ~isempty(stack)
    P = stack{end}; stack(end) = [];
    if numel(P) > 1
        paths{end + 1} = P; %#ok<AGROW> (the number of paths is not known in advance)
    end
    for v = adj{P(end)}
        if ~any(P == v) && numel(P) < N
            stack{end + 1} = [P, v]; %#ok<AGROW> (a depth-first stack)
        end
    end
end
end

function c = local_cost(P, E, memb, tau, K)
%LOCAL_COST  Cost of a station path at its cheapest realization.
%   c = LOCAL_COST(P, E, memb, tau, K) adds the edge costs of station path
%   P (a row of station indices) and tau per transfer. E maps each station
%   pair "u-v" (u < v) to a struct: w, the edge's cost; sys, 1-by-K logical,
%   the systems that run it; conn, true for a connector. memb is the N-by-K
%   membership and K the number of systems. cur(k) is the cost so far when
%   riding system k into the current station; a transfer at a station costs
%   tau.
cur = zeros(1, K);
cur(~memb(P(1), :)) = Inf;               % may board any system at the origin
c = 0;
for q = 2:numel(P)
    u = min(P(q - 1), P(q)); v = max(P(q - 1), P(q));
    rec = E(sprintf("%d-%d", u, v));
    c = c + rec.w;
    if rec.conn
        nxt = inf(1, K);
        nxt(memb(P(q), :)) = min(cur);   % walk over; any system at the far end
    else
        best = min(cur);
        nxt = inf(1, K);
        nxt(rec.sys) = min(cur(rec.sys), best + tau);
    end
    cur = nxt;
end
c = c + min(cur);
end

function Gm = local_mergedGraph(N, eLayers, eConn, alive)
%LOCAL_MERGEDGRAPH  Station graph of the present stations, one edge per pair.
%   Gm = LOCAL_MERGEDGRAPH(N, eLayers, eConn, alive) merges the systems'
%   intra edges and the connectors (as in local_bruteForce) into one edge
%   per station pair at its G cost, keeps the edges between stations with
%   alive (N-by-1 logical) true, and numbers those stations 1..nnz(alive)
%   in order. The Rev1 functions run on Gm at tau = 0.
e = [vertcat(eLayers{:}); eConn];
key = sort(e(:, 1:2), 2);
[~, iu] = unique(key, "rows");
e = e(iu, :);
e = e(alive(e(:, 1)) & alive(e(:, 2)), :);
map = zeros(N, 1); map(alive) = 1:nnz(alive);
Gm = graph(map(e(:, 1)), map(e(:, 2)), e(:, 3), nnz(alive));
end
