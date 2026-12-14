classdef (TestTags = {'Regression'}) testPEGStationMetrics < matlab.unittest.TestCase
%TESTPEGSTATIONMETRICS  NEC checks of the station-level PEG functions.
%
%   results = runtests("tests/testPEGStationMetrics.m");
%   table(results)
%
%   Checks the station-level PEG functions on the configured graph,
%   necConfig("rev2").graphFile (tracker row 19), with the edge weights of
%   loadNetwork.m (rail-segment lengths rescaled to [1, 2]):
%     tauZeroReproduction  Part A. The six station metrics on the intact
%                    PEG at tau = 0 (runPEGStationMetrics.m) equal the Rev1
%                    functions on G (rev1ConnectedMetrics.m, rail-segment
%                    weights) within 1e-9 * max(1, max|Rev1 value|). Logs
%                    each metric's largest absolute and relative difference,
%                    whether the two station orders are the same and their
%                    Spearman correlation, and compares the efficiency loss
%                    as Rev1 ran it (haversine weights).
%     stateGraphDistances  Part B. For tau in {0, 2, 8} the state graph used
%                    for path counting (pegStateGraph.m) gives the station
%                    distances of the PEG itself (pegStationDistances.m):
%                    the same pairs are finite, and they agree within 1e-9.
%     removalBehaviour  Part C. Removal behaviour on the NEC:
%                      W   whole-station closure (Penn Station NYC, all 4
%                          systems)
%                      L1  single-system closure at an interchange (NJ
%                          Transit at Penn Station NYC; LIRR, Amtrak and the
%                          Subway stay)
%                      L2  single-system closure where another system runs
%                          the same segments (PATH at 14th St, shared with
%                          the NYC Subway)
%                      L3  single-system closure of a one-system station
%                          (Wellington, MBTA Subway) = whole-station closure
%                    At tau = 0 each case is compared with the Rev1
%                    functions run on an independently built station graph
%                    (G minus the station, or G minus the edges that only
%                    the closed system ran): the same stations present,
%                    distances within 1e-9 with the same unreachable pairs,
%                    efficiency within 1e-12, and degree, closeness,
%                    betweenness and DomiRank within 1e-9 * max(1,
%                    max|value|). At tau = 2, the expected qualitative
%                    behaviour: no station distance shorter by more than
%                    1e-12, the station still present for L1 and L2 only,
%                    and for L2 some station pairs longer. At tau = 0,
%                    closing PATH at 14th St leaves the station distances
%                    unchanged.
%   RWBC shares its path counting with betweenness (pegBrandes.m), and its
%   removal behaviour is checked by brute force in testPEGToy.m, so the
%   slow rwbc.m (about 10 min per run) is not repeated here.
%
%   Needs a results file of runPEGStationMetrics.m for the same graph
%   (results/PEG_station_metrics_*.mat, untracked; run it first, about 16
%   min with a parallel pool): the newest file whose graphSha256 is the
%   graph's, or, for files written before 5 Nov 2026 (no graphSha256),
%   whose stations are the graph's. Without one every test is skipped.
%   Tagged Regression, so NEC_runTests runs it in the regression suite.
%   About 2 minutes.
%
% See also RUNPEGSTATIONMETRICS, PEGSTATIONCENTRALITY, PEGSTATIONDISTANCES,
% PEGNETWORKEFFICIENCY, PEGSTATEGRAPH, BUILDPEG, TESTPEGTOY.

    properties (SetAccess = private)
        Data      % G, S, N and names of the configured graph (loadNetwork.m),
                  % and R, the newest results of runPEGStationMetrics.m for it
    end

    methods (TestClassSetup)
        function setUp(tc)
            %SETUP  The NEC code folders on the path; the graph and its results.
            %   Skips every test (assumeTrue) when no results file of
            %   runPEGStationMetrics.m was computed on the configured graph.
            import matlab.unittest.fixtures.PathFixture
            root = string(fileparts(fileparts(mfilename("fullpath"))));
            tc.applyFixture(PathFixture(root));       % the repository root, which holds necPaths.m
            [~, folders] = necPaths(Add=false);       % the NEC code folders (tracker row 18)
            tc.applyFixture(PathFixture(folders));

            % The graph and the newest results of runPEGStationMetrics.m for it
            graphFile = necConfig("rev2").graphFile;               % the configured graph (tracker row 19)
            net = loadNetwork(graphFile);                              % weights as NEC_main.m Section 1 (tracker row 18)
            G = net.G;                                                 % rescale(segment_km, 1, 2)
            S = net.S;                                                 % splitByLayers (splitByScaleSys for the Rev1 graph)
            N = numnodes(G);
            names = string(G.Nodes.Name);
            tc.log(1, sprintf("Graph: %s (%d stations)", net.file, N));
            sha = fileSha256(net.file);
            f = dir(fullfile(root, "results", "PEG_station_metrics_*.mat"));
            f = f(arrayfun(@(x) local_sameGraph(fullfile(x.folder, x.name), names, sha), f));
            tc.assumeTrue(~isempty(f), sprintf("Run runPEGStationMetrics.m on %s first.", net.file));
            [~, newest] = max([f.datenum]);
            R = load(fullfile(f(newest).folder, f(newest).name));
            tc.log(1, sprintf("Results: %s", f(newest).name));
            tc.Data = struct("G", G, "S", {S}, "N", N, "names", names, "R", R);
        end
    end

    methods (Test)
        function tauZeroReproduction(tc)
            %TAUZEROREPRODUCTION  Part A: tau = 0 against the Rev1 functions.
            R = tc.Data.R;
            M0 = R.M(R.taus == 0);
            for name = R.metricNames
                a = M0.(name); b = R.rev1.(name);
                d = max(abs(a - b));
                rel = max(abs(a - b) ./ max(abs(b), eps));
                [~, ia] = sort(a, "descend"); [~, ib] = sort(b, "descend");
                sameOrder = isequal(ia, ib);
                rs = corr(a, b, "Type", "Spearman");
                tolAbs = 1e-9 * max(1, max(abs(b)));
                tc.verifyLessThanOrEqual(d, tolAbs, ...
                    sprintf("%s: tau = 0 PEG against the Rev1 functions on G", name));
                tc.log(1, sprintf("%-16s max |diff| %.3g, max rel %.3g, same order %d, Spearman %.6f", ...
                    name, d, rel, sameOrder, rs));
            end
            % Rev1 as run: efficiency loss with haversine weights (params.G)
            ea = R.rev1AsRunEff; es = R.rev1.efficiencyDelta;
            tc.log(1, sprintf("Rev1 as-run efficiencyDelta (haversine) vs segment weights: Spearman %.4f, max |diff| %.3g", ...
                corr(ea, es, "Type", "Spearman"), max(abs(ea - es))));
        end

        function stateGraphDistances(tc)
            %STATEGRAPHDISTANCES  Part B: state-graph distances equal the PEG's.
            G = tc.Data.G; S = tc.Data.S;
            for tau = [0 2 8]
                warning("off", "buildPEG:zeroTau");
                [H, peg] = buildPEG(G, tau, Layers=S, Verbose=false, Validate=false);
                warning("on", "buildPEG:zeroTau");
                D = pegStationDistances(H, peg);
                SG = pegStateGraph(H, peg);
                Dsg = local_stateDistances(SG);
                tc.verifyTrue(isequal(isfinite(D), isfinite(Dsg)) && ...
                    max(abs(D(isfinite(D)) - Dsg(isfinite(D)))) <= 1e-9, ...
                    sprintf("tau = %g: state-graph distances against the PEG station distances", tau));
                tc.log(1, sprintf("tau = %g: %d states, %d transitions; max |diff| %.3g", tau, SG.nStates, ...
                    numel(SG.src), max(abs(D(isfinite(D)) - Dsg(isfinite(D))))));
            end
        end

        function removalBehaviour(tc)
            %REMOVALBEHAVIOUR  Part C: closing a station or one system at it.
            G = tc.Data.G; S = tc.Data.S; N = tc.Data.N; names = tc.Data.names;
            iPenn = find(names == "Penn Station NYC");
            i14   = find(names == "14th St");
            iWell = find(names == "Wellington_ 3");
            cases = struct("id", {"W", "L1", "L2", "L3"}, ...
                "station", {iPenn, iPenn, i14, iWell}, ...
                "layer", {"", "NJT", "PATH", "T"});
            mets = ["degree", "closeness", "betweenness", "domirank"];
            for tau = [0 2]
                warning("off", "buildPEG:zeroTau");
                [H, peg] = buildPEG(G, tau, Layers=S, Verbose=false, Validate=false);
                warning("on", "buildPEG:zeroTau");
                Dintact = pegStationDistances(H, peg);
                for c = cases
                    % --- close the station or one system at it ---
                    keep = true(numnodes(H), 1);
                    if c.layer == ""
                        keep(peg.platforms{c.station}) = false;
                    else
                        k = find(peg.layers.short == c.layer);
                        keep(peg.platformOf(c.station, k)) = false;
                    end
                    Hx = subgraph(H, find(keep));
                    [Dx, alive] = pegStationDistances(Hx, peg);
                    Ex = pegNetworkEfficiency(Hx, peg);
                    Mx = pegStationCentrality(Hx, peg, Metrics=mets, Verbose=false);

                    % --- reference station graph built without the PEG ---
                    [Gref, keepSt] = local_reference(G, S, peg, c);
                    label = sprintf("tau = %g, %s: ", tau, c.id);
                    if tau == 0
                        % Rev1 functions on the reference graph (stations
                        % kept in G order)
                        Dref = distances(Gref);
                        pms = struct("G", Gref, "numNodes", N, "isWeighted", true);
                        pms.resOpts.weightByRshpTF = false;
                        Eref = networkEfficiency(ones(numnodes(Gref), 1), pms);
                        ref.degree = centrality(Gref, "degree");
                        ref.closeness = centrality(Gref, "closeness", Cost = Gref.Edges.Weight);
                        ref.betweenness = centrality(Gref, "betweenness", Cost = Gref.Edges.Weight);
                        [~, ref.domirank] = domirank.domirank(Gref, "Analytical", false);   % the port's package (row 31)
                        tc.verifyTrue(isequal(alive, keepSt) && ...
                            max(abs(Dx(keepSt, keepSt) - Dref), [], "all", "omitnan") <= 1e-9 && ...
                            isequal(isinf(Dx(keepSt, keepSt)), isinf(Dref)), label + "distances");
                        tc.verifyLessThanOrEqual(abs(Ex - Eref), 1e-12, label + "efficiency");
                        for name = mets
                            tc.verifyLessThanOrEqual(max(abs(Mx.(name)(keepSt) - ref.(name))), ...
                                1e-9 * max(1, max(abs(ref.(name)))), label + name);
                        end
                    else
                        % Expected behaviour at tau = 2
                        noShorter = all(Dx(alive, alive) >= Dintact(alive, alive) - 1e-12, "all");
                        nLonger = nnz(Dx(alive, alive) > Dintact(alive, alive) + 1e-12);
                        stillThere = alive(c.station) == (c.layer ~= "" && c.id ~= "L3");
                        tc.verifyTrue(noShorter, label + "no station distance shorter than on the intact network");
                        tc.verifyTrue(stillThere, label + "station present as expected");
                        if c.id == "L2"
                            % PATH trips that use 14th St now need a change
                            tc.verifyGreaterThan(nLonger, 0, label + "station pairs longer than on the intact network");
                        end
                        tc.log(1, sprintf("tau = 2  %-3s %d station pairs longer", c.id, nLonger));
                    end
                end
            end
            % L2 at tau = 0: closing PATH at 14th St leaves station topology
            % unchanged
            warning("off", "buildPEG:zeroTau");
            [H0, peg0] = buildPEG(G, 0, Layers=S, Verbose=false, Validate=false);
            warning("on", "buildPEG:zeroTau");
            keep = true(numnodes(H0), 1);
            keep(peg0.platformOf(i14, peg0.layers.short == "PATH")) = false;
            tc.verifyTrue(isequal(pegStationDistances(subgraph(H0, find(keep)), peg0), ...
                pegStationDistances(H0, peg0)), "tau = 0, L2: station distances identical to the intact network");
        end
    end
end


function [Gref, keepSt] = local_reference(G, S, peg, c)
%LOCAL_REFERENCE  Station graph after a closure, built without the PEG.
%   [Gref, keepSt] = LOCAL_REFERENCE(G, S, peg, c) builds it from G and the
%   layer subgraphs S only (no PEG code): a whole-station closure (c.layer
%   "") removes station c.station, and so does a single-system closure at
%   a station that only the closed system serves; any other single-system
%   closure removes the G edges at the station that no other system runs.
%   peg gives the layer codes (peg.layers.short). keepSt is N-by-1 logical,
%   the stations kept; they stay in G order.
names = string(G.Nodes.Name);
N = numnodes(G);
keepSt = true(N, 1);
if c.layer == "" || nnz(cellfun(@(Sk) any(string(Sk.Nodes.Name) == names(c.station)), S)) == 1
    keepSt(c.station) = false;               % whole station (or its only system)
    Gref = rmnode(G, c.station);
    return
end
k = find(peg.layers.short == c.layer);
en = string(S{k}.Edges.EndNodes);
atI = any(en == names(c.station), 2);
gk = findedge(G, en(atI, 1), en(atI, 2));    % G edges the closed system runs at the station
cover = false(size(gk));
for kk = setdiff(1:numel(S), k)
    enk = string(S{kk}.Edges.EndNodes);
    cover = cover | ismember(gk, findedge(G, enk(:, 1), enk(:, 2)));
end
Gref = rmedge(G, gk(~cover));                % edges no other system runs
end

function Ds = local_stateDistances(SG)
%LOCAL_STATEDISTANCES  Station distances on the state graph.
%   Ds = LOCAL_STATEDISTANCES(SG) gives, for each present origin station,
%   the distance from its start state (SG.start) to each station: the
%   minimum over the states of the destination station (SG.station), on
%   SG.graph (pegStateGraph.m). Ds is N-by-N, Inf in the rows of absent
%   stations (SG.alive false) and the columns of stations with no state.
N = SG.N;
Dall = distances(SG.graph, SG.start(SG.alive));
Ds = inf(N);
Ds(SG.alive, :) = local_colMin(Dall, SG.station, N);
end

function Y = local_colMin(X, grp, N)
%LOCAL_COLMIN  Minimum over each group of columns.
%   Y = LOCAL_COLMIN(X, grp, N): Y(:,j) is the minimum of the columns of X
%   whose group grp is j (the states of station j), Inf where no column
%   has group j; Y has N columns.
Y = inf(size(X, 1), N);
for j = 1:N
    cols = grp == j;
    if any(cols)
        Y(:, j) = min(X(:, cols), [], 2);
    end
end
end

function tf = local_sameGraph(file, names, sha)
%LOCAL_SAMEGRAPH  True if a results file was computed on this graph.
%   tf = LOCAL_SAMEGRAPH(file, names, sha) compares the graphSha256 of the
%   results file of runPEGStationMetrics.m with sha, the SHA-256 of the
%   graph file, or, for files without it (written before 5 Nov 2026), its
%   stationNames with names. It loads only that variable.
v = string(who("-file", file));
if ismember("graphSha256", v)
    tf = load(file, "graphSha256").graphSha256 == sha;
else
    tf = isequal(load(file, "stationNames").stationNames, names);
end
end
