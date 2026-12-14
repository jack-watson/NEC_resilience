classdef testStressTestPEG < matlab.unittest.TestCase
%TESTSTRESSTESTPEG  The PEG engine of the stress tests, by brute force on a toy (tracker rows 24-25).
%
%   results = runtests("tests/testStressTestPEG.m");
%   table(results)
%
%   The toy is the network of testPEGToy.m: 11 stations and three systems,
%   with a G edge that systems A and B run in parallel (X-Y), interchanges
%   X and Y (A, B) and Z (A, B, C), a link between separate station nodes
%   of different systems (the connector w1-c2) and a station of A without
%   edges (iso). Its costs are multiples of 0.25, so every path cost is
%   exact in binary floating point. A second version gives every G edge a
%   seeded random cost in [1, 2]. The tests:
%     bruteForceStates     every state of three removal orders per layer
%                          (station order, its reverse, a fixed shuffle),
%                          whole-station and layer-only, at tau in {0, 1, 2,
%                          4, 8}: the engine's station distances and
%                          components equal a brute force that enumerates
%                          the simple station paths of the state's network,
%                          prices each at its fewest transfers
%                          (testPEGToy.m) and joins the stations its edges
%                          link; efficiency within 1e-15 and the giant
%                          component exactly
%     minimaAsPegStationDistances  with random costs at tau 0, 0.37 and
%                          1.3, the engine's station distances equal
%                          pegStationDistances.m on the same state bit for
%                          bit, in both modes
%     tauZeroAsStateEngine at tau = 0 under whole-station removal,
%                          runStressTests on the PEG gives the curves of the
%                          state engine on G bit for bit, with exact and
%                          with random costs, in fixed and shuffled orders
%     layerOnlyAgainstWholeStation  with random costs at tau 0 and 2: the
%                          local curves are the same in both modes; the
%                          corridor curves are the same while no
%                          interchange is out and never lower under
%                          layer-only removal, and lower somewhere under
%                          whole-station removal
%     layerContexts        pegStressLayers.m at tau = 2: representatives
%                          outside the layer at interchanges, the platforms
%                          each mode fails, the extra platforms by round
%     permutationsOnThePEG random tie-breaking (D19) on the PEG engine,
%                          layer-only removal at tau = 2 with 200
%                          permutations: each distinct order's curves,
%                          computed only at the states inside tied blocks,
%                          equal those of that order run alone, and the
%                          mean weights the orders by the permutations that
%                          drew them
%     settingsRefused      the errors of the engine and its helpers
%   The toy is built in memory and no file is read, so the class is
%   untagged and in the default unit suite of NEC_runTests.m. About a
%   minute. The NEC checks are in testRepresentationEquivalence.m.
%
% See also STRESSTESTPEG, PEGSTRESSLAYERS, RUNSTRESSTESTS, PERFORMANCEMEASURES,
%          TESTPEGTOY.

    properties (SetAccess = private)
        Toy       % testPEGToy.m's network, exact costs
        ToyR      % the same, random costs
    end

    properties (Constant)
        % Transfer penalties of bruteForceStates (the design's, ledger D4)
        Taus = [0 1 2 4 8]
        % Performance measures of the engine tests
        Measures = ["efficiency", "gcc"]
    end

    methods (TestClassSetup)
        function setUp(tc)
            % The repository root and the NEC code folders on the path
            % while the class runs (necPaths.m)
            import matlab.unittest.fixtures.PathFixture
            root = string(fileparts(fileparts(mfilename("fullpath"))));
            tc.applyFixture(PathFixture(root));
            [~, folders] = necPaths(Add=false);
            tc.applyFixture(PathFixture(folders));
            % The toy with exact and with random costs
            tc.Toy = testStressTestPEG.toy("exact");
            tc.ToyR = testStressTestPEG.toy("random");
        end
    end

    methods (Test)
        function bruteForceStates(tc)
            T = tc.Toy;
            net = testStressTestPEG.toyNet(T);
            % The PEG measures under test: efficiency and the giant
            % component
            [funs, ~, needs] = performanceMeasures(tc.Measures, "PEG");
            % Brute-force results by membership pattern: states that leave
            % the same memberships share one enumeration (tau enters only
            % the distances)
            memo = containers.Map("KeyType", "char", "ValueType", "any");
            nStates = 0;
            % Every tau, removal mode, layer, order and state
            for tau = tc.Taus
                rep = testStressTestPEG.toyRep(T, tau);
                for mode = ["station", "layer"]
                    L = pegStressLayers(rep, net, mode);
                    for k = 1:T.K
                        n = numnodes(T.S{k});
                        for order = testStressTestPEG.orders(n)
                            o = order{1};
                            % The engine's state structs, one per state
                            P = testStressTestPEG.collected(L(k), o);
                            for s = 1:2 * n + 1
                                % The memberships at state s: whole-station
                                % removal takes the stations out of every
                                % system, layer-only removal out of layer k
                                out = T.stationIdx{k}(testStressTestPEG.outAt(o, s));
                                memb = T.memb;
                                if mode == "station"
                                    memb(out, :) = false;
                                else
                                    memb(out, k) = false;
                                end
                                % The brute force of these memberships
                                % (enumerated once) and its distances at tau
                                key = sprintf("%d", memb);
                                if ~isKey(memo, key)
                                    memo(key) = testStressTestPEG.bruteForce(T, memb);
                                end
                                B = memo(key);
                                D = testStressTestPEG.bruteDistances(B, tau);
                                alive = B.present;
                                what = sprintf("tau %g, %s, layer %d, order %s, state %d", ...
                                    tau, mode, k, mat2str(o.'), s);
                                % The engine against it: stations present,
                                % distances, components, efficiency and the
                                % giant component
                                pms = P{s};
                                tc.verifyEqual(pms.stations, find(alive), what + ": stations present");
                                tc.verifyTrue(isequal(pms.D, D(alive, alive)), what + ": station distances");
                                c1 = pms.comp(:);
                                c2 = B.comp(alive);
                                tc.verifyTrue(isequal(c1 == c1.', c2 == c2.'), what + ": components");
                                tc.verifyEqual(funs{1}([], pms), testStressTestPEG.bruteEfficiency(D, alive, T.N), ...
                                    "AbsTol", 1e-15, what + ": efficiency");
                                tc.verifyEqual(funs{2}([], pms), max(accumarray(c2, 1)), what + ": giant component");
                                nStates = nStates + 1;
                            end
                        end
                    end
                end
            end
            % Every state was visited; the measures need distances and
            % components, no trips, one value each
            tc.verifyEqual(nStates, numel(tc.Taus) * 2 * 3 * sum(2 * cellfun(@numnodes, T.S) + 1));
            tc.verifyEqual(needs, struct("distances", true, "components", true, "trips", false, ...
                "width", [1 1]));
        end

        function minimaAsPegStationDistances(tc)
            % Random costs at taus that are not multiples of 0.25: every
            % state of every order, layer and mode
            T = tc.ToyR;
            net = testStressTestPEG.toyNet(T);
            for tau = [0 0.37 1.3]
                rep = testStressTestPEG.toyRep(T, tau);
                for mode = ["station", "layer"]
                    L = pegStressLayers(rep, net, mode);
                    for k = 1:T.K
                        n = numnodes(T.S{k});
                        for order = testStressTestPEG.orders(n)
                            o = order{1};
                            P = testStressTestPEG.collected(L(k), o);
                            for s = 1:2 * n + 1
                                % pegStationDistances.m on the PEG without
                                % the platforms that fail with the stations
                                % out at state s
                                keep = true(numnodes(rep.H), 1);
                                keep(vertcat(zeros(0, 1), L(k).fail{testStressTestPEG.outAt(o, s)})) = false;
                                [D, alive] = pegStationDistances(subgraph(rep.H, find(keep)), rep.peg);
                                tc.verifyTrue(isequal(P{s}.D, D(alive, alive)) && isequal(P{s}.stations, find(alive)), ...
                                    sprintf("tau %g, %s, layer %d, state %d: distances differ from pegStationDistances", ...
                                    tau, mode, k, s));
                            end
                        end
                    end
                end
            end
        end

        function tauZeroAsStateEngine(tc)
            % Exact and random costs, in fixed and shuffled orders
            for T = [tc.Toy, tc.ToyR]
                for shuffle = [false, true]
                    % The state engine on G, then the PEG engine at tau = 0
                    R = testStressTestPEG.toyRun(T, "G", 0, shuffle);
                    cfg = necConfig("rev1", "performance", tc.Measures);
                    cG = runStressTests(R, cfg, Engine="states", Workers=0, Verbose=false);
                    R.rep = testStressTestPEG.toyRep(T, 0);
                    cfgP = cfg;
                    cfgP.representation = "PEG";
                    cP = runStressTests(R, cfgP, Verbose=false);
                    tc.verifyEqual([cP.engine, cP.representation, cP.removal], ["peg", "PEG", "station"]);
                    tc.verifyEqual(cP.tau, 0);
                    % Every curve, bit for bit
                    for m = tc.Measures
                        for name = cG.metrics
                            tc.verifyTrue(isequal(cP.(m).(name), cG.(m).(name)), ...
                                sprintf("%s costs, %s, %s: the PEG engine at tau = 0 differs from the state engine.", ...
                                T.costs, m, name));
                        end
                    end
                end
            end
        end

        function layerOnlyAgainstWholeStation(tc)
            T = tc.ToyR;
            % Stations of two or more systems
            isInterchange = sum(T.memb, 2) >= 2;
            for tau = [0 2]
                % Shuffled orders on the PEG: whole-station removal, then
                % layer-only
                R = testStressTestPEG.toyRun(T, "PEG", tau, true);
                cfg = necConfig("rev1", "performance", tc.Measures, "representation", "PEG");
                cS = runStressTests(R, cfg, Verbose=false);
                cfg.removal = "layer";
                cL = runStressTests(R, cfg, Verbose=false);
                tc.verifyEqual(cL.removal, "layer");
                % Whether whole-station removal falls below layer-only
                % somewhere
                lower = false;
                for m = tc.Measures
                    for name = cS.metrics
                        for k = 1:T.K
                            % The local curves (column 2): the same in both
                            % modes
                            tc.verifyTrue(isequal(cL.(m).(name){k, 2}, cS.(m).(name){k, 2}), ...
                                sprintf("tau %g, %s, %s, layer %d: local curves differ between the modes.", tau, m, name, k));
                            % The corridor curves (column 1) of each lens
                            % (row c), state by state
                            n = numnodes(T.S{k});
                            orders = {R.orders.(name).connected{k}, R.orders.(name).isolated{k}};
                            for c = 1:2
                                a = cL.(m).(name){k, 1}(c, :);
                                b = cS.(m).(name){k, 1}(c, :);
                                for s = 1:2 * n + 1
                                    out = T.stationIdx{k}(testStressTestPEG.outAt(orders{c}, s));
                                    what = sprintf("tau %g, %s, %s, layer %d, lens %d, state %d", tau, m, name, k, c, s);
                                    % No interchange out: the modes fail the
                                    % same platforms. An interchange out keeps
                                    % its other systems under layer-only removal
                                    if ~any(isInterchange(out))
                                        tc.verifyTrue(a(s) == b(s), what + ": no interchange is out, so the modes agree");
                                    else
                                        tc.verifyGreaterThanOrEqual(a(s), b(s) - 1e-15, what + ": layer-only below whole-station");
                                        lower = lower || b(s) < a(s) - 1e-15;
                                    end
                                end
                            end
                        end
                    end
                end
                tc.verifyTrue(lower, "Whole-station removal should cost the corridor more somewhere.");
            end
        end

        function layerContexts(tc)
            % pegStressLayers.m on the exact toy at tau = 2, in both modes
            T = tc.Toy;
            net = testStressTestPEG.toyNet(T);
            rep = testStressTestPEG.toyRep(T, 2);
            peg = rep.peg;
            layerOf = double(rep.H.Nodes.layer);
            P = numnodes(rep.H);
            for mode = ["station", "layer"]
                L = pegStressLayers(rep, net, mode);
                tc.verifySize(L, [T.K, 1]);
                for k = 1:T.K
                    % Each layer's context: its settings, and every platform
                    % once, as a station's representative or as an extra
                    Lk = L(k);
                    tc.verifyEqual([Lk.layer, Lk.N0, Lk.tau], [k, T.N, 2]);
                    tc.verifyEqual(Lk.removal, mode);
                    tc.verifyEqual(sort([Lk.rep; Lk.extra]), (1:P).', "Every platform is a representative or an extra, once.");
                    for i = 1:T.N
                        % An interchange's representative lies outside the
                        % layer; a station of one platform is that platform;
                        % its extras come in rounds 1 to (platforms - 1)
                        p = peg.platforms{i}(:);
                        if numel(p) > 1
                            tc.verifyNotEqual(layerOf(Lk.rep(i)), k, "An interchange's representative is outside the layer.");
                        else
                            tc.verifyEqual(Lk.rep(i), p);
                        end
                        tc.verifyEqual(sort(Lk.extraRound(Lk.extraStation == i)), (1:numel(p) - 1).');
                    end
                    % The platforms that fail with each station of the layer:
                    % all of the station's (whole-station removal) or its
                    % platform of layer k (layer-only removal)
                    g = T.stationIdx{k};
                    for i = 1:numel(g)
                        if mode == "station"
                            tc.verifyEqual(sort(Lk.fail{i}), sort(peg.platforms{g(i)}(:)));
                        else
                            tc.verifyEqual(Lk.fail{i}, peg.platformOf(g(i), k));
                        end
                    end
                end
            end
        end

        function permutationsOnThePEG(tc)
            T = tc.ToyR;
            % Layer-only removal on the PEG with random tie-breaking: 200
            % permutations, seed 7
            cfg = necConfig("rev1", "performance", tc.Measures, "representation", "PEG", ...
                "removal", "layer", "ranking.ties", "random", "ranking.permutations", 200, ...
                "ranking.seed", 7);
            R = testStressTestPEG.toyRun(T, "PEG", 2, false);
            % Metric values with tied blocks in every layer's connected
            % lens (none in the isolated lens), ranked by rankStations.m
            names = necNames().metrics.name.';
            vals = {[3; 2; 2; 1; 1; 1; 0], [1; 1; 2; 2; 3], [1; 1; 1]};
            metrics = struct("names", names);
            for k = 1:T.K
                for name = names
                    metrics.connectedInLayer(k).(name) = vals{k};
                    metrics.isolated(k).(name) = (numel(vals{k}):-1:1).';
                end
            end
            R.orders = rankStations(metrics, cfg);
            % The run, every distinct order included
            [c, byOrder] = runStressTests(R, cfg, Verbose=false);
            tc.verifyEqual([c.engine, c.removal], ["peg", "layer"]);
            tc.verifyEqual(c.permutations, 200);
            % RWBC: several connected orders in each layer
            name = "rwbc";
            for k = 1:T.K
                U = double(R.orders.(name).connected{k});
                tc.verifyGreaterThan(size(U, 2), 1, "The tied values should give several orders.");
                for m = tc.Measures
                    b = byOrder.(m).(name){k, 1};
                    for u = 1:size(U, 2)
                        % Order u run alone: the first order of the other
                        % layers and of the isolated lens, no permutations
                        R1 = R;
                        con = cellfun(@(x) double(x(:, 1)), R.orders.(name).connected, "UniformOutput", false);
                        iso = cellfun(@(x) double(x(:, 1)), R.orders.(name).isolated, "UniformOutput", false);
                        con{k} = U(:, u);
                        R1.orders.(name) = struct("connected", {con}, "isolated", {iso});
                        c1 = runStressTests(R1, necConfig("rev1", "performance", tc.Measures, ...
                            "representation", "PEG", "removal", "layer"), Metrics=name, Verbose=false);
                        tc.verifyTrue(isequal(b.G(u, :), c1.(m).(name){k, 1}(1, :)), ...
                            sprintf("%s, layer %d: order %d on the corridor differs from the order run alone.", m, k, u));
                        tc.verifyTrue(isequal(b.S(u, :), c1.(m).(name){k, 2}(1, :)), ...
                            sprintf("%s, layer %d: order %d on the layer differs from the order run alone.", m, k, u));
                    end
                    % The mean curves weight each order by its share of the
                    % 200 permutations
                    w = accumarray(b.draw, 1, [size(U, 2), 1]) / 200;
                    tc.verifyEqual(c.(m).(name){k, 1}(1, :), w.' * b.G, "AbsTol", 1e-15);
                    tc.verifyEqual(c.(m).(name){k, 2}(1, :), w.' * b.S, "AbsTol", 1e-15);
                end
            end
        end

        function settingsRefused(tc)
            T = tc.Toy;
            R = testStressTestPEG.toyRun(T, "G", 0, false);
            cfg = necConfig("rev1", "performance", tc.Measures);
            % On G: layer-only removal and the PEG engine are refused
            tc.verifyError(@() runStressTests(R, necConfig("rev1", "removal", "layer"), Verbose=false), ...
                "runStressTests:removal");
            tc.verifyError(@() runStressTests(R, cfg, Engine="peg", Verbose=false), "runStressTests:engine");
            % On the PEG: the engines of G and an unknown removal mode
            RP = R;
            RP.rep = testStressTestPEG.toyRep(T, 0);
            cfgP = cfg;
            cfgP.representation = "PEG";
            tc.verifyError(@() runStressTests(RP, cfgP, Engine="rev1", Verbose=false), "runStressTests:engine");
            tc.verifyError(@() runStressTests(RP, cfgP, Engine="states", Verbose=false), "runStressTests:engine");
            cfgP.removal = "skipStop";
            tc.verifyError(@() runStressTests(RP, cfgP, Verbose=false), "runStressTests:removal");
            % pegStressLayers.m needs the PEG and a known mode;
            % performanceMeasures.m a known representation
            net = testStressTestPEG.toyNet(T);
            tc.verifyError(@() pegStressLayers(R.rep, net, "station"), "pegStressLayers:representation");
            tc.verifyError(@() pegStressLayers(RP.rep, net, "skipStop"), "pegStressLayers:removal");
            tc.verifyError(@() performanceMeasures("efficiency", "L"), "performanceMeasures:representation");
            % stressTestPEG.m refuses a state mask without 2n+1 entries
            % (layer 3 has three stations) and accessibility without trips
            L = pegStressLayers(RP.rep, net, "station");
            [f, ~, needs] = performanceMeasures("gcc", "PEG");
            tc.verifyEqual(needs, struct("distances", false, "components", true, "trips", false, ...
                "width", 1));
            tc.verifyError(@() stressTestPEG(L(3), (1:3).', true(1, 5), f, needs), "stressTestPEG:states");
            [f, ~, needs] = performanceMeasures("accessibility", "PEG");
            tc.verifyEqual(needs, struct("distances", true, "components", false, "trips", true, ...
                "width", 4));
            tc.verifyError(@() stressTestPEG(L(3), (1:3).', true(1, 7), f, needs), "stressTestPEG:trips");
        end
    end

    methods (Static)
        function T = toy(costs)
            %TOY  testPEGToy.m's network: costs "exact" (its multiples of
            %   0.25) or "random" (one seeded cost in [1, 2] per G edge,
            %   shared by the layers that run it).
            %   T = testStressTestPEG.toy(costs) returns a struct: costs,
            %   names, N (11), K (3), memb (N-by-K memberships), eL (each
            %   layer's edges [u v cost]), eConn (the connector), G, S (the
            %   layer graphs), LI (layer info for buildPEG.m) and
            %   stationIdx (each layer's stations in G).
            names = ["a1"; "X"; "Y"; "a2"; "b1"; "b2"; "Z"; "c1"; "c2"; "w1"; "iso"];
            N = numel(names);
            K = 3;
            % The memberships of the three systems
            memb = false(N, K);
            memb([1 2 3 4 7 10 11], 1) = true;      % A: a1 X Y a2 Z w1 iso (iso has no edge)
            memb([2 3 5 6 7], 2) = true;            % B: X Y b1 b2 Z
            memb([7 8 9], 3) = true;                % C: Z c1 c2
            % Each layer's edges [u v cost], and the connector
            eL = {[1 2 1; 2 3 1.5; 3 4 1; 4 7 1.25; 7 10 1]; ...
                  [5 2 1.25; 2 3 1.5; 3 6 1; 6 7 1.25]; ...
                  [7 8 2; 8 9 2]};
            eConn = [10 9 1];                       % w1-c2: stations that share no system
            % Random costs: one seeded cost per station pair, the same in
            % every layer that runs it
            if costs == "random"
                allE = [vertcat(eL{:}); eConn];
                pairs = unique(sort(allE(:, 1:2), 2), "rows");
                w = 1 + rand(RandStream("mt19937ar", "Seed", 11), size(pairs, 1), 1);
                cost = @(e) arrayfun(@(r) w(ismember(pairs, sort(e(r, 1:2)), "rows")), (1:size(e, 1)).');
                for k = 1:K
                    eL{k}(:, 3) = cost(eL{k});
                end
                eConn(:, 3) = cost(eConn);
            end
            % G's edges, one per station pair
            allE = unique([vertcat(eL{:}); eConn], "rows");
            [~, iu] = unique(sort(allE(:, 1:2), 2), "rows");
            allE = allE(iu, :);
            % The node table: each station's scale and system (a cell
            % where it has several) and its ridership
            scaleOf = ["Urban", "Commuter", "National"];
            systemOf = ["A", "B", "C"];
            sc = cell(N, 1);
            sy = cell(N, 1);
            for i = 1:N
                ks = find(memb(i, :));
                if isscalar(ks)
                    sc{i} = char(scaleOf(ks));
                    sy{i} = char(systemOf(ks));
                else
                    sc{i} = cellstr(scaleOf(ks)).';
                    sy{i} = cellstr(systemOf(ks)).';
                end
            end
            rshp = [10; 20; 30; 40; 7; 8; 50; 3; 4; 5; 1] * 1000;
            NT = table(cellstr(names), sc, sy, rshp, 'VariableNames', {'Name', 'scale', 'system', 'rshp'});
            % G and the layer graphs, the layer info and each layer's
            % stations in G
            G = graph(table(allE(:, 1:2), allE(:, 3), 'VariableNames', {'EndNodes', 'Weight'}), NT);
            S = cell(K, 1);
            for k = 1:K
                e = eL{k};
                S{k} = graph(table(cellstr(names(e(:, 1:2))), e(:, 3), ...
                    'VariableNames', {'EndNodes', 'Weight'}), NT(memb(:, k), :));
            end
            LI = table(scaleOf.', systemOf.', ["A"; "B"; "C"], ["Sys A"; "Sys B"; "Sys C"], ...
                ["rshp_A"; "rshp_B"; "rshp_C"], 'VariableNames', {'scale', 'system', 'short', 'name', 'rshpVar'});
            stationIdx = cellfun(@(s) findnode(G, s.Nodes.Name), S, "UniformOutput", false);
            T = struct("costs", costs, "names", names, "N", N, "K", K, "memb", memb, ...
                "eL", {eL}, "eConn", eConn, "G", G, "S", {S}, "LI", LI, "stationIdx", {stationIdx});
        end

        function rep = toyRep(T, tau)
            %TOYREP  The toy's PEG at tau, as buildRepresentation.m returns it.
            %   rep = testStressTestPEG.toyRep(T, tau) builds it with
            %   buildPEG.m (its warning about tau = 0 silenced), checks
            %   buildPEG's validation and returns kind, tau, H and peg.
            w = warning("off", "buildPEG:zeroTau");
            c = onCleanup(@() warning(w));
            [H, peg] = buildPEG(T.G, tau, Layers=T.S, LayerInfo=T.LI, Verbose=false);
            assert(peg.validation.passed, "buildPEG validation failed on the toy.");
            rep = struct("kind", "PEG", "tau", tau, "H", H, "peg", peg);
        end

        function net = toyNet(T)
            %TOYNET  The network fields that the stress tests read.
            %   net = testStressTestPEG.toyNet(T): G, S, N0 and stationIdx.
            net = struct("G", T.G, "S", {T.S}, "N0", T.N, "stationIdx", {T.stationIdx});
        end

        function R = toyRun(T, kind, tau, shuffle)
            %TOYRUN  Run state on the toy: the station graph (kind "G") or
            %   the PEG at tau (kind "PEG"); every metric removes the
            %   stations of each layer in station order (connected lens) and
            %   in the reverse order (isolated lens), or in two fixed shuffles.
            %   R = testStressTestPEG.toyRun(T, kind, tau, shuffle) returns
            %   R.net (toyNet), R.rep and R.orders as rankStations.m lays
            %   them out; the shuffles of layer k use seed 100 + k.
            orders = struct();
            for name = necNames().metrics.name.'
                con = cell(T.K, 1);
                iso = cell(T.K, 1);
                for k = 1:T.K
                    n = numnodes(T.S{k});
                    if shuffle
                        rs = RandStream("mt19937ar", "Seed", 100 + k);
                        con{k} = randperm(rs, n).';
                        iso{k} = randperm(rs, n).';
                    else
                        con{k} = (1:n).';
                        iso{k} = (n:-1:1).';
                    end
                end
                orders.(name) = struct("connected", {con}, "isolated", {iso});
            end
            % The run state; on the PEG, its representation at tau
            R = struct("net", testStressTestPEG.toyNet(T), "rep", struct("kind", "G", "tau", 0), ...
                "orders", orders);
            if kind == "PEG"
                R.rep = testStressTestPEG.toyRep(T, tau);
            end
        end

        function o = orders(n)
            %ORDERS  Station order, its reverse and a fixed shuffle of n stations.
            %   o = testStressTestPEG.orders(n): a 1-by-3 cell of n-by-1
            %   orders; the shuffle uses seed 5.
            o = {(1:n).', (n:-1:1).', randperm(RandStream("mt19937ar", "Seed", 5), n).'};
        end

        function out = outAt(order, s)
            %OUTAT  Positions (in S{k}) of the stations out at state s of a
            %   removal order: the first s-1 after s-1 removals, the last
            %   2n+1-s after s-n-1 restorations.
            n = numel(order);
            if s <= n + 1
                out = order(1:s - 1);
            else
                out = order(s - n:n);
            end
        end

        function P = collected(Lk, order)
            %COLLECTED  The state structs that stressTestPEG hands to the
            %   performance functions, one per state of the order.
            %   P = testStressTestPEG.collected(Lk, order): a 1-by-(2n+1)
            %   cell, in state order.
            store = containers.Map("KeyType", "double", "ValueType", "any");
            f = {@(~, pms) testStressTestPEG.collect(store, pms)};
            n = numel(order);
            % Every state requested; each struct is stored, then read back
            % in state order
            stressTestPEG(Lk, order, true(1, 2 * n + 1), f, struct("distances", true, "components", true));
            P = values(store, num2cell(1:store.Count));
        end

        function v = collect(store, pms)
            %COLLECT  Keep pms in the containers.Map store (a handle
            %   object, so the caller sees it); a dummy value.
            store(store.Count + 1) = pms; %#ok<NASGU> the Map is a handle
            v = 0;
        end

        function B = bruteForce(T, memb)
            %BRUTEFORCE  Every simple station path of the toy whose
            %   memberships are memb, with its cost W and its fewest
            %   transfers X (a connector counts as one), and the stations'
            %   components. A layer edge runs while both its stations keep
            %   that layer; a connector while both stations keep any.
            %   B: N, present, comp (component labels), and src, dst, W and
            %   X of every path.
            N = T.N;
            K = T.K;
            present = any(memb, 2);
            E = containers.Map("KeyType", "char", "ValueType", "any");
            adj = cell(N, 1);
            comp = (1:N).';
            % The layer edges that run: one record per station pair, with
            % the systems that run it
            for k = 1:K
                e = T.eL{k};
                for r = 1:size(e, 1)
                    u = min(e(r, 1:2));
                    v = max(e(r, 1:2));
                    if ~(memb(u, k) && memb(v, k))
                        continue
                    end
                    key = sprintf("%d-%d", u, v);
                    if isKey(E, key)
                        rec = E(key);
                        rec.sys(k) = true;
                        E(key) = rec;
                    else
                        E(key) = struct("w", e(r, 3), "sys", (1:K) == k, "conn", false);
                        adj{u}(end + 1) = v;
                        adj{v}(end + 1) = u;
                    end
                end
            end
            % The connectors whose two stations are present
            for r = 1:size(T.eConn, 1)
                u = min(T.eConn(r, 1:2));
                v = max(T.eConn(r, 1:2));
                if present(u) && present(v)
                    E(sprintf("%d-%d", u, v)) = struct("w", T.eConn(r, 3), "sys", false(1, K), "conn", true);
                    adj{u}(end + 1) = v;
                    adj{v}(end + 1) = u;
                end
            end
            % Components: merge the stations of every edge of the state
            ks = keys(E);
            for q = 1:numel(ks)
                uv = sscanf(ks{q}, "%d-%d");
                cu = comp(uv(1));
                cv = comp(uv(2));
                comp(comp == cv) = cu;
            end
            % Paths: depth-first from every present station (their number
            % is not known in advance, so the lists grow)
            [src, dst, W, X] = deal(zeros(0, 1));
            for s = find(present).'
                stack = {s};
                while ~isempty(stack)
                    p = stack{end};
                    stack(end) = [];
                    if numel(p) > 1
                        [w, x] = testStressTestPEG.pathCost(p, E, memb, K);
                        src(end + 1, 1) = s; %#ok<AGROW>
                        dst(end + 1, 1) = p(end); %#ok<AGROW>
                        W(end + 1, 1) = w; %#ok<AGROW>
                        X(end + 1, 1) = x; %#ok<AGROW>
                    end
                    for v = adj{p(end)}
                        if ~any(p == v)
                            stack{end + 1} = [p, v]; %#ok<AGROW>
                        end
                    end
                end
            end
            B = struct("N", N, "present", present, "comp", comp, "src", src, "dst", dst, "W", W, "X", X);
        end

        function [W, X] = pathCost(p, E, memb, K)
            %PATHCOST  Cost and fewest transfers of station path p: cur(k)
            %   holds the fewest transfers so far when riding system k into
            %   the current station; a connector costs one and lets the
            %   traveller go on with any system of the far station.
            cur = zeros(1, K);
            cur(~memb(p(1), :)) = Inf;
            W = 0;
            nConn = 0;
            for q = 2:numel(p)
                rec = E(sprintf("%d-%d", min(p(q - 1), p(q)), max(p(q - 1), p(q))));
                W = W + rec.w;
                nxt = inf(1, K);
                if rec.conn
                    nConn = nConn + 1;
                    nxt(memb(p(q), :)) = min(cur);
                else
                    nxt(rec.sys) = min(cur(rec.sys), min(cur) + 1);
                end
                cur = nxt;
            end
            X = min(cur) + nConn;
        end

        function D = bruteDistances(B, tau)
            %BRUTEDISTANCES  Station distances at tau: the cheapest path,
            %   W + tau*X, between each pair (Inf for absent stations).
            D = inf(B.N);
            D(sub2ind(size(D), find(B.present), find(B.present))) = 0;
            c = B.W + tau * B.X;
            for i = 1:numel(c)
                D(B.src(i), B.dst(i)) = min(D(B.src(i), B.dst(i)), c(i));
            end
        end

        function E = bruteEfficiency(D, alive, N0)
            %BRUTEEFFICIENCY  Sum of 1/d over ordered pairs of distinct
            %   present stations, over N0*(N0-1), one pair at a time.
            s = 0;
            ix = find(alive);
            for i = ix.'
                for j = ix.'
                    if i ~= j && isfinite(D(i, j))
                        s = s + 1 / D(i, j);
                    end
                end
            end
            E = s / (N0 * (N0 - 1));
        end
    end
end
