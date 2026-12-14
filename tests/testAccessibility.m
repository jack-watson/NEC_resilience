classdef testAccessibility < matlab.unittest.TestCase
%TESTACCESSIBILITY  Demand-weighted accessibility by user group, by brute force on a toy.
%
%   results = runtests("tests/testAccessibility.m");
%   table(results)
%
%   Checks the stress-test measure "accessibility" (comment 6;
%   tracker row 28): accessibilitySums.m in the PEG engine (stressTestPEG.m)
%   and the state engine (runStressTests.m), the user-group curves and
%   accessibilityDecomposition.m. The toy is testStressTestPEG.m's
%   (testPEGToy.m's network: 11 stations, three systems, interchanges X, Y
%   and Z, a connector between stations that share no system and a station
%   without edges), with exact costs (Toy) or seeded random ones (ToyR),
%   and gravity trips on its station distances. The tests:
%     bruteForceStates     every state of three removal orders per layer,
%                          whole-station and layer-only, at tau in {0, 1, 2,
%                          4, 8}: the PEG engine's four sums (total, own,
%                          cross, other) equal, within 1e-13 relative, a
%                          brute force that adds T_ij/d_ij pair by pair over
%                          the stations present, d_ij from
%                          testStressTestPEG's path enumeration; the three
%                          groups add up to the total within 4 eps relative
%     curvesAndScopes      runStressTests on the PEG at tau = 2, both removal
%                          modes and both costs: the baseline A_G(0) equals
%                          the brute force, the corridor curve starts at 1,
%                          the group curves add up to it at every state,
%                          their intact values are the baseline shares and
%                          they have no layer curve; the layer scope is the
%                          secondary check, layer k's own trips on S{k},
%                          against a brute force
%     tauZeroAsStateEngine accessibility on G selects the state engine; at
%                          tau = 0 under whole-station removal the PEG
%                          engine's accessibility curves, group curves and
%                          baseline equal the state engine's on G bit for
%                          bit, with the same trips, for both costs
%     layerOnly            layer-only removal: the local curves equal
%                          whole-station removal's; the corridor curves equal
%                          them while no interchange is out and are never
%                          lower (to 1e-15)
%     decomposition        accessibilityDecomposition.m: the group changes
%                          add up to the corridor change within 4 eps and
%                          the baseline shares to 1; the corridor change
%                          equals the accessibility scores' rho_r difference
%                          (recovery) and minus their D_f difference
%                          (failure); the local columns are the layer
%                          scope's rho_r; curves without the user groups
%                          are refused
%     permutations         random tie-breaking (D19) on tied values of every
%                          metric: the mean group curves weigh the distinct
%                          orders by their draws, each order's groups add up
%                          to its corridor curve, and the decomposition of
%                          the mean curves is the mean of the decompositions
%                          (RWBC, own trips, recovery)
%     refusals             runStressTests refuses accessibility without trips
%                          and on Rev1's engine; performanceMeasures' labels
%                          and needs on G; accessibilitySums with fewer than
%                          two stations (zero), on a layer subgraph (NaN
%                          groups) and on two stations, by hand
%
%   The tests build their inputs in memory and read no file, so they carry
%   no test tag and run in the default unit suite of NEC_runTests.m. About
%   20 seconds.
%
% See also ACCESSIBILITYSUMS, PERFORMANCEMEASURES, STRESSTESTPEG,
%          RUNSTRESSTESTS, ACCESSIBILITYDECOMPOSITION, TESTSTRESSTESTPEG.

    properties (SetAccess = private)
        Toy       % testStressTestPEG's toy, exact costs
        ToyR      % the same, random costs
    end

    properties (Constant)
        % Taus, the transfer penalties of bruteForceStates; Measures,
        % cfg.performance of the runs (layerOnly runs accessibility alone)
        Taus = [0 1 2 4 8]
        Measures = ["efficiency", "accessibility"]
    end

    methods (TestClassSetup)
        function setUp(tc)
            %SETUP  The repository's folders on the path for the class, and
            %   the toy with exact costs (tc.Toy) and random costs (tc.ToyR).
            import matlab.unittest.fixtures.PathFixture
            % The root, tests/ (testStressTestPEG's toy and brute force) and
            % the folders of necPaths; the fixtures restore the path after
            % the class
            root = string(fileparts(fileparts(mfilename("fullpath"))));
            tc.applyFixture(PathFixture(root));
            tc.applyFixture(PathFixture(fullfile(root, "tests")));
            [~, folders] = necPaths(Add=false);
            tc.applyFixture(PathFixture(folders));
            % The toy with its exact costs and with seeded random costs
            tc.Toy = testStressTestPEG.toy("exact");
            tc.ToyR = testStressTestPEG.toy("random");
        end
    end

    methods (Test)
        function bruteForceStates(tc)
            % The measure on the PEG reads station distances and trips and
            % returns four values: total, own, cross and other
            T = tc.Toy;
            net = testStressTestPEG.toyNet(T);
            [funs, ~, needs] = performanceMeasures("accessibility", "PEG");
            tc.verifyEqual([needs.distances, needs.components, needs.trips, needs.width], [true false true 4]);
            % Every tau, removal mode, layer and order: the engine's sums at
            % every state against the brute force of that state. A state's
            % memberships lose the stations out (every layer under
            % whole-station removal, layer k under layer-only); the simple
            % paths of each membership pattern are enumerated once (memo,
            % reused across tau) and priced at tau (bruteDistances). worst
            % is the largest relative gap between the total and the sum of
            % the three groups.
            memo = containers.Map("KeyType", "char", "ValueType", "any");
            nStates = 0;
            worst = 0;
            for tau = tc.Taus
                % The PEG at tau and the corridor trips on its distances
                rep = testStressTestPEG.toyRep(T, tau);
                Tr = testAccessibility.corridorTrips(T, rep);
                for mode = ["station", "layer"]
                    % The layer contexts of the removal mode
                    L = pegStressLayers(rep, net, mode);
                    for k = 1:T.K
                        own = T.memb(:, k);
                        n = numnodes(T.S{k});
                        for order = testStressTestPEG.orders(n)
                            o = order{1};
                            v = stressTestPEG(L(k), o, true(1, 2 * n + 1), funs, needs, ...
                                struct("T", Tr, "own", own));
                            for s = 1:2 * n + 1
                                out = T.stationIdx{k}(testStressTestPEG.outAt(o, s));
                                memb = T.memb;
                                if mode == "station"
                                    memb(out, :) = false;
                                else
                                    memb(out, k) = false;
                                end
                                key = sprintf("%d", memb);
                                if ~isKey(memo, key)
                                    memo(key) = testStressTestPEG.bruteForce(T, memb);
                                end
                                B = memo(key);
                                D = testStressTestPEG.bruteDistances(B, tau);
                                b = testAccessibility.brutePairs(D, B.present, Tr, own);
                                what = sprintf("tau %g, %s, layer %d, order %s, state %d", tau, mode, k, mat2str(o.'), s);
                                tc.verifyEqual(v(:, s), b, "RelTol", 1e-13, what);
                                worst = max(worst, abs(v(1, s) - sum(v(2:4, s))) / max(v(1, s), realmin));
                                nStates = nStates + 1;
                            end
                        end
                    end
                end
            end
            % Every state of every order was compared, and the groups add up
            tc.verifyEqual(nStates, numel(tc.Taus) * 2 * 3 * sum(2 * cellfun(@numnodes, T.S) + 1));
            tc.verifyLessThan(worst, 4 * eps, "own + cross + other differs from the total by more than rounding.");
        end

        function curvesAndScopes(tc)
            % Both costs and both removal modes, on the PEG at tau = 2 with
            % shuffled orders
            for T = [tc.Toy, tc.ToyR]
                for mode = ["station", "layer"]
                    R = testStressTestPEG.toyRun(T, "PEG", 2, true);
                    R.od = testAccessibility.trips(T, R.rep);
                    cfg = necConfig("rev1", "performance", tc.Measures, "representation", "PEG", "removal", mode);
                    c = runStressTests(R, cfg, Verbose=false);
                    % The baseline A_G(0), the total over all stations (the
                    % layer's flags do not change the total)
                    A0 = testAccessibility.brutePairs(pegStationDistances(R.rep.H, R.rep.peg), true(T.N, 1), ...
                        R.od.corridor.T, T.memb(:, 1));
                    tc.verifyEqual(c.accessibilityGroups.baseline, A0(1), "RelTol", 1e-14, "A_G(0)");
                    tc.verifyEqual(c.accessibilityGroups.groups, ["own", "cross", "other"]);
                    for name = c.metrics
                        for k = 1:T.K
                            % The corridor curve, which starts at 1, and
                            % the group curves, which add up to it
                            total = c.accessibility.(name){k, 1};
                            parts = cellfun(@(g) c.accessibilityGroups.(g).(name){k, 1}, ...
                                cellstr(c.accessibilityGroups.groups), "UniformOutput", false);
                            what = sprintf("%s, %s costs, %s, layer %d", mode, T.costs, name, k);
                            tc.verifyEqual(total(:, 1), [1; 1], what + ": corridor curve starts at 1");
                            tc.verifyEqual(parts{1} + parts{2} + parts{3}, total, "AbsTol", 4 * eps, ...
                                what + ": the groups do not add up to the corridor curve");
                            % Their intact values: layer k's baseline shares
                            Ak = testAccessibility.brutePairs(pegStationDistances(R.rep.H, R.rep.peg), ...
                                true(T.N, 1), R.od.corridor.T, T.memb(:, k));
                            tc.verifyEqual(cellfun(@(x) x(1, 1), parts), (Ak(2:4) / Ak(1)).', ...
                                "RelTol", 1e-13, what + ": baseline shares");
                            % The groups have no layer curve
                            tc.verifyEmpty(c.accessibilityGroups.own.(name){k, 2});
                            % The secondary check: layer k's own trips on S{k}
                            % at every state of each lens's order, by brute
                            % force, divided by the intact value
                            orders = {R.orders.(name).connected{k}, R.orders.(name).isolated{k}};
                            n = numnodes(T.S{k});
                            for lens = 1:2
                                ref = zeros(1, 2 * n + 1);
                                for s = 1:2 * n + 1
                                    out = testStressTestPEG.outAt(orders{lens}, s);
                                    keep = true(n, 1);
                                    keep(out) = false;
                                    Dk = inf(n);
                                    Dk(keep, keep) = distances(rmnode(T.S{k}, out));
                                    b = testAccessibility.brutePairs(Dk, keep, R.od.layer(k).T, []);
                                    ref(s) = b(1);
                                end
                                tc.assertTrue(all(isfinite(ref)) && ref(1) > 0, what + ": the layer's trips must be positive");
                                tc.verifyEqual(c.accessibility.(name){k, 2}(lens, :), ref / ref(1), ...
                                    "RelTol", 1e-13, what + sprintf(", lens %d: layer scope", lens));
                            end
                        end
                    end
                end
            end
        end

        function tauZeroAsStateEngine(tc)
            % Both costs: the run on G, then the same run on the PEG at
            % tau = 0 with the same trips (whole-station removal, the rev1
            % preset's)
            for T = [tc.Toy, tc.ToyR]
                R = testStressTestPEG.toyRun(T, "G", 0, true);
                R.od = testAccessibility.trips(T, testStressTestPEG.toyRep(T, 0));
                cfg = necConfig("rev1", "performance", tc.Measures);
                cG = runStressTests(R, cfg, Verbose=false);
                tc.verifyEqual(cG.engine, "states", "Accessibility on G must select the state engine.");
                % The PEG at tau = 0
                R.rep = testStressTestPEG.toyRep(T, 0);
                cfgP = cfg;
                cfgP.representation = "PEG";
                cP = runStressTests(R, cfgP, Verbose=false);
                % Curves, group curves and baseline identical
                for name = cG.metrics
                    tc.verifyTrue(isequal(cP.accessibility.(name), cG.accessibility.(name)), ...
                        sprintf("%s costs, %s: accessibility curves differ between the engines.", T.costs, name));
                    for g = cG.accessibilityGroups.groups
                        tc.verifyTrue(isequal(cP.accessibilityGroups.(g).(name), cG.accessibilityGroups.(g).(name)), ...
                            sprintf("%s costs, %s, %s: group curves differ between the engines.", T.costs, name, g));
                    end
                end
                tc.verifyEqual(cP.accessibilityGroups.baseline, cG.accessibilityGroups.baseline);
            end
        end

        function layerOnly(tc)
            % Random costs, the PEG at tau = 2, accessibility alone, under
            % whole-station removal (cS) and layer-only removal (cL)
            T = tc.ToyR;
            isInterchange = sum(T.memb, 2) >= 2;
            R = testStressTestPEG.toyRun(T, "PEG", 2, true);
            R.od = testAccessibility.trips(T, R.rep);
            cfg = necConfig("rev1", "performance", "accessibility", "representation", "PEG");
            cS = runStressTests(R, cfg, Verbose=false);
            cfg.removal = "layer";
            cL = runStressTests(R, cfg, Verbose=false);
            for name = cS.metrics
                for k = 1:T.K
                    % S{k} holds layer k alone: the same local curves
                    tc.verifyTrue(isequal(cL.accessibility.(name){k, 2}, cS.accessibility.(name){k, 2}), ...
                        sprintf("%s, layer %d: local curves differ between the modes.", name, k));
                    % The corridor: equal while no interchange is out, never
                    % lower under layer-only removal otherwise
                    n = numnodes(T.S{k});
                    orders = {R.orders.(name).connected{k}, R.orders.(name).isolated{k}};
                    for lens = 1:2
                        a = cL.accessibility.(name){k, 1}(lens, :);
                        b = cS.accessibility.(name){k, 1}(lens, :);
                        for s = 1:2 * n + 1
                            out = T.stationIdx{k}(testStressTestPEG.outAt(orders{lens}, s));
                            if ~any(isInterchange(out))
                                tc.verifyTrue(a(s) == b(s), sprintf("%s, layer %d, state %d: no interchange is out", name, k, s));
                            else
                                tc.verifyGreaterThanOrEqual(a(s), b(s) - 1e-15);
                            end
                        end
                    end
                end
            end
        end

        function decomposition(tc)
            % Random costs, the PEG at tau = 1: the scores and the
            % decomposition of the same curves, with the toy's layer table
            T = tc.ToyR;
            R = testStressTestPEG.toyRun(T, "PEG", 1, true);
            R.od = testAccessibility.trips(T, R.rep);
            cfg = necConfig("rev1", "performance", tc.Measures, "representation", "PEG");
            c = runStressTests(R, cfg, Verbose=false);
            sc = resilienceScores(c, cfg);
            layers = table(["Sys A"; "Sys B"; "Sys C"], ["Urban"; "Regional"; "Intercity"], ...
                VariableNames=["name", "scaleLabel"]);
            [D, info] = accessibilityDecomposition(c, layers);
            M = necNames().metrics;
            % One row per layer, metric and phase; the groups add up to the
            % corridor change, the baseline is the curves' and the baseline
            % shares add up to 1
            tc.verifyEqual(height(D), T.K * height(M) * 2);
            tc.verifyLessThan(info.maxResidual, 4 * eps, "The group changes do not add up to the corridor change.");
            tc.verifyEqual(info.baseline, c.accessibilityGroups.baseline);
            tc.verifyEqual(D.share_own + D.share_cross + D.share_other, ones(height(D), 1), "AbsTol", 4 * eps);
            % Against the scores: FR(k, :, j, phase) holds G_C, G_I, S_C and
            % S_I, phase 1 rho_r and phase 2 D_f (resilienceScores.m)
            FR = sc.accessibility.FR;
            for k = 1:T.K
                for j = 1:height(M)
                    rec = D.system == layers.name(k) & D.metric == M.abbrev(j) & D.phase == "recovery";
                    fai = D.system == layers.name(k) & D.metric == M.abbrev(j) & D.phase == "failure";
                    tc.verifyEqual(D.dA_total(rec), FR(k, 1, j, 1) - FR(k, 2, j, 1), ...
                        "Recovery: dA_total must be the rho_r difference.");
                    tc.verifyEqual(D.dA_total(fai), -(FR(k, 1, j, 2) - FR(k, 2, j, 2)), "AbsTol", 4 * eps, ...
                        "Failure: dA_total must be minus the D_f difference.");
                    tc.verifyEqual(D.dDf_total(fai), FR(k, 1, j, 2) - FR(k, 2, j, 2), "AbsTol", 4 * eps);
                    tc.verifyEqual([D.C_local(rec), D.I_local(rec)], [FR(k, 3, j, 1), FR(k, 4, j, 1)], ...
                        "The secondary check must be the layer scope's rho_r.");
                end
            end
            % dDf only in failure rows; curves without the groups refused
            tc.verifyTrue(all(isnan(D.dDf_own(D.phase == "recovery"))));
            tc.verifyError(@() accessibilityDecomposition(rmfield(c, "accessibilityGroups"), layers), ...
                "accessibilityDecomposition:measure");
        end

        function permutations(tc)
            % Random tie-breaking, 120 permutations: every metric has tied
            % connected-lens values in each layer and untied isolated ones
            T = tc.ToyR;
            cfg = necConfig("rev1", "performance", tc.Measures, "representation", "PEG", ...
                "ranking.ties", "random", "ranking.permutations", 120, "ranking.seed", 3);
            R = testStressTestPEG.toyRun(T, "PEG", 2, false);
            R.od = testAccessibility.trips(T, R.rep);
            names = necNames().metrics.name.';
            vals = {[3; 2; 2; 1; 1; 1; 0], [1; 1; 2; 2; 3], [1; 1; 1]};
            metrics = struct("names", names);
            for k = 1:T.K
                for name = names
                    metrics.connectedInLayer(k).(name) = vals{k};
                    metrics.isolated(k).(name) = (numel(vals{k}):-1:1).';
                end
            end
            % The orders drawn, the stress tests and the decomposition
            R.orders = rankStations(metrics, cfg);
            [c, byOrder] = runStressTests(R, cfg, Verbose=false);
            layers = table(["Sys A"; "Sys B"; "Sys C"], ["Urban"; "Regional"; "Intercity"], ...
                VariableNames=["name", "scaleLabel"]);
            D = accessibilityDecomposition(c, layers);
            % RWBC in each layer: the distinct connected orders, the share
            % of the permutations that drew each, and the mean group curves
            name = "rwbc";
            for k = 1:T.K
                b = byOrder.accessibility.(name){k, 1};
                tc.verifyGreaterThan(size(b.G, 1), 1, "The tied values should give several orders.");
                w = accumarray(b.draw, 1, [size(b.G, 1), 1]) / numel(b.draw);
                for g = ["own", "cross", "other"]
                    tc.verifyEqual(c.accessibilityGroups.(g).(name){k, 1}(1, :), w.' * b.(g), "AbsTol", 1e-15);
                end
                tc.verifyEqual(b.own + b.cross + b.other, b.G, "AbsTol", 4 * eps);
                % Linearity: the change of the mean curves is the mean of the changes
                % (perOrder: for each permutation, the own-trips recovery
                % mean of the connected order it drew minus the isolated
                % lens's mean)
                bI = byOrder.accessibility.(name){k, 2};
                wI = accumarray(bI.draw, 1, [size(bI.G, 1), 1]) / numel(bI.draw);
                n = numnodes(T.S{k});
                rec = n + 1:2 * n + 1;
                perOrder = mean(b.own(b.draw, rec), 2) - (wI.' * mean(bI.own(:, rec), 2));
                row = D.system == layers.name(k) & D.metric == "RWBC" & D.phase == "recovery";
                tc.verifyEqual(D.dA_own(row), mean(perOrder), "AbsTol", 1e-14);
            end
        end

        function refusals(tc)
            % runStressTests: accessibility needs the trips R.od, and Rev1's
            % engine cannot evaluate it
            T = tc.Toy;
            R = testStressTestPEG.toyRun(T, "G", 0, false);
            cfg = necConfig("rev1", "performance", tc.Measures);
            tc.verifyError(@() runStressTests(R, cfg, Verbose=false), "runStressTests:trips");
            R.od = testAccessibility.trips(T, testStressTestPEG.toyRep(T, 0));
            tc.verifyError(@() runStressTests(R, cfg, Engine="rev1", Verbose=false), "runStressTests:engine");
            % performanceMeasures on G: labels, needs and one function per
            % measure
            [f, lbl, needs] = performanceMeasures(["gcc", "accessibility"]);
            tc.verifyEqual(lbl, ["GCC", "Accessibility"]);
            tc.verifyEqual([needs.distances, needs.components, needs.trips], [false false true]);
            tc.verifyEqual(needs.width, [1 4]);
            tc.verifyNumElements(f, 2);
            % accessibilitySums: one station present gives zero, with NaN
            % groups on a layer subgraph (own empty); two stations at
            % distance 2 on a layer subgraph, by hand
            tc.verifyEqual(accessibilitySums(zeros(1), 3, ones(4) - eye(4), true(4, 1)), zeros(4, 1));
            tc.verifyEqual(accessibilitySums(zeros(1), 3, ones(4) - eye(4), []), [0; NaN; NaN; NaN]);
            v = accessibilitySums([0 2; 2 0], [1; 3], magic(4) .* ~eye(4), []);
            tc.verifyEqual(v, [(3 + 9) / 2; NaN; NaN; NaN]);   % T(1,3)/2 + T(3,1)/2 of magic(4)
        end
    end

    methods (Static)
        function T = corridorTrips(Toy, rep)
            %CORRIDORTRIPS  Gravity trips on the toy's station distances at
            %   the PEG's tau (as tripDemand.m computes the corridor's):
            %   Rev1's model (power law, alpha 1.5, doubly constrained) on
            %   the stations' ridership. Toy is testStressTestPEG.toy's
            %   struct and rep its PEG (toyRep); T is N-by-N.
            T = gravityOD(pegStationDistances(rep.H, rep.peg), double(Toy.G.Nodes.rshp), true);
        end

        function od = trips(Toy, rep)
            %TRIPS  The demand part of a toy run state: corridor trips on the
            %   PEG's station distances, and each layer's trips on S{k} from
            %   its stations' totals. The layer models are unconstrained
            %   (one scale factor): in layer C station Z holds 50 of 57
            %   thousand boardings, more than the others can attract, so a
            %   doubly constrained model has no solution there.
            %   od holds corridor.T (N-by-N) and layer(k).T (on the stations
            %   of S{k}), the fields of R.od (tripDemand.m) that the stress
            %   tests read; an error if a trip is not finite.
            od = struct();
            od.corridor = struct("T", testAccessibility.corridorTrips(Toy, rep));
            layer = struct("T", cell(Toy.K, 1));
            for k = 1:Toy.K
                layer(k).T = gravityOD(distances(Toy.S{k}), double(Toy.S{k}.Nodes.rshp), false);
            end
            od.layer = layer;
            assert(all(isfinite(od.corridor.T), "all") && all(arrayfun(@(x) all(isfinite(x.T), "all"), layer)), ...
                "The toy's trips must be finite.");
        end

        function b = brutePairs(D, alive, T, own)
            %BRUTEPAIRS  Total, own, cross and other accessibility, one
            %   ordered pair at a time: T(i,j)/D(i,j) over distinct present
            %   stations at finite distance. D is N-by-N (Inf for absent or
            %   unreachable pairs), alive N-by-1 logical, T the N-by-N trips
            %   and own the N-by-1 stations of the layer under test, or
            %   empty for NaN parts; b = [total; own; cross; other].
            ix = find(alive);
            parts = zeros(3, 1);
            total = 0;
            for i = ix.'
                for j = ix.'
                    if i == j || ~isfinite(D(i, j))
                        continue
                    end
                    a = T(i, j) / D(i, j);
                    total = total + a;
                    if ~isempty(own)
                        q = 3 - (own(i) + own(j));      % 1 own, 2 cross, 3 other
                        parts(q) = parts(q) + a;
                    end
                end
            end
            if isempty(own)
                parts(:) = NaN;
            end
            b = [total; parts];
        end
    end
end
