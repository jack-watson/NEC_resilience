classdef (TestTags = {'Regression'}) testRepresentationEquivalence < matlab.unittest.TestCase
%TESTREPRESENTATIONEQUIVALENCE  The PEG at tau = 0 against G: station orders and stress tests.
%
%   results = runtests("tests/testRepresentationEquivalence.m");
%   table(results)
%
%   Runs the pipeline through the station orders (runPipeline, Through =
%   "orders") once on G and once on the platform-expanded graph at tau = 0
%   with the same settings, checks that the PEG passed buildPEG.m's
%   validation, and compares the two under the tier 2 rule of the Rev2
%   Code Blueprint (decision D32; tracker row 23):
%     floats   |a - b| <= 1e-12 * max(|a|, |b|, s), s the largest magnitude
%              of the G array: station distances, corridor trips, the six
%              connected-lens metrics, the corridor efficiency, the
%              cross-system shares
%     exact    the layer distances and trips and the isolated lens, which
%              do not depend on the representation
%     orders   identical, except swaps between stations whose G values
%              agree within the bound; every swap is logged. The random
%              draws agree, and so do the tied blocks under several
%              permutations.
%   Three cases:
%     rev1Settings   the rev1 preset on the Rev1 graph (21 June 2026): the
%                    efficiency loss on haversine weights, no rounding, ties
%                    in node order. With tier 1 for G (testRev1Regression.m)
%                    this is "Rev1 settings reproduce the reference in both
%                    paths" of tracker row 23.
%     row23Settings  the graph of 4 November 2026 with the settings of row
%                    23: segment weights (D18), 12 significant digits (D20)
%                    and random ties over 100 seeded permutations (D19),
%                    which must draw the same orders in both representations
%     segmentWeights the rev1 preset on the Rev1 graph with the efficiency
%                    loss on segment weights, the reference of tracker rows
%                    4 and 24: without rounding, the near-tied pair of
%                    efficiency losses found in row 4 may swap, and nothing
%                    else may
%   and, for tracker row 24, the stress tests:
%     stressTestsWithRev1Rankings  Rev1's stored rankings (run A's station
%                    values, sorted as bosWashMain.m Section 7 sorted
%                    them) through the PEG engine at tau = 0 on the Rev1
%                    graph, whole-station removal: the curves, FRmatAll and
%                    lambda_r of runs A (efficiency) and B (giant
%                    component) of the Rev1 reference under tier 2, the
%                    giant-component curves bit for bit. The reference
%                    store is found as by testRev1Regression.m
%                    (NEC_REV1_REFERENCE, or NEC_rev1_reference beside the
%                    repository) and checked against its SHA-256 manifest;
%                    without it the test is skipped. If the environment
%                    variable NEC_PEG_STRESS_CURVES names a MAT-file with
%                    the variables curves and cfg of such a run, those
%                    curves are tested instead of new ones. This test
%                    alone reads files outside the repository. The class
%                    is tagged Regression (tracker row 40): the three
%                    cases read only the graph files in data/ but take 30
%                    to 40 minutes, so NEC_runTests.m runs the whole class
%                    in its regression suite, not the unit suite.
%   The three cases keep Rev1's DomiRank settings (weighted adjacency, the
%   Euler recursion); testDomirankStation.m checks the rev2 settings
%   (binary adjacency, analytical solve; tracker row 31), under which G and
%   the PEG's merged station graph give the same DomiRank bit for bit.
%   About an hour: the three cases 30 to 40 minutes, the stress tests about
%   20 (under a minute with NEC_PEG_STRESS_CURVES). Run it in a batch
%   session.
%
% See also RUNPIPELINE, BUILDREPRESENTATION, STATIONMETRICS, RANKSTATIONS,
%          RUNSTRESSTESTS, STRESSTESTPEG, TESTREV1REGRESSION.

    methods (TestClassSetup)
        function setPath(tc)
            % The repository's code folders on the path while the tests run
            import matlab.unittest.fixtures.PathFixture
            root = string(fileparts(fileparts(mfilename("fullpath"))));
            tc.applyFixture(PathFixture(root));
            [~, folders] = necPaths(Add=false);
            tc.applyFixture(PathFixture(folders));
        end
    end

    methods (Test)
        function rev1Settings(tc)
            % The rev1 preset on the Rev1 graph
            cfg = necConfig("rev1");
            testRepresentationEquivalence.compareRepresentations(tc, cfg);
        end

        function row23Settings(tc)
            % The graph of 4 November 2026 with the settings of tracker row 23
            % (D18-D21), Rev1's otherwise
            cfg = necConfig("rev1", "graphFile", necConfig("rev2").graphFile, ...
                "efficiencyWeights", "segment", "ranking.significantDigits", 12, ...
                "ranking.ties", "random", "ranking.permutations", 100, "ranking.seed", 1, ...
                "crossSystemShare", "sharedSystem");
            testRepresentationEquivalence.compareRepresentations(tc, cfg);
        end

        function segmentWeights(tc)
            % Tracker row 24: the PEG's rankings at tau = 0 against the
            % segment-weight reference on the Rev1 graph, up to the near-tie
            % documented in row 4 (two connected efficiency losses of NJ
            % Transit, equal on G and apart within the tier 2 bound on the
            % PEG, so that they swap and G's tied block is split).
            cfg = necConfig("rev1", "efficiencyWeights", "segment");
            swaps = testRepresentationEquivalence.compareRepresentations(tc, cfg);
            tc.verifyTrue(all(startsWith(swaps, "efficiencyDelta")), ...
                "Only the efficiency loss has near-tied stations at tau = 0: " + strjoin(swaps, "; "));
        end

        function stressTestsWithRev1Rankings(tc)
            % Tracker row 24: the PEG engine at tau = 0 with Rev1's stored
            % rankings reproduces the stress tests of runs A and B (tier 2).
            names = necNames();
            [refA, refB] = testRepresentationEquivalence.referenceRuns(tc, names);
            % New curves: the rev1 preset on the PEG with Rev1's orders; or the
            % curves of such a run that NEC_PEG_STRESS_CURVES names
            curvesFile = string(getenv("NEC_PEG_STRESS_CURVES"));
            if curvesFile == ""
                cfg = necConfig("rev1", "performance", ["efficiency", "gcc"], "representation", "PEG");
                R = struct("cfg", cfg);
                R.net = loadNetwork(cfg);
                R.rep = buildRepresentation(R.net, cfg);
                R.orders = testRepresentationEquivalence.storedOrders(refA.pS, names);
                curves = runStressTests(R, cfg, Verbose=false);
            else
                B = load(curvesFile, "curves", "cfg");
                curves = B.curves;
                cfg = B.cfg;
                tc.log(1, "Curves read from " + curvesFile);
            end
            % Either way: the rev1 preset with both measures, on the PEG at
            % tau = 0, whole-station removal, one order per lens
            tc.fatalAssertEqual([cfg.preset, cfg.graphFile, cfg.representation], ...
                ["rev1", necConfig("rev1").graphFile, "PEG"]);
            tc.fatalAssertEqual(string(cfg.performance), ["efficiency", "gcc"]);
            tc.verifyEqual([curves.engine, curves.representation, curves.removal], ["peg", "PEG", "station"]);
            tc.verifyEqual([curves.tau, curves.permutations], [0, 1]);

            % Curves of every metric, layer and scope, and how many values agree
            % bit for bit
            M = names.metrics;
            nSame = zeros(1, 2);
            nAll = zeros(1, 2);
            refs = {refA, refB};
            measures = ["efficiency", "gcc"];
            for f = 1:2
                for j = 1:height(M)
                    v = "E_arr_" + M.short(j);
                    for k = 1:size(refs{f}.(v), 1)
                        for s = 1:2
                            a = curves.(measures(f)).(M.name(j)){k, s};
                            b = refs{f}.(v){k, s};
                            testRepresentationEquivalence.tier2(tc, a, b, sprintf("%s curves, %s, layer %d, scope %d", ...
                                measures(f), M.name(j), k, s));
                            if isequal(size(a), size(b))
                                nSame(f) = nSame(f) + nnz(a == b);
                                nAll(f) = nAll(f) + numel(b);
                            end
                        end
                    end
                end
            end
            tc.log(1, sprintf("Curve values identical bit for bit: efficiency %d of %d, giant component %d of %d", ...
                nSame(1), nAll(1), nSame(2), nAll(2)));
            tc.verifyEqual(nSame(2), nAll(2), "Giant-component curves are ratios of station counts and must agree exactly.");

            % Scores
            sc = resilienceScores(curves, cfg);
            for f = 1:2
                testRepresentationEquivalence.tier2(tc, sc.(measures(f)).FR, refs{f}.FRmatAll, ...
                    "FRmatAll, " + measures(f));
                for j = 1:height(M)
                    testRepresentationEquivalence.tier2(tc, sc.(measures(f)).lambdaR(:, j), ...
                        refs{f}.("rR" + M.short(j)), "lambda_r, " + measures(f) + ", " + M.name(j));
                end
                tc.log(1, sprintf("%s scores: %d of %d FRmatAll values identical bit for bit; largest difference %.3g", ...
                    measures(f), nnz(sc.(measures(f)).FR == refs{f}.FRmatAll), numel(refs{f}.FRmatAll), ...
                    max(abs(sc.(measures(f)).FR - refs{f}.FRmatAll), [], "all")));
            end
        end
    end

    methods (Static)
        function swaps = compareRepresentations(tc, cfg)
            %COMPAREREPRESENTATIONS  The pipeline on G and on the PEG at tau = 0.
            %   swaps = COMPAREREPRESENTATIONS(tc, cfg) runs runPipeline
            %   through the station orders with the settings cfg (on G) and
            %   with cfg.representation = "PEG", verifies in the test case tc
            %   the checks of the header (tier 2, exact, orders), and returns
            %   the order swaps within the bound as a string column.
            cfgP = cfg;
            cfgP.representation = "PEG";
            % Both representations through the orders; the PEG validated
            RG = runPipeline(cfg, Through="orders", Verbose=false);
            RP = runPipeline(cfgP, Through="orders", Verbose=false);
            tc.verifyEqual(RP.rep.kind, "PEG");
            tc.verifyTrue(RP.rep.peg.validation.passed);

            % Distances and trips
            testRepresentationEquivalence.tier2(tc, RP.rep.D, RG.rep.D, "station distances");
            testRepresentationEquivalence.tier2(tc, RP.od.corridor.T, RG.od.corridor.T, "corridor trips");
            tc.verifyTrue(isequal(RP.rep.layerD, RG.rep.layerD), "Layer distances differ.");
            tc.verifyTrue(isequal({RP.od.layer.T}, {RG.od.layer.T}), "Layer trips differ.");

            % Metrics: connected lens within the bound, isolated lens exact
            names = RG.metrics.names;
            for name = names
                testRepresentationEquivalence.tier2(tc, RP.metrics.connected.(name), RG.metrics.connected.(name), "connected " + name);
                tc.verifyTrue(isequal({RP.metrics.isolated.(name)}, {RG.metrics.isolated.(name)}), ...
                    "Isolated " + name + " differs.");
            end
            testRepresentationEquivalence.tier2(tc, RP.metrics.efficiencyRemoval.E0, RG.metrics.efficiencyRemoval.E0, "corridor efficiency");

            % Cross-system shares (D21)
            csG = crossSystemShare(RG.od.corridor.T, RG.net, "sharedSystem", RG.rep.D);
            csP = crossSystemShare(RP.od.corridor.T, RP.net, "sharedSystem", RP.rep.D);
            testRepresentationEquivalence.tier2(tc, csP.table.crossShare, csG.table.crossShare, "cross-system shares");

            % Orders
            lenses = ["connected", "isolated"];
            swaps = strings(0, 1);
            for name = names
                for k = 1:numel(RG.net.S)
                    for c = 1:2
                        if c == 1
                            v = RG.metrics.connectedInLayer(k).(name);
                        else
                            v = RG.metrics.isolated(k).(name);
                        end
                        swaps = [swaps; testRepresentationEquivalence.orderCheck(tc, RG.orders.(name), RP.orders.(name), ...
                            lenses(c), k, v, sprintf("%s, layer %d, %s", name, k, lenses(c)))]; %#ok<AGROW>
                    end
                end
            end
            tc.log(matlab.unittest.Verbosity.Terse, sprintf("%d order swaps within the bound:\n%s", ...
                numel(swaps), strjoin(swaps, newline)));
        end

        function [refA, refB] = referenceRuns(tc, names)
            %REFERENCERUNS  The stress-test arrays of runs A (efficiency) and
            %   B (giant component) and run A's station values, from the Rev1
            %   reference store after its SHA-256 check; skipped without it.
            %   [refA, refB] = REFERENCERUNS(tc, names) loads from each run
            %   the curves, lambda_r and FRmatAll (names = necNames()), and
            %   pS from run A; the store is NEC_REV1_REFERENCE or else
            %   NEC_rev1_reference beside the repository.
            root = string(fileparts(fileparts(mfilename("fullpath"))));
            store = string(getenv("NEC_REV1_REFERENCE"));
            if store == ""
                store = fullfile(fileparts(root), "NEC_rev1_reference");
            end
            rel = ["runs/A_efficiency/rev1ref_workspace.mat", "runs/B_gcc/rev1ref_workspace.mat"];
            tc.assumeTrue(isfile(fullfile(store, rel(1))), "Rev1 reference store not found: " + store);
            for r = rel
                tc.fatalAssertEqual(fileSha256(fullfile(store, r)), testRev1Regression.manifestSha(store, r), ...
                    r + " does not match the store's SHA-256 manifest.");
            end
            vars = [testRev1Regression.curveVars(names), "FRmatAll"];
            refA = load(fullfile(store, rel(1)), "pS", vars{:});
            refB = load(fullfile(store, rel(2)), vars{:});
        end

        function orders = storedOrders(pS, names)
            %STOREDORDERS  Rev1's station orders from run A's stored values,
            %   as bosWashMain.m Section 7 sorted them:
            %   sort(pS(k).<metric>.NoN or .indv, "descend").
            %   orders = STOREDORDERS(pS, names) has a field per metric, each
            %   a struct with the cells connected and isolated of the layers'
            %   station orders, the layout of R.orders.
            M = names.metrics;
            orders = struct();
            for j = 1:height(M)
                [con, iso] = deal(cell(numel(pS), 1));
                for k = 1:numel(pS)
                    [~, con{k}] = sort(pS(k).(M.rev1Field(j)).NoN, "descend");
                    [~, iso{k}] = sort(pS(k).(M.rev1Field(j)).indv, "descend");
                end
                orders.(M.name(j)) = struct("connected", {con}, "isolated", {iso});
            end
        end

        function tier2(tc, a, b, what)
            %TIER2  |a - b| <= 1e-12 * max(|a|, |b|, s), s = max |b| over the
            %   finite values; equal infinities and NaN positions count as
            %   equal.
            %   TIER2(tc, a, b, what) verifies this element by element for
            %   the arrays a (PEG) and b (G), of equal size; what names them
            %   in the diagnostics. The bound applies to pairs of finite
            %   values only, so an infinite value must meet the same
            %   infinity (tracker row 40).
            tc.verifyEqual(size(a), size(b), what + ": sizes differ.");
            if ~isequal(size(a), size(b))
                return
            end
            a = double(full(a));
            b = double(full(b));
            s = max(abs(b(isfinite(b))), [], "all");
            if isempty(s), s = 0; end
            bound = 1e-12 * max(max(abs(a), abs(b)), s);
            ok = (isfinite(a) & isfinite(b) & abs(a - b) <= bound) | a == b | (isnan(a) & isnan(b));
            d = abs(a - b);
            d(ok) = 0;
            tc.verifyTrue(all(ok, "all"), sprintf("%s: %d of %d values outside the tier 2 bound (largest difference %.3g)", ...
                what, nnz(~ok), numel(ok), max(d, [], "all")));
        end

        function swaps = orderCheck(tc, oG, oP, lens, k, v, what)
            %ORDERCHECK  The orders of one lens and layer: identical, or
            %   differing only by swaps of stations whose G values agree
            %   within the tier 2 bound (returned as text).
            %   swaps = ORDERCHECK(tc, oG, oP, lens, k, v, what) compares the
            %   orders oG (G) and oP (PEG) of one metric, R.orders.<name>,
            %   for lens "connected" or "isolated" and layer k; v holds the
            %   G values of the layer's stations, what labels the
            %   diagnostics.
            swaps = strings(0, 1);
            UG = double(oG.(lens){k});
            UP = double(oP.(lens){k});
            if isfield(oG, lens + "Draw")
                tc.verifyEqual(oP.(lens + "Draw"){k}, oG.(lens + "Draw"){k}, what + ": draws differ.");
                if numel(oG.(lens + "Draw"){k}) > 1
                    % The tied blocks set the random draws (D19). With one
                    % order per lens they are only a record: a near-tie
                    % that is exact in one representation splits a block
                    % in the other, and the orders are held to the swap
                    % rule below (segmentWeights).
                    tc.verifyEqual(oP.(lens + "Blocks"){k}, oG.(lens + "Blocks"){k}, what + ": tied blocks differ.");
                end
            end
            if isequal(UG, UP)
                return
            end
            tc.verifyEqual(size(UP), size(UG), what + ": numbers of orders differ.");
            if ~isequal(size(UG), size(UP))
                return
            end
            s = max(abs(v(isfinite(v))), [], "all");
            [pos, col] = find(UG ~= UP);
            for i = 1:numel(pos)
                a = UG(pos(i), col(i));
                b = UP(pos(i), col(i));
                % Equal values (equal infinities too), or finite values
                % within the bound (tracker row 40)
                ok = v(a) == v(b) || (isfinite(v(a)) && isfinite(v(b)) && ...
                    abs(v(a) - v(b)) <= 1e-12 * max([abs(v(a)), abs(v(b)), s]));
                tc.verifyTrue(ok, sprintf("%s: stations %d and %d swap at position %d with values %.17g and %.17g", ...
                    what, a, b, pos(i), v(a), v(b)));
                if ok
                    swaps(end + 1, 1) = sprintf("%s: position %d, stations %d and %d (%.17g, %.17g)", ...
                        what, pos(i), a, b, v(a), v(b)); %#ok<AGROW>
                end
            end
        end
    end
end
