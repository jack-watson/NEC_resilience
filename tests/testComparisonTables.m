classdef testComparisonTables < matlab.unittest.TestCase
%TESTCOMPARISONTABLES  Quadrant counts (comment 6) and the reporting rule of D27.
%
%   results = runtests("tests/testComparisonTables.m");
%   table(results)
%   results = runtests("tests/testComparisonTables.m", Tag="Regression");
%
%   Checks quadrantCounts.m (comment 6; tracker row 29) and
%   reportingStats.m (comments 2 and 5; tracker row 30). The tests:
%     quadrantsToy      hand-made scores: each case's outcome on both axes,
%                       the nine cells, scale groups, a band per scope
%     quadrantErrors    bands that are negative, NaN, infinite or of the
%                       wrong size are refused, and so is a layer table of
%                       the wrong height
%     reportingToy      hand-made scores: means, ratios, the zero baseline
%                       without a ratio, node and ridership weights; an FR
%                       with the wrong number of layers is refused
%     quadrantsRev1     the plan's counts from the Rev1 reference (FRmatAll
%                       of runs A and B): recovery by efficiency 18, 71, 1,
%                       0; failure 30, 60, 0, 0; giant component 20, 68, 0, 1
%                       with 1 tie and 16, 66, 0, 5 with 3; by efficiency at
%                       epsilon = 0.005, as one band or one per scope, 16 /
%                       62 / 0 / 0 with 12 inside the band and 19 / 53 / 0 /
%                       0 with 18; RWBC alone by efficiency 3 and 12
%                       (recovery), 10 and 5 (failure), the three recovery
%                       cases where both scopes improve being LIRR, MBTA
%                       Commuter and Amtrak; the system-level table's
%                       differences, and PATH with DomiRank in failure
%                       (0.019 -> 0.182, +846%)
%     reportingRev1     the plan's Rev1 values: corridor D_f by scale, all
%                       six metrics (urban efficiency 0.204 -> 0.292, +0.088,
%                       ratio of means 42.9%, median 24.3%, mean of ratios
%                       159.6%, and the other five rows of the plan's
%                       table), and RWBC corridor recovery 0.772 -> 0.920,
%                       node-weighted 0.702 -> 0.880 (local 0.392 -> 0.328,
%                       node-weighted 0.398 -> 0.340, ratio of means
%                       -16.4%); the node weights of the Rev1 graph's
%                       layers (1,769 stations in all)
%
%   quadrantsRev1 and reportingRev1 read the Rev1 reference store (tracker
%   row 16): the folder named by the environment variable
%   NEC_REV1_REFERENCE, or else NEC_rev1_reference beside the repository.
%   The class set-up loads FRmatAll of runs A and B
%   (runs/A_efficiency/rev1ref_workspace.mat and
%   runs/B_gcc/rev1ref_workspace.mat) after checking each file against the
%   store's manifests/SHA256SUMS.txt; a file that fails the check fails
%   every test of the class. Without the store the two tests are skipped.
%   They carry the test tag Regression: NEC_runTests("regression") runs
%   them, and the default unit suite of NEC_runTests.m the other three,
%   which use hand-made scores and necNames' layers only. About 10
%   seconds.
%
% See also QUADRANTCOUNTS, REPORTINGSTATS, COMPARELENSES, TESTREV1REGRESSION.

    properties (SetAccess = private)
        Root      % repository root
        FRA       % FRmatAll of run A (efficiency)
        FRB       % FRmatAll of run B (giant component)
    end

    methods (TestClassSetup)
        function setUp(tc)
            %SETUP  The repository on the path for the class, and FRmatAll
            %   of the Rev1 reference runs A and B in tc.FRA and tc.FRB
            %   (empty when the store does not hold them).
            import matlab.unittest.fixtures.PathFixture
            % The root, tests/ (testRev1Regression.manifestSha) and the
            % folders of necPaths; the fixtures restore the path after the
            % class
            tc.Root = string(fileparts(fileparts(mfilename("fullpath"))));
            tc.applyFixture(PathFixture(tc.Root));
            tc.applyFixture(PathFixture(fullfile(tc.Root, "tests")));
            [~, folders] = necPaths(Add=false);
            tc.applyFixture(PathFixture(folders));
            % The Rev1 reference store (tracker row 16)
            store = string(getenv("NEC_REV1_REFERENCE"));
            if store == ""
                store = fullfile(fileparts(tc.Root), "NEC_rev1_reference");
            end
            % FRmatAll of runs A and B, each file checked against the store's
            % manifest first (rel, its path in the manifest's form, with /);
            % a run whose file is missing stays empty
            for run = ["A_efficiency", "B_gcc"]
                rel = "runs/" + run + "/rev1ref_workspace.mat";
                f = fullfile(store, rel);
                if ~isfile(f)
                    continue
                end
                tc.fatalAssertEqual(fileSha256(f), testRev1Regression.manifestSha(store, rel), ...
                    rel + " fails its SHA-256 check.");
                S = load(f, "FRmatAll");
                if run == "A_efficiency"
                    tc.FRA = S.FRmatAll;
                else
                    tc.FRB = S.FRmatAll;
                end
            end
        end
    end

    methods (Test)
        function quadrantsToy(tc)
            % Layer 1: corridor +0.01, local -0.02; layer 2: +0.002, +0.03;
            % layer 3: -0.04, 0; every metric and both phases alike.
            L = table(["L1"; "L2"; "L3"], ["Urban"; "Regional"; "Urban"], VariableNames=["name", "scaleLabel"]);
            dG = [0.01; 0.002; -0.04];
            dS = [-0.02; 0.03; 0];
            FR = zeros(3, 4, 6, 2);
            FR(:, 2, :, :) = 0.5;                       % G_I
            FR(:, 1, :, :) = 0.5 + repmat(dG, 1, 1, 6, 2);
            FR(:, 4, :, :) = 0.4;                       % S_I
            FR(:, 3, :, :) = 0.4 + repmat(dS, 1, 1, 6, 2);
            % One measure, exact signs: each layer's outcome on both axes
            % (Degree, recovery)
            sc = struct("measures", "efficiency", "efficiency", struct("FR", FR));
            Q = quadrantCounts(sc, L, 0);
            c = Q.cases(Q.cases.phase == "recovery" & Q.cases.metric == "Degree", :);
            tc.verifyEqual(c.corridor, ["gain"; "gain"; "loss"]);
            tc.verifyEqual(c.local, ["loss"; "gain"; "no change"]);
            tc.verifyEqual(c.quadrant, ["corridor gain, local loss"; "both improve"; "within band"]);
            % The counts over the six metrics (18 cases), and the nine cells
            n = Q.counts(Q.counts.phase == "recovery" & Q.counts.metric == "All" & Q.counts.scaleGroup == "All", :);
            tc.verifyEqual([n.nCases, n.bothImprove, n.corridorGainLocalLoss, n.withinBand], [18 6 6 6]);
            tc.verifyEqual([n.gain_loss, n.gain_gain, n.loss_none], [6 6 6]);
            % A scale group: the two urban layers (Closeness, failure)
            u = Q.counts(Q.counts.phase == "failure" & Q.counts.metric == "Closeness" & Q.counts.scaleGroup == "Urban", :);
            tc.verifyEqual([u.nCases, u.corridorGainLocalLoss, u.withinBand], [2 1 1]);
            % A band per scope: corridor 0.005, local 0.025
            Qb = quadrantCounts(sc, L, [0.005 0.025]);
            c = Qb.cases(Qb.cases.phase == "recovery" & Qb.cases.metric == "Degree", :);
            tc.verifyEqual(c.corridor, ["gain"; "no change"; "loss"]);
            tc.verifyEqual(c.local, ["no change"; "gain"; "no change"]);
            tc.verifyEqual(c.quadrant, repmat("within band", 3, 1));
            tc.verifyEqual(Qb.epsilon, [0.005 0.025]);
        end

        function quadrantErrors(tc)
            % Bands that are negative, NaN, of three values or infinite, and
            % a layer table of 14 rows for an FR of 15 layers
            sc = struct("measures", "efficiency", "efficiency", struct("FR", zeros(15, 4, 6, 2)));
            L = necNames().layers;
            for e = {-0.001, NaN, [0.1 0.2 0.3], Inf}
                tc.verifyError(@() quadrantCounts(sc, L, e{1}), "quadrantCounts:epsilon");
            end
            tc.verifyError(@() quadrantCounts(sc, L(1:14, :), 0), "quadrantCounts:layers");
        end

        function reportingToy(tc)
            % Two layers, scores identical for every metric: layer 1 (N = 10,
            % R = 300) I 0.2 -> C 0.3; layer 2 (N = 30, R = 100) I 0 -> C 0.1.
            layers = table(["L1"; "L2"], ["Urban"; "Regional"], [10; 30], ...
                VariableNames=["name", "scaleLabel", "nStations"]);
            net = struct("layers", layers, "rshpLayer", {{[100; 200; NaN]; [60; 40]}});
            FR = zeros(2, 4, 6, 2);
            FR(:, 2, :, :) = repmat([0.2; 0], 1, 1, 6, 2);      % G_I
            FR(:, 1, :, :) = repmat([0.3; 0.1], 1, 1, 6, 2);    % G_C
            % S_I and S_C: no local change
            FR(:, 4, :, :) = 0.5;
            FR(:, 3, :, :) = 0.5;
            S = reportingStats(struct("measures", "efficiency", "efficiency", struct("FR", FR)), net);
            % Degree, recovery, corridor: means over both layers (ratio of
            % means 100%); per-case changes of layer 1 only (+50%), since
            % layer 2's baseline is zero; node and ridership weights
            row = S(S.phase == "recovery" & S.scope == "corridor" & S.metric == "Degree" & S.scaleGroup == "All", :);
            tc.verifyEqual([row.nCases, row.nNoRatio], [2 1]);
            tc.verifyEqual([row.I, row.C, row.diff], [0.1 0.2 0.1], "AbsTol", 1e-15);
            tc.verifyEqual(row.ratioOfMeans, 100, "AbsTol", 1e-12);
            tc.verifyEqual([row.median, row.min, row.max, row.meanOfRatios], [50 50 50 50], "AbsTol", 1e-12);
            tc.verifyEqual([row.I_node, row.C_node], [0.2 * 10 / 40, (0.3 * 10 + 0.1 * 30) / 40], "AbsTol", 1e-15);
            tc.verifyEqual([row.I_ridership, row.C_ridership], [0.2 * 300 / 400, (0.3 * 300 + 0.1 * 100) / 400], ...
                "AbsTol", 1e-15);
            tc.verifyEqual(row.ratioOfMeans_node, 100 * (row.C_node / row.I_node - 1), "RelTol", 1e-12);
            % All six metrics pooled: the same means, 12 cases
            all6 = S(S.phase == "recovery" & S.scope == "corridor" & S.metric == "All" & S.scaleGroup == "All", :);
            tc.verifyEqual([all6.nCases, all6.nNoRatio], [12 6]);
            tc.verifyEqual([all6.I, all6.C, all6.I_node], [row.I, row.C, row.I_node], "AbsTol", 1e-15);
            % The local scope: no change
            loc = S(S.phase == "failure" & S.scope == "local" & S.metric == "All" & S.scaleGroup == "Urban", :);
            tc.verifyEqual([loc.diff, loc.ratioOfMeans, loc.median], [0 0 0]);
            % Ridership weights: each layer's sum, NaN left out
            tc.verifyEqual(S.Properties.UserData.weights.ridership, [300; 100]);
            % An FR of three layers for a network of two
            tc.verifyError(@() reportingStats(struct("measures", "efficiency", "efficiency", ...
                struct("FR", zeros(3, 4, 6, 2))), net), "reportingStats:layers");
        end
    end

    % The tests that read the Rev1 reference store (test tag Regression)
    methods (Test, TestTags = {'Regression'})
        function quadrantsRev1(tc)
            % The Rev1 scores of both measures, classified by exact signs
            tc.assumeNotEmpty(tc.FRB, "Rev1 reference store not found.");
            sc = testComparisonTables.scores(tc.FRA, tc.FRB);
            L = necNames().layers;
            Q = quadrantCounts(sc, L, 0);
            tc.verifyEqual(Q.epsilon, [0 0]);
            % The plan's counts over all metrics, one row per measure and
            % phase (efficiency recovery, failure; GCC recovery, failure):
            % the four quadrants and the cases within the band; then RWBC
            want = [18 71 1 0 0; 30 60 0 0 0; 20 68 0 1 1; 16 66 0 5 3];
            tc.verifyEqual(testComparisonTables.counts(Q, "All"), want);
            tc.verifyEqual(testComparisonTables.counts(Q, "RWBC", "efficiency"), [3 12 0 0 0; 10 5 0 0 0]);
            % The plan's band 0.005, by efficiency; the same as one band per
            % scope
            Q5 = quadrantCounts(sc, L, 0.005);
            tc.verifyEqual(testComparisonTables.counts(Q5, "All", "efficiency"), [16 62 0 0 12; 19 53 0 0 18]);
            tc.verifyEqual(quadrantCounts(sc, L, [0.005 0.005]).counts, Q5.counts);
            % The three RWBC recovery cases where both scopes improve
            c = Q.cases;
            both = c.measure == "efficiency" & c.phase == "recovery" & c.metric == "RWBC" ...
                & c.quadrant == "both improve";
            tc.verifyEqual(sort(c.system(both)), sort(["LIRR"; "MBTA Commuter"; "Amtrak"]));
            % The system-level table
            tc.verifyEqual(height(c), 2 * 2 * 15 * 6);
            tc.verifyEqual(c.dG, c.G_C - c.G_I);
            tc.verifyEqual(c.relG, 100 * c.dG ./ c.G_I);
            tc.verifyEqual(c.dS, c.S_C - c.S_I);
            row = c.measure == "efficiency" & c.phase == "failure" & c.system == "PATH" & c.metric == "DomiRank";
            tc.verifyEqual(round(c.relG(row)), 846, "PATH with DomiRank: 0.019 -> 0.182 (+846%).");
        end

        function reportingRev1(tc)
            % The Rev1 scores on the layers of the Rev1 graph (rev1 preset)
            tc.assumeNotEmpty(tc.FRB, "Rev1 reference store not found.");
            sc = testComparisonTables.scores(tc.FRA, tc.FRB);
            net = loadNetwork(necConfig("rev1"));
            S = reportingStats(sc, net);
            % One row per measure, phase, scope, metric (six and All) and
            % scale group
            tc.verifyEqual(height(S), 2 * 2 * 2 * 7 * 4);
            % The plan's table (comment 2): corridor D_f, all six metrics, by scale
            %       I      C      diff    mean of ratios  ratio of means  median
            plan = [0.204  0.292  0.088   159.6           42.9            24.3; ...   % urban, efficiency
                    0.200  0.261  0.060    68.8           30.1            27.2; ...   % regional
                    0.570  0.617  0.048     8.7            8.4             7.6; ...   % intercity
                    0.155  0.244  0.089   324.3           57.7            26.5; ...   % urban, GCC
                    0.154  0.189  0.035   117.3           23.0            15.3; ...   % regional
                    0.474  0.530  0.057    13.5           11.9             7.8];      % intercity
            % Each row rounded as printed (the scores to 3 decimals, within
            % one unit of the last; the percentages to 1 decimal), the ratio
            % of means from its definition, and the cases (6 per layer)
            groups = ["Urban", "Regional", "Intercity"];
            r = 0;
            for m = ["efficiency", "gcc"]
                for g = groups
                    r = r + 1;
                    row = S(S.measure == m & S.phase == "failure" & S.scope == "corridor" & ...
                        S.metric == "All" & S.scaleGroup == g, :);
                    tc.assertEqual(height(row), 1);
                    got = [round([row.I, row.C, row.diff], 3), round([row.meanOfRatios, row.ratioOfMeans, row.median], 1)];
                    tc.verifyEqual(got, plan(r, :), "AbsTol", 1.01e-3, sprintf("%s, %s", m, g));
                    tc.verifyEqual(row.ratioOfMeans, 100 * (row.C / row.I - 1), "RelTol", 1e-12);
                    tc.verifyEqual(row.nCases, 6 * nnz(net.layers.scaleLabel == g));
                end
            end
            % Comment 5: RWBC by efficiency, unweighted and node-weighted
            rec = S(S.measure == "efficiency" & S.phase == "recovery" & S.metric == "RWBC" & S.scaleGroup == "All", :);
            cor = rec(rec.scope == "corridor", :);
            loc = rec(rec.scope == "local", :);
            tc.verifyEqual(round([cor.I, cor.C, cor.I_node, cor.C_node], 3), [0.772 0.920 0.702 0.880]);
            tc.verifyEqual(round([loc.I, loc.C, loc.I_node, loc.C_node], 3), [0.392 0.328 0.398 0.340]);
            tc.verifyEqual(round(loc.ratioOfMeans, 1), -16.4, "Audit item 2: -16.4%, not -16.3%.");
            tc.verifyEqual(cor.diff_node, cor.C_node - cor.I_node, "AbsTol", 1e-15);
            % The node weights: each layer's stations, 1,769 in all
            w = S.Properties.UserData.weights;
            tc.verifyEqual(w.nStations, net.layers.nStations);
            tc.verifyEqual(sum(w.nStations), 1769);
        end
    end

    methods (Static)
        function sc = scores(FRA, FRB)
            %SCORES  A scores struct with Rev1's two measures.
            %   FRA and FRB are FRmatAll of runs A (efficiency) and B (giant
            %   component); sc has the fields of resilienceScores.m that
            %   quadrantCounts.m and reportingStats.m read.
            sc = struct("measures", ["efficiency", "gcc"], "labels", ["Efficiency", "GCC"], ...
                "efficiency", struct("FR", FRA), "gcc", struct("FR", FRB));
        end

        function n = counts(Q, metric, measure)
            %COUNTS  [both improve, corridor gain/local loss, local gain/corridor
            %   loss, both decline, within band], one row per measure and phase.
            %   Q is quadrantCounts' output, metric "All" or a metric's
            %   abbreviation, measure one measure (all measures without
            %   it); the scale group is "All".
            c = Q.counts(Q.counts.metric == metric & Q.counts.scaleGroup == "All", :);
            if nargin > 2
                c = c(c.measure == measure, :);
            end
            n = [c.bothImprove, c.corridorGainLocalLoss, c.localGainCorridorLoss, c.bothDecline, c.withinBand];
        end
    end
end
