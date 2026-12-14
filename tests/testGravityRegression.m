classdef (TestTags = {'Regression'}) testGravityRegression < matlab.unittest.TestCase
%TESTGRAVITYREGRESSION  The 22 rev1gravity runs against run D of the Rev1 reference.
%
%   NEC_runExperiments(Set="rev1gravity")      % the 22 runs, 2-4 hours
%   results = runtests("tests/testGravityRegression.m");
%   table(results)
%
%   Compares the runs of the experiment table's set rev1gravity (tracker
%   row 35; results/rev1gravity/<id>/, or the folder named by the
%   environment variable NEC_REV1GRAVITY_RUNS) with run D of the Rev1
%   reference (tracker row 16): the Rev1 gravity sweep
%   (gravityMdlSensitivity.m) and its downstream stress tests
%   (gravityResilienceSensitivity.m) under the 11 power-law and 11
%   exponential deterrence models, theta 0.5-3.0, with RWBC and network
%   efficiency only. Both first stages are checked (D44). The tests:
%     configurations       the runs' settings: the rev1 preset with the
%                          sweep's model, the haversine first stage, the
%                          sweep's rule for the layers' ridership, each
%                          layer's own d0, RWBC and efficiency alone, one
%                          permutation, the Rev1 graph file; and run D's
%                          gravity models computed, not loaded
%     firstStageHaversine  R.od.firstStage, the sweep on the loader's
%                          haversine weights (d0 = 28.599), against
%                          runSummary, tripLengthTbl and systemShareTbl of
%                          sensitivity/GMSA_results_01_13Jul2026.mat
%     firstStageSegment    R.od.corridor, the sweep on the segment weights
%                          of the analysis (d0 = 27.684), against
%                          gmRunSummary of
%                          gravityResSA_GMResults_01_14Jul2026.mat, the
%                          table the printed Supplementary Table 3
%                          reproduces; run D's two copies of that table
%                          agree, and every run stops at the 30,000-
%                          iteration cap
%   and against the downstream results of GMRSA_results_01.mat:
%     corridorTrips        the corridor OD of every run (out.gmOut.T)
%     layerTrips           each layer's OD (out.localGravityOut{k}.T: the
%                          sweep's rule for the layers' ridership, zero,
%                          negative and missing values set to 1, and each
%                          layer's own d0), with the solver's iterations
%     rwbcValues           the connected values (out.rwbcNoNAll), also over
%                          each layer's stations, and each layer's isolated
%                          values (out.localRWBC)
%     rankShifts           rankShiftTbl, recomputed from the runs' RWBC with
%                          the downstream script's own helper functions
%                          (extracted from run D's copy of
%                          gravityResilienceSensitivity.m)
%     curves               curveTbl, against R.curves.efficiency.rwbc
%     scores               resilienceTbl, recomputed from the runs' curves
%                          with the same helpers, and R.scores (rho_r, D_f,
%                          lambda_r)
%     summary              runSummaryExt: the sweep's columns and the
%                          downstream means
%   Everything is held to tier 2 (D32: |a - b| <= 1e-12 max(|a|, |b|, s),
%   s the largest reference magnitude; identical counts, labels and
%   NaN positions). The trips and RWBC come from run D's arithmetic
%   (gravityOD.m reproduces the sweep's solver bit for bit), and the tests
%   log how many of them also agree bit for bit (tier 1); the stress tests
%   run on the state engine on the parallel pool (cfg.parallel), where run
%   D ran Rev1's engine serially, so their sums can differ in the last bits.
%
%   The reference store is the folder named by NEC_REV1_REFERENCE, or else
%   NEC_rev1_reference beside the repository; run D's three .mat files are
%   checked against its manifests/SHA256SUMS.txt first. Without the store
%   or the runs the tests are skipped. The class carries the test tag
%   Regression: NEC_runTests("regression") runs it (its options Reference
%   and GravityRuns set the two variables), and the default unit suite
%   leaves it out. About two minutes, most of it in the class set-up, which
%   loads the 22 runs (about 1.5 GB) and run D's results.
%
% See also NEC_RUNEXPERIMENTS, TESTEXPERIMENTRUNNER, TESTREV1REGRESSION,
%          GRAVITYSWEEPTABLE, GRAVITYDIAGNOSTICS.

    properties (SetAccess = private)
        Root      % repository root
        Runs      % 22-by-1 cell of the runs, in run D's order (runID 1-22)
        Ids       % their ids
        D         % run D downstream: curveTbl, rankShiftTbl, resilienceTbl, runSummaryExt, out
        GM        % run D's segment-weight sweep: gmRunSummary
        GMSA      % run D's haversine first stage: runSummary, tripLengthTbl, systemShareTbl
        Ours      % the runs' tables in run D's layout
        Figures0  % figures open before the class, which its teardown leaves
    end

    methods (TestClassSetup)
        function loadAll(tc)
            %LOADALL  The repository on the path, run D's results (checked
            %   against the store's manifest), the downstream script's
            %   helpers and the 22 runs, in the properties; the class is
            %   skipped without the store or the runs.
            import matlab.unittest.fixtures.PathFixture
            import matlab.unittest.fixtures.TemporaryFolderFixture
            % The figures already open, which the class teardown leaves open
            tc.Figures0 = findall(groot, "Type", "figure");
            % The root and the folders of necPaths; the fixtures restore the
            % path after the class
            tc.Root = string(fileparts(fileparts(mfilename("fullpath"))));
            tc.applyFixture(PathFixture(tc.Root));
            [~, folders] = necPaths(Add=false);
            tc.applyFixture(PathFixture(folders));

            % The Rev1 reference store and its run D (tracker row 16)
            store = string(getenv("NEC_REV1_REFERENCE"));
            if store == ""
                store = fullfile(fileparts(tc.Root), "NEC_rev1_reference");
            end
            runD = fullfile(store, "runs", "D_gravity");
            tc.assumeTrue(isfolder(runD), "Run D of the Rev1 reference store not found: " + runD);
            % The set's runs: a folder with run.mat for every row of the
            % experiment table's set rev1gravity
            runsDir = string(getenv("NEC_REV1GRAVITY_RUNS"));
            if runsDir == ""
                runsDir = fullfile(tc.Root, "results", "rev1gravity");
            end
            E = experimentTable(fullfile(tc.Root, "config", "experiments.csv"));
            E = E(E.set == "rev1gravity", :);
            have = arrayfun(@(id) isfile(fullfile(runsDir, id, "run.mat")), E.id);
            tc.assumeTrue(all(have), sprintf("%d of %d rev1gravity runs found in %s.", ...
                nnz(have), height(E), runsDir));

            % Run D's three files, each checked against the store's manifest
            % (files holds their paths in the manifest's form, with /)
            files = ["runs/D_gravity/GMRSA_results_01.mat", ...
                "runs/D_gravity/gravityResSA_GMResults_01_14Jul2026.mat", ...
                "runs/D_gravity/sensitivity/GMSA_results_01_13Jul2026.mat"];
            for f = files
                tc.fatalAssertEqual(fileSha256(fullfile(store, f)), ...
                    testGravityRegression.manifestSha(store, f), ...
                    f + " does not match the store's SHA-256 manifest.");
            end
            tc.D = load(fullfile(store, files(1)), "curveTbl", "rankShiftTbl", "resilienceTbl", ...
                "runSummaryExt", "out");
            % Loading out recreates the figures whose handles run D saved:
            % delete them and drop the field
            if isfield(tc.D.out, "figHandles")
                delete(tc.D.out.figHandles(isgraphics(tc.D.out.figHandles)));
                tc.D.out = rmfield(tc.D.out, "figHandles");
            end
            tc.GM = load(fullfile(store, files(2)), "gmRunSummary");
            tc.GMSA = load(fullfile(store, files(3)), "runSummary", "tripLengthTbl", "systemShareTbl");

            % The downstream script's helpers, each in a file of its own
            % (grs_<name>) in a temporary folder on the path
            tmp = tc.applyFixture(TemporaryFolderFixture);
            testGravityRegression.extractLocal(fullfile(runD, "sensitivity", "gravityResilienceSensitivity.m"), ...
                ["ranksFromScores", "rankCorrs", "topKOverlap", "resilienceMetrics", "phaseScores", ...
                "safeDivide", "addBaselineDeltas", "aggregateRunSummary"], "grs_", string(tmp.Folder));
            tc.applyFixture(PathFixture(string(tmp.Folder)));

            % The runs, in run D's order: for each row of its run summary the
            % configuration of the same form and theta, loaded without the
            % fields the tests do not read (rep, orders, compare)
            rs = tc.D.out.gmRunSummary;
            tc.Runs = cell(height(rs), 1);
            tc.Ids = strings(height(rs), 1);
            for r = 1:height(rs)
                i = find(cellfun(@(c) c.gravity.form == rs.deterrence(r) ...
                    && abs(c.gravity.alpha - rs.theta(r)) < 1e-12, E.cfg));
                tc.fatalAssertNumElements(i, 1, sprintf("No single run for %s %g.", rs.deterrence(r), rs.theta(r)));
                R = loadRun(fullfile(runsDir, E.id(i)));
                R = rmfield(R, intersect(fieldnames(R), ["rep", "orders", "compare"]));
                tc.Runs{r} = R;
                tc.Ids(r) = E.id(i);
            end
            % The runs' downstream tables, built as run D built its own
            tc.Ours = testGravityRegression.downstreamTables(tc.Runs, rs, tc.D.out.baselineRunID, ...
                string(tc.D.out.options.SystemNames));
        end
    end

    methods (TestClassTeardown)
        function closeFigures(tc)
            %CLOSEFIGURES  Closes the figures the class opened (loading run
            %   D's results opens some), hidden ones too, and no other
            %   figure of the session (tracker row 40).
            open = findall(groot, "Type", "figure");
            delete(open(~ismember(open, tc.Figures0)));
        end
    end

    methods (Test)
        function configurations(tc)
            % Each run's settings against its row of run D's run summary
            rs = tc.D.out.gmRunSummary;
            for r = 1:numel(tc.Runs)
                R = tc.Runs{r};
                c = R.cfg;
                tc.verifyEqual([c.preset, c.gravity.form, c.gravity.firstStage, ...
                    c.ridership.layerMissingRule, c.gravity.layerScale], ...
                    ["rev1", rs.deterrence(r), "haversine", "nonpositive", "localMedian"], tc.Ids(r));
                tc.verifyEqual(c.gravity.alpha, rs.theta(r), tc.Ids(r));
                tc.verifyEqual(string(R.metrics.names), "rwbc", tc.Ids(r));
                tc.verifyEqual(string(R.curves.measures), "efficiency", tc.Ids(r));
                tc.verifyEqual(string(R.curves.metrics), "rwbc", tc.Ids(r));
                tc.verifyEqual(R.curves.permutations, 1, tc.Ids(r));
                % The file's name, whichever platform saved the run: a
                % path saved on Windows is not split by fileparts on Linux
                parts = split(string(R.net.file), ["/", "\"]);
                tc.verifyEqual(parts(end), "BosWash_graph_21Jun2026.mat", tc.Ids(r));
            end
            % Run D computed its gravity models rather than loading them
            tc.verifyEqual(tc.D.out.gravitySource, "computed");
        end

        function firstStageHaversine(tc)
            % The sweep's tables from the runs' haversine first stage,
            % without the notes that gravitySweepTable keeps in UserData
            [rs, tl, ss] = gravitySweepTable(testGravityRegression.sweepRuns(tc.Runs, "firstStage"));
            rs.Properties.UserData = [];
            testGravityRegression.tableTier2(tc, rs, tc.GMSA.runSummary, "haversine runSummary");
            testGravityRegression.tableTier2(tc, tl, tc.GMSA.tripLengthTbl, "haversine tripLengthTbl");
            testGravityRegression.tableTier2(tc, ss, tc.GMSA.systemShareTbl, "haversine systemShareTbl");
            % The scale distance d0 on the haversine weights; the tier 1
            % counts, logged
            tc.verifyEqual(rs.expDistanceScale(1), 28.5991451, RelTol=1e-8);
            tc.log(1, sprintf("Haversine first stage bit for bit (tier 1): runSummary %d, tripLengthTbl %d, systemShareTbl %d.", ...
                isequaln(rs, tc.GMSA.runSummary), isequaln(tl, tc.GMSA.tripLengthTbl), ...
                isequaln(ss, tc.GMSA.systemShareTbl)));
        end

        function firstStageSegment(tc)
            % The sweep's table from the runs' corridor OD on the segment
            % weights against gmRunSummary, and run D's two copies of it
            rs = gravitySweepTable(testGravityRegression.sweepRuns(tc.Runs, "corridor"));
            rs.Properties.UserData = [];
            testGravityRegression.tableTier2(tc, rs, tc.GM.gmRunSummary, ...
                "segment gmRunSummary (Supplementary Table 3)");
            testGravityRegression.tableTier2(tc, tc.D.out.gmRunSummary, tc.GM.gmRunSummary, ...
                "run D's two copies of gmRunSummary");
            % d0 on the segment weights, the solver's iteration cap, and the
            % tier 1 result, logged
            tc.verifyEqual(rs.expDistanceScale(1), 27.6838498909374, RelTol=1e-13);
            tc.verifyTrue(all(rs.iters == 30000) && ~any(rs.converged), ...
                "Every run stops at the 30,000-iteration cap.");
            tc.log(1, sprintf("Segment first stage bit for bit (tier 1): %d.", isequaln(rs, tc.GM.gmRunSummary)));
        end

        function corridorTrips(tc)
            % Each run's corridor OD against run D's; tier 1 counted and
            % logged
            T0 = tc.D.out.gmOut.T;
            same = false(numel(tc.Runs), 1);
            for r = 1:numel(tc.Runs)
                T = tc.Runs{r}.od.corridor.T;
                testGravityRegression.tier2(tc, T, T0{r}, tc.Ids(r) + ": corridor trips");
                same(r) = isequaln(T, T0{r});
            end
            tc.log(1, sprintf("Corridor trips bit for bit (tier 1) in %d of %d runs.", nnz(same), numel(same)));
        end

        function layerTrips(tc)
            % Each run's layer ODs against run D's, with the solver's
            % iterations and convergence and, for the exponential models,
            % each layer's own d0; tier 1 counted and logged
            L = tc.D.out.localGravityOut;
            Q = tc.D.out.localGravitySummary;
            K = numel(L);
            same = false(numel(tc.Runs), K);
            for r = 1:numel(tc.Runs)
                for k = 1:K
                    lay = tc.Runs{r}.od.layer(k);
                    what = sprintf("%s: layer %d", tc.Ids(r), k);
                    testGravityRegression.tier2(tc, lay.T, L{k}.T{r}, what + " trips");
                    same(r, k) = isequaln(lay.T, L{k}.T{r});
                    tc.verifyEqual([lay.info.iters, lay.info.converged], [Q{k}.iters(r), Q{k}.converged(r)], ...
                        what + ": iterations");
                    if tc.Runs{r}.cfg.gravity.form == "exponential"
                        tc.verifyEqual(lay.info.scale, L{k}.expDistanceScale, what + ": the layer's own d0");
                    end
                end
            end
            tc.log(1, sprintf("Layer trips bit for bit (tier 1) in %d of %d cases.", nnz(same), numel(same)));
        end

        function rwbcValues(tc)
            % Each run's connected RWBC over G, each layer's isolated RWBC
            % and the connected values over each layer's stations; tier 1
            % counted over the first two
            o = tc.D.out;
            K = numel(o.localRWBC);
            same = 0;
            n = 0;
            for r = 1:numel(tc.Runs)
                R = tc.Runs{r};
                m = R.metrics;
                testGravityRegression.tier2(tc, m.connected.rwbc, o.rwbcNoNAll(:, r), tc.Ids(r) + ": connected RWBC");
                same = same + isequaln(m.connected.rwbc, o.rwbcNoNAll(:, r));
                n = n + 1;
                for k = 1:K
                    what = sprintf("%s: layer %d", tc.Ids(r), k);
                    testGravityRegression.tier2(tc, m.isolated(k).rwbc, o.localRWBC{k}(:, r), what + " isolated RWBC");
                    testGravityRegression.tier2(tc, m.connectedInLayer(k).rwbc, ...
                        o.rwbcNoNAll(R.net.stationIdx{k}, r), what + " connected RWBC");
                    same = same + isequaln(m.isolated(k).rwbc, o.localRWBC{k}(:, r));
                    n = n + 1;
                end
            end
            tc.log(1, sprintf("RWBC bit for bit (tier 1) in %d of %d vectors.", same, n));
        end

        function rankShifts(tc)
            % rankShiftTbl as run D's helpers build it from the runs' RWBC
            % (class set-up)
            testGravityRegression.tableTier2(tc, tc.Ours.rankShiftTbl, tc.D.rankShiftTbl, "rankShiftTbl");
        end

        function curves(tc)
            % curveTbl's curves, one per run, layer, scope (G, S) and order
            % (NoN, the connected lens; indv, the isolated lens), each in
            % the order of its steps
            C = tc.D.curveTbl;
            [g, key] = findgroups(C(:, ["runID", "systemIndex", "networkScope", "sequenceType"]));
            ref = splitapply(@(s, e) {testGravityRegression.byStep(s, e)}, C.step, C.efficiency, g);
            rs = tc.D.out.gmRunSummary;
            nCurves = 0;
            % Each run's four curves of each layer: the corridor (G) and the
            % layer (S), each under the connected (NoN) and isolated (indv)
            % order
            for r = 1:numel(tc.Runs)
                E = tc.Runs{r}.curves.efficiency.rwbc;
                for k = 1:size(E, 1)
                    got = {E{k, 1}(1, :), E{k, 1}(2, :), E{k, 2}(1, :), E{k, 2}(2, :)};
                    scope = ["G", "G", "S", "S"];
                    seq = ["NoN", "indv", "NoN", "indv"];
                    for c = 1:4
                        q = find(key.runID == rs.runID(r) & key.systemIndex == k & ...
                            key.networkScope == scope(c) & key.sequenceType == seq(c));
                        tc.verifyNumElements(q, 1);
                        if isscalar(q)
                            testGravityRegression.tier2(tc, got{c}(:), ref{q}, ...
                                sprintf("%s: layer %d, %s %s curve", tc.Ids(r), k, scope(c), seq(c)));
                            nCurves = nCurves + 1;
                        end
                    end
                end
            end
            % Every curve of curveTbl was compared once
            tc.verifyEqual(nCurves, height(key), "Every curve of curveTbl is compared.");
        end

        function scores(tc)
            % Run D's resilience table from the runs' curves, with its helpers
            testGravityRegression.tableTier2(tc, tc.Ours.resilienceTbl, tc.D.resilienceTbl, "resilienceTbl");
            % and the pipeline's scores, which compute the same rho_r, D_f and lambda_r
            Q = tc.Ours.resilienceTbl;
            rs = tc.D.out.gmRunSummary;
            for r = 1:numel(tc.Runs)
                sc = tc.Runs{r}.scores.efficiency;
                q = Q(Q.runID == rs.runID(r), :);
                % FR of the run's one metric (RWBC), recovery then failure,
                % against the table's eight columns
                FR = squeeze(sc.FR(:, :, 1, :));          % K-by-4-by-2
                testGravityRegression.tier2(tc, [FR(:, :, 1), FR(:, :, 2)], ...
                    [q.GNoNRecovery, q.GIndvRecovery, q.SNoNRecovery, q.SIndvRecovery, ...
                    q.GNoNFailure, q.GIndvFailure, q.SNoNFailure, q.SIndvFailure], tc.Ids(r) + ": FR");
                testGravityRegression.tier2(tc, sc.lambdaR(:, 1), q.lambdaRecovery, tc.Ids(r) + ": lambda_r");
            end
        end

        function summary(tc)
            % runSummaryExt from the runs' sweep table and their downstream
            % tables (class set-up)
            testGravityRegression.tableTier2(tc, tc.Ours.runSummaryExt, tc.D.runSummaryExt, "runSummaryExt");
        end
    end

    methods (Static)
        function T = sweepRuns(runs, field)
            %SWEEPRUNS  gravitySweepTable's input from the runs' od.(field).
            %   runs is the cell of run states and field "firstStage" or
            %   "corridor"; T has one element per run: deterrence, theta,
            %   info and diagnostics.
            T = struct("deterrence", {}, "theta", {}, "info", {}, "diagnostics", {});
            for r = 1:numel(runs)
                c = runs{r}.cfg.gravity;
                x = runs{r}.od.(field);
                T(r) = struct("deterrence", c.form, "theta", c.alpha, "info", x.info, ...
                    "diagnostics", x.diagnostics);
            end
        end

        function O = downstreamTables(runs, rs, baselineRunID, names)
            %DOWNSTREAMTABLES  rankShiftTbl, resilienceTbl and runSummaryExt of
            %   the runs, built as gravityResilienceSensitivity.m built them,
            %   with its own helpers (grs_*) on the runs' RWBC and curves;
            %   names are run D's labels of the systems.
            %   rs is run D's gmRunSummary (runID, deterrence and theta of
            %   each run) and baselineRunID its baseline run; O holds the
            %   three tables.
            % One row per layer and run: K layers, nR runs, b the baseline
            K = numel(runs{1}.metrics.isolated);
            nR = numel(runs);
            b = find(rs.runID == baselineRunID, 1);
            rankRows = cell(K * nR, 23);
            resRows = cell(K * nR, 20);
            row = 0;
            % For each layer the baseline run's ranks; for each run the rank
            % correlations and the top-k overlaps and shifts (kEff =
            % min(10, n)) against the baseline and within the run, and the
            % resilience metrics of its four curves
            for s = 1:K
                nS = numel(runs{1}.metrics.isolated(s).rwbc);
                kEff = min(10, nS);
                [baseNoNRank, baseNoNOrder] = grs_ranksFromScores(runs{b}.metrics.connectedInLayer(s).rwbc);
                [baseIndvRank, baseIndvOrder] = grs_ranksFromScores(runs{b}.metrics.isolated(s).rwbc);
                for r = 1:nR
                    row = row + 1;
                    [NoNRank, NoNOrder] = grs_ranksFromScores(runs{r}.metrics.connectedInLayer(s).rwbc);
                    [indvRank, indvOrder] = grs_ranksFromScores(runs{r}.metrics.isolated(s).rwbc);
                    [rhoNoN, tauNoN] = grs_rankCorrs(NoNRank, baseNoNRank);
                    [rhoIndv, tauIndv] = grs_rankCorrs(indvRank, baseIndvRank);
                    [rhoLocalGlobal, tauLocalGlobal] = grs_rankCorrs(indvRank, NoNRank);
                    [topNoNOverlap, topNoNJaccard] = grs_topKOverlap(NoNOrder, baseNoNOrder, kEff);
                    [topIndvOverlap, topIndvJaccard] = grs_topKOverlap(indvOrder, baseIndvOrder, kEff);
                    [topIndvNoNOverlap, topIndvNoNJaccard] = grs_topKOverlap(indvOrder, NoNOrder, kEff);
                    indvTop = indvOrder(1:kEff);
                    NoNTop = NoNOrder(1:kEff);
                    dI2C = indvRank(indvTop) - NoNRank(indvTop);
                    dC2I = NoNRank(NoNTop) - indvRank(NoNTop);
                    rankRows(row, :) = {rs.runID(r), rs.deterrence(r), rs.theta(r), s, names(s), nS, kEff, ...
                        rhoNoN, tauNoN, rhoIndv, tauIndv, rhoLocalGlobal, tauLocalGlobal, ...
                        topNoNOverlap, topNoNJaccard, topIndvOverlap, topIndvJaccard, ...
                        topIndvNoNOverlap, topIndvNoNJaccard, mean(abs([dI2C(:); dC2I(:)]), 'omitnan'), ...
                        mean(dI2C, 'omitnan'), mean(dC2I, 'omitnan'), mean(abs(indvRank - NoNRank), 'omitnan')};
                    E = runs{r}.curves.efficiency.rwbc;
                    mG = grs_resilienceMetrics(E{s, 1}(1, :), E{s, 1}(2, :), E{s, 2}(1, :), E{s, 2}(2, :));
                    resRows(row, :) = {rs.runID(r), rs.deterrence(r), rs.theta(r), s, names(s), nS, ...
                        mG.GNoNRecovery, mG.GIndvRecovery, mG.SNoNRecovery, mG.SIndvRecovery, ...
                        mG.GNoNFailure, mG.GIndvFailure, mG.SNoNFailure, mG.SIndvFailure, ...
                        mG.lambdaRecovery, mG.lambdaFailure, ...
                        mG.GRecoveryDiffNoNMinusIndv, mG.GFailureDiffNoNMinusIndv, ...
                        mG.SRecoveryDiffNoNMinusIndv, mG.SFailureDiffNoNMinusIndv};
                end
            end
            % The two tables with run D's columns, text as strings, and the
            % changes against the baseline run
            rankShiftTbl = cell2table(rankRows, 'VariableNames', {'runID','deterrence','theta','systemIndex','systemName','nSystemNodes','topK', ...
                'rhoNoN_vsBaseline','tauNoN_vsBaseline','rhoIndv_vsBaseline','tauIndv_vsBaseline', ...
                'rhoIndvNoN_withinRun','tauIndvNoN_withinRun','topKOverlapNoN_vsBaseline', ...
                'topKJaccardNoN_vsBaseline','topKOverlapIndv_vsBaseline','topKJaccardIndv_vsBaseline', ...
                'topKOverlapIndvNoN_withinRun','topKJaccardIndvNoN_withinRun','meanAbsTopKRankShift', ...
                'meanSignedI2CShiftTopK','meanSignedC2IShiftTopK','meanAbsAllRankShift'});
            resilienceTbl = cell2table(resRows, 'VariableNames', {'runID','deterrence','theta','systemIndex','systemName','nSystemNodes', ...
                'GNoNRecovery','GIndvRecovery','SNoNRecovery','SIndvRecovery', ...
                'GNoNFailure','GIndvFailure','SNoNFailure','SIndvFailure', ...
                'lambdaRecovery','lambdaFailure','GRecoveryDiffNoNMinusIndv','GFailureDiffNoNMinusIndv', ...
                'SRecoveryDiffNoNMinusIndv','SFailureDiffNoNMinusIndv'});
            for v = ["deterrence", "systemName"]
                rankShiftTbl.(v) = string(rankShiftTbl.(v));
                resilienceTbl.(v) = string(resilienceTbl.(v));
            end
            rankShiftTbl = grs_addBaselineDeltas(rankShiftTbl, baselineRunID, ...
                {'rhoIndvNoN_withinRun','topKOverlapIndvNoN_withinRun','meanAbsTopKRankShift'});
            resilienceTbl = grs_addBaselineDeltas(resilienceTbl, baselineRunID, ...
                {'GNoNRecovery','GIndvRecovery','GNoNFailure','GIndvFailure','lambdaRecovery'});
            % runSummaryExt: the sweep table of the corridor OD, aggregated
            % with the two tables
            gm = gravitySweepTable(testGravityRegression.sweepRuns(runs, "corridor"));
            gm.Properties.UserData = [];
            O = struct("rankShiftTbl", rankShiftTbl, "resilienceTbl", resilienceTbl, ...
                "runSummaryExt", grs_aggregateRunSummary(gm, rankShiftTbl, resilienceTbl, baselineRunID));
        end

        function e = byStep(step, eff)
            %BYSTEP  The values of one curve of curveTbl in the order of its steps.
            %   step and eff are the step and efficiency columns of the
            %   curve's rows.
            [~, o] = sort(step);
            e = eff(o);
        end

        function tableTier2(tc, A, B, what)
            %TABLETIER2  Two tables: the same columns and rows; numbers under
            %   tier 2, every other column (text, logical) equal.
            %   A is the runs' table, B run D's, what the label of the
            %   diagnostics.
            va = string(A.Properties.VariableNames);
            vb = string(B.Properties.VariableNames);
            tc.verifyEqual(va, vb, what + ": columns differ.");
            tc.verifyEqual(height(A), height(B), what + ": numbers of rows differ.");
            if height(A) ~= height(B)
                return
            end
            for v = intersect(va, vb, "stable")
                a = A.(v);
                b = B.(v);
                if isnumeric(a) && isnumeric(b)
                    testGravityRegression.tier2(tc, a, b, what + "." + v);
                else
                    tc.verifyEqual(string(a), string(b), what + "." + v);
                end
            end
        end

        function tier2(tc, a, b, what)
            %TIER2  |a - b| <= 1e-12 * max(|a|, |b|, s), s = max |b|; equal
            %   infinities and NaN positions count as equal
            %   (testRepresentationEquivalence.tier2).
            %   a is the runs' value, b run D's (the reference), what the
            %   label of the diagnostics.
            tc.verifyEqual(size(a), size(b), what + ": sizes differ.");
            if ~isequal(size(a), size(b))
                return
            end
            a = double(full(a));
            b = double(full(b));
            s = max(abs(b(isfinite(b))), [], "all");
            if isempty(s), s = 0; end
            bound = 1e-12 * max(max(abs(a), abs(b)), s);
            ok = abs(a - b) <= bound | a == b | (isnan(a) & isnan(b));
            d = abs(a - b);
            d(ok) = 0;
            tc.verifyTrue(all(ok, "all"), sprintf("%s: %d of %d values outside the tier 2 bound (largest difference %.3g)", ...
                what, nnz(~ok), numel(ok), max(d, [], "all")));
        end

        function h = manifestSha(store, rel)
            %MANIFESTSHA  SHA-256 of a file of the store in manifests/SHA256SUMS.txt.
            %   rel is the file's path in the store with / separators, as the
            %   manifest lists it after ./; h is its hash as listed, and a
            %   file not listed exactly once is an error.
            L = readlines(fullfile(store, "manifests", "SHA256SUMS.txt"));
            hit = L(endsWith(strtrim(L), "./" + rel));
            assert(isscalar(hit), "manifestSha: %s is listed %d times.", rel, numel(hit));
            h = extractBefore(strtrim(hit), " ");
        end

        function extractLocal(src, names, prefix, folder)
            %EXTRACTLOCAL  Local functions of a file, each written to a file of
            %   its own as <prefix><name>.m, with the calls among them renamed
            %   (testExperimentRunner.extractLocal).
            %   src is the file, names the functions, prefix their prefix
            %   (grs_) and folder the destination; a function found zero or
            %   several times is an error.
            L = readlines(src);
            starts = find(startsWith(L, "function "));
            for nm = names
                i = starts(contains(L(starts), " " + nm + "("));
                assert(isscalar(i), "extractLocal: no single function %s in %s", nm, src);
                j = starts(find(starts > i, 1));
                if isempty(j)
                    j = numel(L) + 1;
                end
                t = L(i:j - 1);
                for nm2 = names
                    t = regexprep(t, "(?<![\w.])" + nm2 + "\(", prefix + nm2 + "(");
                end
                writelines(t, fullfile(folder, prefix + nm + ".m"));
            end
        end
    end
end
