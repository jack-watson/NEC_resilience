classdef (TestTags = {'Regression'}) testRev1Regression < matlab.unittest.TestCase
%TESTREV1REGRESSION  Tier 1 regression of the NEC pipeline against Rev1 (tracker rows 18-22).
%
%   results = runtests("tests/testRev1Regression.m");
%   table(results)
%
%   Runs runPipeline(necConfig("rev1", "performance", ["efficiency" "gcc"]))
%   once and compares its results bit for bit (isequaln, which also
%   compares NaN positions; decision D32, tier 1) with the workspaces of
%   runs A, B and C of the Rev1 reference (tracker row 16): bosWashMain.m
%   of commit ba8caa6 run on the graph of 21 June 2026, with network
%   efficiency and full lists (A), the giant component and full lists (B)
%   and network efficiency and top-10 lists (C), each in a fresh MATLAB
%   session with the default 12 computational threads. The targets are
%   those of rows 18, 20 and 21 in the Rev2 Code Blueprint:
%     trip demand        gmT; pS(k).ODMatrix.indv
%     connected metrics  params.<metric>.NoN; pS(k).<metric>.NoN
%     isolated metrics   pS(k).<metric>.indv and pS(k).<metric>.ratio
%     station orders     the descending sorts of bosWashMain.m Section 7
%     stress-test curves E_arr_<metric> of runs A and B (Section 7)
%     scores             FRmatAll and lambda_r (rR<metric>) of A and B (Section 8)
%     comparisons        the arrays and tables of Sections 9-11 and of the
%                        supplementary displacement plots, of A and B
%     rank shifts        dChg_arr_<metric> of A (full lists) and C (top 10),
%                        from the position table of topkDiagnostics.m, and
%                        the Fig. 3a arrays of Section 13 (A)
%     top-k              the Rev1 values of the text (RWBC, k = 10), and the
%                        station orders of the top-k tables against R.orders
%   and the corridor graph and layer subgraphs, with the solver, RWBC and
%   DomiRank diagnostics. Two kinds of values are not held to tier 1:
%   aggregateBySystem.m's mean shifts by position behind Fig. 3a, checked
%   within 1e-12 (tier 2); and values that Rev1 printed or quoted without
%   storing them, checked at the decimals shown: the benefit-cost ratios
%   that Section 9 printed (the logs of runs A and B), the values its
%   comments quote for the text (mean RWBC scores by lens, the largest
%   corridor gains, the gains of each scale's best metric, and the scale
%   means of the displacement arrays) and the top-k values of the text.
%   The tables and figures are checked by testOutputs.m.
%
%   The reference store is the folder named by the environment variable
%   NEC_REV1_REFERENCE, or else NEC_rev1_reference beside the repository
%   (Desktop\MATLAB scripts\NEC_rev1_reference). The workspaces of runs A,
%   B and C are first checked against the store's manifests/SHA256SUMS.txt.
%   Without the store the tests are skipped (assumption failures). If the
%   environment variable NEC_REGRESSION_RUN names a run saved by
%   saveRun.m with the rev1 preset and both performance measures, that run
%   is tested instead of a new one. Every test needs the store, so the
%   class is tagged Regression (tracker row 40).
%
%   About 35 minutes, nearly all of it in runPipeline: the stress tests
%   (about 25 minutes, both measures in one pass), and the trip demand
%   (the gravity model's 30,000 iterations) and the station metrics (RWBC,
%   the 1,659 station removals of the efficiency loss, DomiRank), a few
%   minutes each. Under half a minute with NEC_REGRESSION_RUN. Run it in a
%   fresh MATLAB session: bit-for-bit agreement holds for one MATLAB
%   release and thread count (MATLAB's sum is multithreaded), here R2025a
%   with 12.
%
% See also RUNPIPELINE, NECCONFIG, COMPARELENSES, RANKSHIFTARRAYS, TESTOUTPUTS.

    properties (SetAccess = private)
        Root      % repository root
        R         % run state of the rev1 preset, both performance measures
        Ref       % variables of run A's workspace (efficiency)
        RefB      % variables of run B's workspace (giant component)
        RefC      % rank shifts of run C's workspace (top-10 lists)
        Names     % necNames()
    end

    methods (TestClassSetup)
        function runOnce(tc)
            % The repository's code folders on the path while the tests run
            import matlab.unittest.fixtures.PathFixture
            tc.Root = string(fileparts(fileparts(mfilename("fullpath"))));
            tc.applyFixture(PathFixture(tc.Root));
            [~, folders] = necPaths(Add=false);
            tc.applyFixture(PathFixture(folders));
            tc.Names = necNames();

            % The variables of runs A, B and C from the Rev1 reference store,
            % each workspace first checked against the store's SHA-256 manifest
            store = string(getenv("NEC_REV1_REFERENCE"));
            if store == ""
                store = fullfile(fileparts(tc.Root), "NEC_rev1_reference");
            end
            wsFile = fullfile(store, "runs", "A_efficiency", "rev1ref_workspace.mat");
            tc.assumeTrue(isfile(wsFile), "Rev1 reference store not found: " + store);
            expected = testRev1Regression.manifestSha(store, "runs/A_efficiency/rev1ref_workspace.mat");
            tc.fatalAssertEqual(fileSha256(wsFile), expected, ...
                "Run A's workspace does not match the store's SHA-256 manifest.");
            vars = ["gmT", "gmInfo", "info", "params", "pS", "G", "S", "converged", "domirankInfo"];
            stage = [testRev1Regression.curveVars(tc.Names), "FRmatAll", ...
                testRev1Regression.comparisonVars()];
            shifts = "dChg_arr_" + tc.Names.metrics.short.';
            fig3a = testRev1Regression.fig3aVars();
            tc.Ref = load(wsFile, vars{:}, stage{:}, shifts{:}, fig3a{:});
            wsFileB = fullfile(store, "runs", "B_gcc", "rev1ref_workspace.mat");
            tc.fatalAssertEqual(fileSha256(wsFileB), ...
                testRev1Regression.manifestSha(store, "runs/B_gcc/rev1ref_workspace.mat"), ...
                "Run B's workspace does not match the store's SHA-256 manifest.");
            tc.RefB = load(wsFileB, stage{:});
            wsFileC = fullfile(store, "runs", "C_top10", "rev1ref_workspace.mat");
            tc.fatalAssertEqual(fileSha256(wsFileC), ...
                testRev1Regression.manifestSha(store, "runs/C_top10/rev1ref_workspace.mat"), ...
                "Run C's workspace does not match the store's SHA-256 manifest.");
            tc.RefC = load(wsFileC, shifts{:}, "tK", "tKallTF");
            tc.fatalAssertEqual([tc.RefC.tK, tc.RefC.tKallTF], [10, false], "Run C ran top-10 lists.");

            % The run state tested: a new run of the rev1 preset with both
            % measures, or the saved run that NEC_REGRESSION_RUN names
            runDir = string(getenv("NEC_REGRESSION_RUN"));
            if runDir == ""
                tc.R = runPipeline(necConfig("rev1", "performance", ["efficiency", "gcc"]));
            else
                tc.R = loadRun(runDir);
            end
            tc.fatalAssertEqual(tc.R.cfg.preset, "rev1", "The run tested must use the rev1 preset.");
            tc.fatalAssertEqual(string(tc.R.cfg.performance), ["efficiency", "gcc"], ...
                "The run tested must hold both performance measures.");
            [~, f, e] = fileparts(tc.R.net.file);
            tc.fatalAssertEqual(f + e, "BosWash_graph_21Jun2026.mat", "The rev1 preset reads the Rev1 graph.");
            tc.log(1, sprintf("MATLAB %s, %d computational threads", version, maxNumCompThreads));
        end
    end

    methods (Test)
        function corridorTrips(tc)
            % The corridor OD matrix of the gravity model against gmT
            tc.verifyTrue(isequaln(tc.R.od.corridor.T, tc.Ref.gmT), ...
                "Corridor OD matrix differs from gmT.");
        end

        function corridorSolverState(tc)
            % gravityMdl.m's diagnostics: iterations, convergence flag and the
            % balancing errors (30,000 iterations, not converged, on the Rev1
            % graph), in the fields that both structs have.
            a = tc.R.od.corridor.info;
            b = tc.Ref.gmInfo;
            for f = intersect(string(fieldnames(a)), string(fieldnames(b))).'
                tc.verifyTrue(isequaln(a.(f), b.(f)), "gmInfo." + f + " differs.");
            end
        end

        function layerTrips(tc)
            % Each layer's OD matrix against pS(k).ODMatrix.indv
            for k = 1:numel(tc.R.od.layer)
                tc.verifyTrue(isequaln(tc.R.od.layer(k).T, tc.Ref.pS(k).ODMatrix.indv), ...
                    sprintf("Layer %d OD matrix differs from pS(%d).ODMatrix.indv.", k, k));
            end
        end

        function connectedMetrics(tc)
            % The six metrics of the connected lens on G against params
            M = tc.Names.metrics;
            for j = 1:height(M)
                tc.verifyTrue(isequaln(tc.R.metrics.connected.(M.name(j)), ...
                    tc.Ref.params.(M.rev1Field(j)).NoN), ...
                    "Connected " + M.name(j) + " differs from params." + M.rev1Field(j) + ".NoN.");
            end
        end

        function connectedMetricsInLayers(tc)
            % The connected-lens values of each layer's stations against pS(k)
            M = tc.Names.metrics;
            for k = 1:numel(tc.R.metrics.connectedInLayer)
                for j = 1:height(M)
                    tc.verifyTrue(isequaln(tc.R.metrics.connectedInLayer(k).(M.name(j)), ...
                        tc.Ref.pS(k).(M.rev1Field(j)).NoN), ...
                        sprintf("Layer %d: connected %s differs from pS(%d).%s.NoN.", ...
                        k, M.name(j), k, M.rev1Field(j)));
                end
            end
        end

        function isolatedMetrics(tc)
            % The metrics of each layer on its own (isolated lens) against pS(k)
            M = tc.Names.metrics;
            for k = 1:numel(tc.R.metrics.isolated)
                for j = 1:height(M)
                    tc.verifyTrue(isequaln(tc.R.metrics.isolated(k).(M.name(j)), ...
                        tc.Ref.pS(k).(M.rev1Field(j)).indv), ...
                        sprintf("Layer %d: isolated %s differs from pS(%d).%s.indv.", ...
                        k, M.name(j), k, M.rev1Field(j)));
                end
            end
        end

        function isolatedToConnectedRatios(tc)
            % The isolated-to-connected ratios of Section 6 against pS(k)
            M = tc.Names.metrics;
            for k = 1:numel(tc.R.metrics.ratio)
                for j = 1:height(M)
                    tc.verifyTrue(isequaln(tc.R.metrics.ratio(k).(M.name(j)), ...
                        tc.Ref.pS(k).(M.rev1Field(j)).ratio), ...
                        sprintf("Layer %d: %s ratio differs from pS(%d).%s.ratio.", ...
                        k, M.name(j), k, M.rev1Field(j)));
                end
            end
        end

        function stationOrders(tc)
            % The orders of bosWashMain.m Section 7: sort(pS(i).<metric>.NoN or
            % .indv, "descend"), from run A's stored values.
            M = tc.Names.metrics;
            for k = 1:numel(tc.R.metrics.isolated)
                for j = 1:height(M)
                    o = tc.R.orders.(M.name(j));
                    [~, con] = sort(tc.Ref.pS(k).(M.rev1Field(j)).NoN, "descend");
                    [~, iso] = sort(tc.Ref.pS(k).(M.rev1Field(j)).indv, "descend");
                    tc.verifyEqual(o.connected{k}, con, ...
                        sprintf("Layer %d: connected order of %s differs.", k, M.name(j)));
                    tc.verifyEqual(o.isolated{k}, iso, ...
                        sprintf("Layer %d: isolated order of %s differs.", k, M.name(j)));
                end
            end
        end

        function metricDiagnostics(tc)
            % RWBC and DomiRank diagnostics of the corridor (Section 3-4's info,
            % converged and domirankInfo).
            tc.verifyTrue(isequaln(tc.R.metrics.info.rwbc, tc.Ref.info), "RWBC info differs.");
            tc.verifyTrue(isequaln(tc.R.metrics.info.domirank.converged, tc.Ref.converged), ...
                "DomiRank convergence flag differs.");
            tc.verifyTrue(isequaln(tc.R.metrics.info.domirank.info, tc.Ref.domirankInfo), ...
                "DomiRank info differs.");
        end

        function stressTestCurves(tc)
            % E_arr_<metric> of Section 7: run A for efficiency, run B for the
            % giant component (tracker row 20).
            M = tc.Names.metrics;
            for j = 1:height(M)
                v = "E_arr_" + M.short(j);
                tc.verifyTrue(isequaln(tc.R.curves.efficiency.(M.name(j)), tc.Ref.(v)), ...
                    "Efficiency curves of " + M.name(j) + " differ from run A's " + v + ".");
                tc.verifyTrue(isequaln(tc.R.curves.gcc.(M.name(j)), tc.RefB.(v)), ...
                    "Giant-component curves of " + M.name(j) + " differ from run B's " + v + ".");
            end
        end

        function resilienceScoreArrays(tc)
            % FRmatAll and lambda_r of Section 8 (tracker row 20).
            M = tc.Names.metrics;
            tc.verifyTrue(isequaln(tc.R.scores.efficiency.FR, tc.Ref.FRmatAll), "FRmatAll differs from run A.");
            tc.verifyTrue(isequaln(tc.R.scores.gcc.FR, tc.RefB.FRmatAll), "FRmatAll differs from run B.");
            for j = 1:height(M)
                v = "rR" + M.short(j);
                tc.verifyTrue(isequaln(tc.R.scores.efficiency.lambdaR(:, j), tc.Ref.(v)), v + " differs from run A.");
                tc.verifyTrue(isequaln(tc.R.scores.gcc.lambdaR(:, j), tc.RefB.(v)), v + " differs from run B.");
            end
        end

        function lensComparisons(tc)
            % The arrays and tables of Sections 9-11 and of the supplementary
            % displacement plots, under their Rev1 names (tracker row 20).
            for v = testRev1Regression.comparisonVars()
                tc.verifyEqual(testRev1Regression.differences(tc.R.compare.efficiency.(v), tc.Ref.(v), v), ...
                    strings(0, 1), v + " differs from run A.");
                tc.verifyEqual(testRev1Regression.differences(tc.R.compare.gcc.(v), tc.RefB.(v), v), ...
                    strings(0, 1), v + " differs from run B.");
            end
        end

        function quotedPaperNumbers(tc)
            % Values that bosWashMain.m's comments quote for the text, at their
            % four decimals. Scale means of the displacement arrays ("Calculate
            % final metrics in paper"): rows G recovery, G failure, S recovery,
            % S failure; columns regional, urban, intercity.
            quoted.efficiency = [19.9194 19.4516 10.9666; 68.8383 159.6382 8.6906; ...
                -11.4772 -12.5477 -3.3204; -1.5615 -3.3374 -1.9669];
            quoted.gcc = [14.3658 18.7434 8.7848; 117.2854 324.3121 13.4839; ...
                -11.1693 -12.3957 -0.8994; -4.3386 -5.8935 -0.8320];
            for m = ["efficiency", "gcc"]
                tc.verifyEqual(round(tc.R.compare.(m).pctChgScaleMean{:, :}, 4), quoted.(m), ...
                    "AbsTol", 1e-9, "Quoted scale means differ (" + m + ").");
            end
            % Mean RWBC scores by lens (Section 10; avgRes rows: failure D_f,
            % recovery rho_r), and the largest corridor gains over all metrics
            % (G_maxPctInc: failure, recovery). The comment's 846.9697 for the
            % failure gain is a typo for 845.9697 (the text says
            % "approximately 846%").
            quotedRes.efficiency = [0.3023 0.9202; 0.2237 0.7717; 0.7915 0.3278; 0.7918 0.3921];
            quotedRes.gcc = [0.2386 0.9494; 0.1750 0.8231; 0.7874 0.3951; 0.7849 0.4805];
            for m = ["efficiency", "gcc"]
                a = tc.R.compare.(m).avgRes;
                tc.verifyEqual(round([a.GC.'; a.GI.'; a.SC.'; a.SI.'], 4), quotedRes.(m), ...
                    "AbsTol", 1e-12, "Quoted mean RWBC scores differ (" + m + ").");
            end
            a = tc.R.compare.efficiency.avgRes;
            tc.verifyEqual(round(a.G_maxPctInc.', 4), [845.9697 74.0547], "AbsTol", 1e-9);
            % Corridor gain of each scale's best connected metric (Section 9):
            % urban, regional, intercity.
            c = tc.R.compare.efficiency;
            tc.verifyEqual(round(c.pctIncrGrec_scaleAvg, 4), [15.1398 21.4498 12.1401], "AbsTol", 1e-9);
            tc.verifyEqual(round(c.pctIncrGfail_scaleAvg, 4), [132.2046 40.7541 22.8085], "AbsTol", 1e-9);
        end

        function printedBenefitCostRatios(tc)
            % Values that bosWashMain.m Section 9 printed without storing them
            % (benefit-cost ratios, comment 6), against the logs of runs A and B
            % at the four decimals printed: |largest corridor gain / the
            % corresponding local change| by layer, and the urban BCRs of
            % betweenness and RWBC.
            printed.efficiency = {[0.5126 2.1972 0.3170 0.2438 1.1462 4.2762 2.4022 0.1186 ...
                1.9869 1.2069 1.6055 1.6644 1.2211 256.3379 0.2212].', -1.5346, -1.9042};
            printed.gcc = {[0.4713 0.4283 0.2012 0.3375 0.4392 2.8909 2.2693 0.0285 ...
                0.4430 0.5202 1.8171 1.1541 1.5957 0.7450 0.1729].', -1.0759, -1.4649};
            for m = ["efficiency", "gcc"]
                c = tc.R.compare.(m);
                got = {c.maxIncToDecRec, c.bcrUrbanBetweenness, c.bcrUrbanRWBC};
                for i = 1:3
                    tc.verifyEqual(round(got{i}, 4), printed.(m){i}, "AbsTol", 1e-12, ...
                        sprintf("Printed benefit-cost value %d differs (%s).", i, m));
                end
            end
        end

        function rankShiftsFullLists(tc)
            % dChg_arr_<metric> of Section 7 with full lists (run A; tracker
            % row 21): {k,1} C->I, {k,2} I->C, from the position table P.
            M = tc.Names.metrics;
            for j = 1:height(M)
                v = "dChg_arr_" + M.short(j);
                tc.verifyTrue(isequal(tc.R.compare.topk.shift.(M.short(j)), tc.Ref.(v)), ...
                    v + " differs from run A's.");
            end
        end

        function rankShiftsTopTen(tc)
            % dChg_arr_<metric> with Rev1's top-10 lists (run C): the stations
            % in the top 10 of either lens (alluvTopk.m), from the same P.
            M = tc.Names.metrics;
            for j = 1:height(M)
                v = "dChg_arr_" + M.short(j);
                tc.verifyTrue(isequal(rankShiftArrays(tc.R.compare.topk.P, M.abbrev(j), 10), tc.RefC.(v)), ...
                    v + " differs from run C's.");
            end
        end

        function figure3aArrays(tc)
            % The arrays of Section 13 (Fig. 3a; RWBC, top 10).
            for v = testRev1Regression.fig3aVars()
                tc.verifyTrue(isequaln(tc.R.compare.topk.fig3a.(v), tc.Ref.(v)), v + " differs from run A's.");
            end
            % aggregateBySystem's means of P agree to rounding (tier 2, D32).
            A = tc.R.compare.topk.byScale.P;
            dirs = ["I2C", "C2I"];
            groups = ["All", "Urban", "Regional"];
            refs = {tc.Ref.dChgAvgNorm, tc.Ref.dChgAvgUrbNorm, tc.Ref.dChgAvgRegNorm};
            for g = 1:3
                for c = 1:2
                    q = A.metric == "RWBC" & A.direction == dirs(c) & A.scaleGroup == groups(g) ...
                        & A.variable == "shiftNorm";
                    a = sortrows(A(q, :), "position");
                    tc.verifyEqual(a.meanUnweighted, refs{g}(:, c), "AbsTol", 1e-12, ...
                        "Mean shift by position, " + groups(g) + ", " + dirs(c));
                end
            end
        end

        function topkTextValues(tc)
            % The Rev1 values of the text (RWBC, k = 10): overlap 46.7%, kappa
            % 0.276, shifts -14.1% and -23.4% of N, Spearman 0.505.
            T = tc.R.compare.topk.T;
            F = tc.R.compare.topk.F;
            q = T.metric == "RWBC" & T.listType == "fixed" & T.k == 10;
            tc.verifyEqual(nnz(q), 15);
            tc.verifyEqual(mean(T.overlap(q)), 7/15, "AbsTol", 1e-12);
            tc.verifyEqual(mean(T.kappa(q)), 0.2763, "AbsTol", 5e-5);
            tc.verifyEqual(mean(T.shiftI2C(q)), -0.1413, "AbsTol", 5e-5);
            tc.verifyEqual(mean(T.shiftC2I(q)), -0.2335, "AbsTol", 5e-5);
            tc.verifyEqual(mean(F.spearman(F.metric == "RWBC")), 0.5050, "AbsTol", 5e-5);
            tc.verifyEqual(tc.R.compare.topk.reported.T(1), "overlap", ...
                "The rev1 preset (ties in node order) reports the positional statistics.");
        end

        function topkOrdersAreTheStationOrders(tc)
            % One ranking: the orders of the top-k tables are rankStations.m's
            % (the orders of the stress tests).
            P = tc.R.compare.topk.P;
            M = tc.Names.metrics;
            dirs = ["I2C", "C2I"];
            lens = ["isolated", "connected"];
            for j = 1:height(M)
                for k = 1:numel(tc.R.net.S)
                    for c = 1:2
                        q = P.metric == M.abbrev(j) & P.systemIndex == k & P.direction == dirs(c);
                        tc.verifyEqual(P.stationIndex(q), tc.R.orders.(M.name(j)).(lens(c)){k}(:), ...
                            sprintf("%s, layer %d, %s order", M.name(j), k, lens(c)));
                    end
                end
            end
        end

        function networkAsRev1(tc)
            % The corridor graph and the layer subgraphs as run A held them:
            % links identical, and stations identical in every node variable
            % but those Rev1 set later (rwbc, which the graph file also
            % stores and Section 3 overwrote; in the layers also the six
            % ratios of Section 6), which connectedMetrics and
            % isolatedToConnectedRatios check. The layers of loadNetwork.m
            % also carry pairIndex and scaleSysPair, which splitByScaleSys.m
            % adds when asked for its third output.
            G = tc.R.net.G;
            Gref = tc.Ref.G;
            tc.verifyEqual(testRev1Regression.differences(G.Edges, Gref.Edges, "G.Edges"), strings(0, 1));
            v = setdiff(string(Gref.Nodes.Properties.VariableNames), "rwbc", "stable");
            tc.verifyEqual(setdiff(string(G.Nodes.Properties.VariableNames), v), "rwbc");
            tc.verifyEqual(testRev1Regression.differences(G.Nodes(:, v), Gref.Nodes(:, v), "G.Nodes"), strings(0, 1));
            later = ["rwbc", "btw_ratio", "rwbtw_ratio", "deg_ratio", "cls_ratio", "eff_ratio", "dom_ratio"];
            for k = 1:numel(tc.R.net.S)
                Sk = tc.R.net.S{k};
                Sref = tc.Ref.S{k};
                p = "S{" + k + "}";
                tc.verifyEqual(testRev1Regression.differences(Sk.Edges, Sref.Edges, p + ".Edges"), strings(0, 1));
                v = setdiff(string(Sref.Nodes.Properties.VariableNames), later, "stable");
                tc.verifyEqual(setdiff(string(Sk.Nodes.Properties.VariableNames), v), ...
                    ["pairIndex", "rwbc", "scaleSysPair"], p + ": node variables");
                tc.verifyEqual(testRev1Regression.differences(Sk.Nodes(:, v), Sref.Nodes(:, v), p + ".Nodes"), ...
                    strings(0, 1));
            end
        end
    end

    methods (Static)
        function v = fig3aVars()
            %FIG3AVARS  Rev1 names of the arrays of Section 13 (Fig. 3a).
            %   v = FIG3AVARS() is a 1-by-9 string row.
            v = ["dChgTop10", "dChgTop10norm", "dChgAvg", "dChgAvgUrb", "dChgAvgReg", ...
                "dChgAvgNorm", "dChgAvgUrbNorm", "dChgAvgRegNorm", "dChgAvgAll"];
        end

        function v = curveVars(names)
            %CURVEVARS  Rev1 names of the stress-test curves and lambda_r.
            %   v = CURVEVARS(names) is a string row: E_arr_<metric>, then
            %   rR<metric>, for the metrics of names = necNames().
            v = ["E_arr_" + names.metrics.short.', "rR" + names.metrics.short.'];
        end

        function v = comparisonVars()
            %COMPARISONVARS  Rev1 names of the arrays and tables of Sections
            %   9-11 and of the supplementary displacement plots that
            %   compareLenses.m returns.
            %   v = COMPARISONVARS() is a string row of these names.
            v = ["FRmat_rGpGrec", "FRmat_rGpLrec", "FRmat_rGpGfail", "FRmat_rGpLfail", ...
                "FRmat_rLpGrec", "FRmat_rLpLrec", "FRmat_rLpGfail", "FRmat_rLpLfail", ...
                "maxv_rGpGrec", "maxi_rGpGrec", "maxv_rGpLrec", "maxi_rGpLrec", ...
                "maxv_rGpGfail", "maxi_rGpGfail", "maxv_rGpLfail", "maxi_rGpLfail", ...
                "maxv_rLpGrec", "maxi_rLpGrec", "maxv_rLpLrec", "maxi_rLpLrec", ...
                "maxv_rLpGfail", "maxi_rLpGfail", "maxv_rLpLfail", "maxi_rLpLfail", ...
                "pctIncrGrec_all", "pctIncrGfail_all", "pctDecrLrec_all", "pctDecrLfail_all", ...
                "pctIncrGrec", "pctIncrGrec_scaleAvg", "pctIncrGfail", "pctIncrGfail_scaleAvg", ...
                "incGr_decLr_rec", "incGr_decLr_fail", "avgByMetricRec", "avgByMetricFail", ...
                "maxPctIncGrec", "miPctIncGrec", "maxPctIncGfail", "miPctIncGfail", ...
                "avgRes", "Tb", "oSrecv", "oSreci", "oSfailv", "oSfaili", ...
                "T_rGpGrec", "T_rLpGrec", "T_rGpGfail", "T_rLpGfail", ...
                "T_rGpLfail", "T_rLpLfail", "T_rLpLrec", "T_rGpLrec", ...
                "nNodesS", "GsRatiorwbc", "SsRatiorwbc", "GsRatiobc", "SsRatiobc", ...
                "GsRatiocc", "SsRatiocc", "GsRatiodc", "SsRatiodc", "GsRatioed", "SsRatioed", ...
                "GsRatiodmrk", "SsRatiodmrk", "AaAb_rwbc", "AaAb_bc", "AaAb_cc", "AaAb_dc", ...
                "AaAb_ed", "AaAb_dmrk", "AaAb_all", "miAaAb", "GMaxStrats", "AaBb_max", ...
                "AaAb_max_reg", "AaAb_max_urb", "AaAb_rwbc_reg", "AaAb_rwbc_urb", ...
                "AaAb_dmrk_urb", "AaAb_dmrk_reg", "rhor_rwbc", "rhor_bc", "rhor_dc", ...
                "rhor_cc", "rhor_ed", "rhor_dmrk", "rhor_all", "miRhor", "rhorGs_max", ...
                "rhorSs_max", "pctChg_GRec", "pctChg_GFail", "pctChg_SRec", "pctChg_SFail"];
        end

        function h = manifestSha(store, relPath)
            %MANIFESTSHA  SHA-256 of relPath in the store's manifests/SHA256SUMS.txt.
            %   h = MANIFESTSHA(store, relPath) is the lower-case hash listed
            %   for relPath, e.g. "runs/A_efficiency/rev1ref_workspace.mat",
            %   matched at the end of the listed paths (either separator);
            %   error testRev1Regression:manifest unless listed exactly once.
            lines = readlines(fullfile(store, "manifests", "SHA256SUMS.txt"));
            lines = lines(strlength(lines) > 0);
            hashes = extractBefore(lines, "  ");
            paths = replace(extractAfter(lines, "  "), "\", "/");
            hit = endsWith(paths, "/" + relPath) | paths == relPath;
            assert(nnz(hit) == 1, "testRev1Regression:manifest", ...
                "%s is listed %d times in the manifest.", relPath, nnz(hit));
            h = lower(hashes(hit));
        end

        function d = differences(a, b, p)
            %DIFFERENCES  Paths at which a and b differ, compared leaf by leaf:
            %   function handles by their text, graphs by their Nodes and
            %   Edges, tables by variable (names and heights first), structs
            %   by field name (in any order), cells by element, and any other
            %   value (numbers, logicals, text) by its class and isequaln.
            %   d = DIFFERENCES(a, b, p) is a string column of the paths,
            %   from the root path p, at which a and b differ; empty if none.
            d = strings(0, 1);
            if isa(a, "function_handle") && isa(b, "function_handle")
                if ~strcmp(func2str(a), func2str(b)), d = p; end
            elseif (isa(a, "graph") && isa(b, "graph")) || (isa(a, "digraph") && isa(b, "digraph"))
                d = [testRev1Regression.differences(a.Nodes, b.Nodes, p + ".Nodes")
                     testRev1Regression.differences(a.Edges, b.Edges, p + ".Edges")];
            elseif istable(a) && istable(b)
                va = string(a.Properties.VariableNames);
                vb = string(b.Properties.VariableNames);
                if ~isequal(va, vb) || height(a) ~= height(b)
                    d = p + " (variables or height)";
                    return
                end
                for v = va
                    d = [d; testRev1Regression.differences(a.(v), b.(v), p + "." + v)]; %#ok<AGROW>
                end
            elseif isstruct(a) && isstruct(b)
                fa = string(fieldnames(a));
                fb = string(fieldnames(b));
                if ~isequal(size(a), size(b)) || ~isempty(setxor(fa, fb))
                    d = p + " (size or fields)";
                    return
                end
                for i = 1:numel(a)
                    q = p;
                    if numel(a) > 1, q = p + "(" + i + ")"; end
                    for f = fa.'
                        d = [d; testRev1Regression.differences(a(i).(f), b(i).(f), q + "." + f)]; %#ok<AGROW>
                    end
                end
            elseif iscell(a) && iscell(b)
                if ~isequal(size(a), size(b))
                    d = p + " (size)";
                    return
                end
                for i = 1:numel(a)
                    d = [d; testRev1Regression.differences(a{i}, b{i}, p + "{" + i + "}")]; %#ok<AGROW>
                end
            elseif ~strcmp(class(a), class(b)) || ~isequaln(a, b)
                d = p;
            end
        end
    end
end
