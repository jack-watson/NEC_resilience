classdef testExperimentRunner < matlab.unittest.TestCase
%TESTEXPERIMENTRUNNER  The experiment runner of tracker row 35: its table, the gravity forms, task stores, metric subsets.
%
%   results = runtests("tests/testExperimentRunner.m");
%   table(results)
%
%   Checks the pieces that tracker row 35 added for NEC_runExperiments.m:
%     experimentTable    config/experiments.csv: 61 configurations in the
%                        sets rev2 (35), rev1gravity (22) and check (4), and
%                        the settings they build; the table's errors
%     gravityOD          against the Rev1 sweep's own deterrence and
%                        balancing functions, extracted from
%                        tests/fixtures/gravityMdlSensitivity.m (the Rev1
%                        sweep, kept as a fixture when sensitivity/ was
%                        retired after tracker row 54, D48) and run beside
%                        it: trips, iterations and beta bit for bit, both
%                        forms, theta 0.5, 1.5 and 3; a fixed scale d0; the
%                        unconstrained model
%     gravitySweepTable  the whole sweep (gravityMdlSensitivity.m) on a toy
%                        graph against gravityOD + gravityDiagnostics +
%                        gravitySweepTable: the trips and the sweep's three
%                        tables bit for bit; the labels of a graph with
%                        layer lists
%     tripDemand         on the Rev1 graph with a short iteration cap: the
%                        corridor's and the layers' scale distances
%                        ("localMedian", "corridor"), the two rules for
%                        missing layer ridership, and the haversine first
%                        stage; the two medians are run D's d0
%     task store         resumption after a stop, more permutations, tasks
%                        taken from another configuration's store, another
%                        context refused or skipped (runStressTests.m)
%     metric subsets     rankStations (the same orders), runStressTests and
%                        resilienceScores (the same curves and scores) on a
%                        toy; stationMetrics, compareLenses, reportingStats,
%                        quadrantCounts and compareConfigurations on the
%                        saved rev2 run restricted to RWBC, against the
%                        same run with all six metrics (skipped without the
%                        run: setenv("NEC_REV2_RUN", runDir); default
%                        results/rev2_20261106T204838)
%     completeness       NEC_runExperiments skips a complete run only when
%                        its metric subset is the table's, and counts a
%                        manifest without one as all six (tracker row 40,
%                        D50); runs that start fail at once on a missing
%                        graph file, so no pipeline runs
%     folder errors      a set's folder that cannot be made: logged as a
%                        failed configuration, or NEC_runExperiments:folder
%                        with ContinueOnError=false (tracker row 40)
%     output folders     a run read from a folder other than the one it was
%                        saved in gets its outputs where it is now
%                        (loadRun.m, outputFolder.m; tracker row 40)
%   subsetOfTheSavedRun reads a saved run and carries the tag Regression,
%   so NEC_runTests.m runs it in the regression suite, not the unit suite.
%   About a minute. The runner's own pipeline runs are the check set of
%   the experiment table (tracker row 35, validation), and the regression
%   of the rev1gravity set against run D is testGravityRegression.m.
%
% See also NEC_RUNEXPERIMENTS, EXPERIMENTTABLE, GRAVITYOD, GRAVITYDIAGNOSTICS,
%          GRAVITYSWEEPTABLE, RUNSTRESSTESTS, TESTGRAVITYREGRESSION.

    properties (SetAccess = private)
        Root      % repository root
    end

    methods (TestClassSetup)
        function setPath(tc)
            import matlab.unittest.fixtures.PathFixture
            import matlab.unittest.fixtures.TemporaryFolderFixture
            tc.Root = string(fileparts(fileparts(mfilename("fullpath"))));
            tc.applyFixture(PathFixture(tc.Root));
            [~, folders] = necPaths(Add=false);
            tc.applyFixture(PathFixture(folders));
            % The Rev1 sweep (a fixture, not on the analysis path), and its
            % local functions, each in a file of its own (sweep_<name>)
            fixtures = fullfile(tc.Root, "tests", "fixtures");
            tc.applyFixture(PathFixture(fixtures));
            tmp = tc.applyFixture(TemporaryFolderFixture);
            testExperimentRunner.extractLocal(fullfile(fixtures, "gravityMdlSensitivity.m"), ...
                ["resolveSystemVariable", "buildDeterrence", "synthesizeGravity", ...
                "computeDiagnostics", "weightedQuantile"], "sweep_", string(tmp.Folder));
            tc.applyFixture(PathFixture(string(tmp.Folder)));
        end
    end

    methods (Test)
        % --- experimentTable ------------------------------------------------------
        function tableOfTheRepository(tc)
            E = experimentTable(fullfile(tc.Root, "config", "experiments.csv"));
            tc.verifyEqual(height(E), 61);
            tc.verifyEqual([nnz(E.set == "rev2"), nnz(E.set == "rev1gravity"), nnz(E.set == "check")], [35 22 4]);
            % The baseline is the rev2 preset with all six metrics
            b = E(E.set == "rev2" & E.id == "baseline", :);
            tc.verifyEqual(b.cfg{1}, necConfig("rev2"));
            tc.verifyEmpty(b.metricList{1});
            % The gravity sweeps: 11 values of theta per form; all six
            % metrics in the set rev2 (D78), RWBC alone in rev1gravity (D43)
            for s = ["rev2", "rev1gravity"]
                g = E(E.set == s & E.family == "gravity", :);
                tc.verifyEqual(height(g), 22);
                form = string(cellfun(@(c) c.gravity.form, g.cfg, "UniformOutput", false));
                alpha = cellfun(@(c) c.gravity.alpha, g.cfg);
                for f = ["power", "exponential"]
                    tc.verifyEqual(sort(alpha(form == f)).', 0.5:0.25:3, s + " " + f);
                end
                if s == "rev2"
                    tc.verifyTrue(all(cellfun(@isempty, g.metricList)), "The rev2 gravity runs hold all six metrics.");
                else
                    tc.verifyTrue(all(cellfun(@(m) isequal(m, "rwbc"), g.metricList)));
                end
            end
            g = E(E.set == "rev2" & E.family == "gravity", :);
            tc.verifyTrue(all(cellfun(@(r) isequal(r, "baseline"), g.reuseList)), ...
                "The rev2 gravity runs take the baseline's tasks where their context is the same.");
            % Run D as run (D44): the rev1 preset, RWBC under each model, the
            % haversine first stage and the sweep's isolated-model ridership rule
            r1 = E(E.set == "rev1gravity", :);
            for i = 1:height(r1)
                c = r1.cfg{i};
                tc.verifyEqual([c.preset, c.gravity.firstStage, c.ridership.layerMissingRule, ...
                    c.gravity.layerScale, c.ranking.ties, c.performance], ...
                    ["rev1", "haversine", "nonpositive", "localMedian", "index", "efficiency"]);
                tc.verifyTrue(c.parallel);
                tc.verifyEmpty(r1.reuseList{i});
            end
            % The checks of the runner
            ck = E(E.set == "check", :);
            tc.verifyEqual(cellfun(@(c) c.ranking.permutations, ck.cfg).', [3 3 3 100]);
            tc.verifyEqual(ck.reuseList{2}, "smoke_baseline_p3");
            tc.verifyEqual(ck.cfg{2}.domirank.adjacency, "weighted");
            tc.verifyEqual(ck.metricList{3}, "rwbc");
            tc.verifyEqual(ck.cfg{4}, necConfig("rev2"));
        end

        function tableErrors(tc)
            import matlab.unittest.fixtures.TemporaryFolderFixture
            tmp = string(tc.applyFixture(TemporaryFolderFixture).Folder);
            head = "set,id,family,rows,preset,overrides,metrics,reuse,notes";
            ok = "s,a,check,35,rev1,tau=0,all,,x";
            cases = {
                "experimentTable:metric",    "s,a,check,35,rev1,,pagerank,,x"
                "experimentTable:duplicate", [ok; ok]
                "experimentTable:reuse",     "s,a,check,35,rev1,,all,b,x"
                "experimentTable:config",    "s,a,check,35,rev1,nonsense=1,all,,x"
                "experimentTable:config",    "s,a,check,35,rev3,,all,,x"
                "experimentTable:override",  "s,a,check,35,rev1,tau,all,,x"
                "experimentTable:id",        "s,a/b,check,35,rev1,,all,,x"
                "experimentTable:set",       "s t,a,check,35,rev1,,all,,x"};
            for i = 1:size(cases, 1)
                f = fullfile(tmp, sprintf("t%d.csv", i));
                writelines([head; cases{i, 2}(:)], f);
                tc.verifyError(@() experimentTable(f), cases{i, 1}, cases{i, 2}(1));
            end
            writelines(["set,id,preset"; "s,a,rev1"], fullfile(tmp, "cols.csv"));
            tc.verifyError(@() experimentTable(fullfile(tmp, "cols.csv")), "experimentTable:columns");
            tc.verifyError(@() experimentTable(fullfile(tmp, "none.csv")), "experimentTable:noFile");
            % A valid table: numbers, logicals and text, a list of metrics, reuse
            f = fullfile(tmp, "ok.csv");
            writelines([head; "s,a,check,35,rev1,tau=2; parallel=true; gravity.form=exponential; ranking.ties=random; ranking.permutations=5,rwbc degree,,x"; ...
                "s,b,check,35,rev1,,all,a,y"; "u,a,check,35,rev2,,all,,same id in another set"], f);
            E = experimentTable(f);
            c = E.cfg{1};
            tc.verifyEqual(c.tau, 2);
            tc.verifyTrue(c.parallel);
            tc.verifyEqual(c.gravity.form, "exponential");
            tc.verifyEqual([c.ranking.ties, string(c.ranking.permutations)], ["random", "5"]);
            tc.verifyEqual(E.metricList{1}, ["rwbc", "degree"]);
            tc.verifyEqual(E.reuseList{2}, "a");
            tc.verifyEqual(E.pairs{1}(1:2), {"tau", 2});
            tc.verifyEqual(E.cfg{3}, necConfig("rev2"));
        end

        % --- gravityOD and the sweep ------------------------------------------------
        function gravityODIsTheSweepsSolver(tc)
            [~, P, D] = testExperimentRunner.toyGraph();
            n = numel(P);
            posDistMask = isfinite(D) & ~logical(eye(n)) & D > 0;
            d0 = median(D(posDistMask));
            for form = ["power", "exponential"]
                for theta = [0.5 1.5 3]
                    what = sprintf("%s, theta %g", form, theta);
                    [T, info] = gravityOD(D, P, testExperimentRunner.model(form, theta));
                    [F, beta] = sweep_buildDeterrence(D, posDistMask, form, theta, d0);
                    [T0, bal] = sweep_synthesizeGravity(P, P, F, true, 1e-8, 500);
                    tc.verifyEqual(T, T0, what + ": trips");          % exact
                    tc.verifyEqual(info.iters, bal.iters, what + ": iterations");
                    tc.verifyEqual(info.converged, bal.converged, what);
                    tc.verifyEqual(info.betaPerDistance, beta, what + ": beta");
                    if form == "exponential"
                        tc.verifyEqual(info.scale, d0, what + ": d0");
                    else
                        tc.verifyTrue(isnan(info.scale), what + ": no d0 for the power law");
                    end
                end
            end
            % A fixed scale, and the unconstrained model
            m = testExperimentRunner.model("exponential", 1.5);
            m.scale = 10;
            [T, info] = gravityOD(D, P, m);
            F = sweep_buildDeterrence(D, posDistMask, "exponential", 1.5, 10);
            tc.verifyEqual(T, sweep_synthesizeGravity(P, P, F, true, 1e-8, 500));
            tc.verifyEqual([info.scale, info.betaPerDistance], [10, 0.15]);
            m.doublyConstrained = false;
            tc.verifyEqual(gravityOD(D, P, m), sweep_synthesizeGravity(P, P, F, false, 1e-8, 500));
            tc.verifyError(@() gravityOD(D, P, struct("form", "gaussian")), "gravityOD:form");
        end

        function wholeSweep(tc)
            [G, P, D] = testExperimentRunner.toyGraph();
            thetas = [0.5 1.5 3];
            [rs0, tl0, ss0, out0] = gravityMdlSensitivity(G, "ThetaGrid", thetas, "MaxIter", 500, ...
                "MakePlots", false, "StoreODMatrices", true);
            runs = struct("deterrence", {}, "theta", {}, "info", {}, "diagnostics", {});
            r = 0;
            for form = ["power", "exponential"]
                for theta = thetas
                    r = r + 1;
                    [T, info] = gravityOD(D, P, testExperimentRunner.model(form, theta));
                    tc.verifyEqual(T, out0.T{r}, sprintf("run %d: trips", r));
                    runs(r) = struct("deterrence", form, "theta", theta, "info", info, ...
                        "diagnostics", gravityDiagnostics(T, P, D, G));
                end
            end
            [rs, tl, ss] = gravitySweepTable(runs);
            tc.verifyEqual(rs.Properties.UserData.baselineRunID, out0.baseline.runID);
            rs.Properties.UserData = [];
            tc.verifyEqual(rs, rs0);
            tc.verifyEqual(tl, tl0);
            tc.verifyEqual(ss, ss0);
            % The diagnostics are the sweep's computeDiagnostics, field by field
            [~, nodeSystem] = sweep_resolveSystemVariable(G, "");
            odMask = isfinite(D) & ~logical(eye(numel(P)));
            [odI, odJ] = find(odMask);
            edges = runs(1).diagnostics.tripLengthEdges;
            m0 = sweep_computeDiagnostics(out0.T{1}, P, P, D, odMask, odI, odJ, D(odMask), ...
                edges, nodeSystem, true);
            for f = string(fieldnames(m0)).'
                tc.verifyEqual(runs(1).diagnostics.(f), m0.(f), f);
            end
            % Repeated cumulative weights (one flow dwarfs the rest): the
            % quantiles drop the same points as the sweep's weightedQuantile
            T = out0.T{1};
            [i, j] = find(odMask & D > 0, 1);
            T(i, j) = 1e30 * max(T, [], "all");
            d = gravityDiagnostics(T, P, D, G);
            m0 = sweep_computeDiagnostics(T, P, P, D, odMask, odI, odJ, D(odMask), edges, nodeSystem, true);
            tc.verifyEqual([d.p10TripLength, d.p50TripLength, d.p90TripLength], ...
                [m0.p10TripLength, m0.p50TripLength, m0.p90TripLength]);
            tc.verifyEqual(d.meanTripLength, m0.meanTripLength);
        end

        function diagnosticsLayerLabels(tc)
            % A graph with layer lists: a station in one layer takes its
            % layer's key, an interchange "Multiple systems" (tracker row 19)
            G = graph([1 2 3], [2 3 4], [1 1 1]);
            G.Nodes.layers = {"A|x"; ["A|x" "B|y"]; "B|y"; "B|y"};
            T = [0 1 2 3; 1 0 1 1; 2 1 0 4; 3 1 4 0];
            d = gravityDiagnostics(T, sum(T, 2), distances(G), G);
            tc.verifyEqual(d.systemVar, "layers");
            tc.verifyEqual([d.withinSystemFlow, d.crossSystemFlow], [8, 16]);   % only 3-4 and 4-3
            tc.verifyEqual(d.withinSystemShare, 1/3, AbsTol=1e-15);
            tc.verifyEqual(d.totalTrips, 24);
            tc.verifyEqual(d.demandAbsErr, 0);
            tc.verifyEqual(d.scaleMedian, 1.5);         % six distances 1, four 2, two 3
            tc.verifyEqual(sum(d.tripLengthFlow), 24);
            % No labels at all: NaN shares, as the sweep
            H = graph([1 2], [2 3]);
            e = gravityDiagnostics([0 1 1; 1 0 1; 1 1 0], [2; 2; 2], distances(H), H);
            tc.verifyEqual(e.systemVar, "");
            tc.verifyTrue(isnan(e.withinSystemShare));
        end

        % --- tripDemand -----------------------------------------------------------------
        function tripDemandOptions(tc)
            cfg = necConfig("rev1", "gravity.form", "exponential", "gravity.maxIter", 20);
            net = loadNetwork(cfg);
            rep = buildRepresentation(net, cfg);
            med = @(D) median(D(isfinite(D) & D > 0 & ~eye(size(D, 1))));
            od = tripDemand(net, rep, cfg);
            tc.verifyEqual(od.corridor.info.scale, med(rep.D));
            tc.verifyEqual(od.corridor.info.scale, 27.6838498909374, RelTol=1e-13);   % run D's d0
            K = numel(net.S);
            for k = 1:K
                tc.verifyEqual(od.layer(k).info.scale, med(rep.layerD{k}), sprintf("layer %d: its own median", k));
            end
            tc.verifyFalse(isfield(od, "firstStage"));
            tc.verifyEqual(od.corridor.diagnostics.totalTrips, sum(od.corridor.T, "all"));
            tc.verifyEqual(od.corridor.diagnostics.scaleMedian, od.corridor.info.scale);
            tc.verifyEqual(od.corridor.diagnostics.nNodes, net.N0);
            % The corridor's d0 for every layer
            od2 = tripDemand(net, rep, necConfig("rev1", "gravity.form", "exponential", ...
                "gravity.maxIter", 20, "gravity.layerScale", "corridor"));
            tc.verifyEqual(arrayfun(@(x) x.info.scale, od2.layer), repmat(od.corridor.info.scale, K, 1));
            % Missing layer ridership: NaN (Rev1 Section 6), or also zero and
            % negative values (the sweep's isolated models), set to 1
            od3 = tripDemand(net, rep, necConfig("rev1", "gravity.maxIter", 20, ...
                "ridership.layerMissingRule", "nonpositive", "gravity.firstStage", "haversine"));
            counts = [0 0];
            for k = 1:K
                v = net.rshpLayer{k};
                miss = isnan(v);
                tc.verifyEqual(od.layer(k).rshp(~miss), v(~miss));
                tc.verifyTrue(all(od.layer(k).rshp(miss) == 1));
                bad = miss | ~isfinite(v) | v <= 0;
                tc.verifyEqual(od3.layer(k).rshp(~bad), v(~bad));
                tc.verifyTrue(all(od3.layer(k).rshp(bad) == 1));
                counts = counts + [nnz(miss), nnz(v <= 0)];
            end
            tc.verifyEqual(counts, [66 4], "NaN and nonpositive layer values of the Rev1 graph");
            tc.verifyTrue(isnan(od3.corridor.info.scale), "The power law has no scale distance.");
            % The haversine first stage, as run D's sweep ran it
            fs = od3.firstStage;
            tc.verifyEqual(fs.weights, "haversine");
            tc.verifyEqual(fs.diagnostics.scaleMedian, med(distances(net.Ghav)));
            tc.verifyEqual(fs.diagnostics.scaleMedian, 28.5991451, RelTol=1e-8);       % run D's d0
            tc.verifyEqual(fs.diagnostics.nNodes, net.N0);
            tc.verifyEqual(fs.info.iters, 20);
            % The analysis keeps the trips on rep.D
            tc.verifyEqual(od3.corridor.T, gravityOD(rep.D, net.rshp, necConfig("rev1", "gravity.maxIter", 20).gravity));
        end

        % --- Task store -------------------------------------------------------------------
        function taskStoreResumes(tc)
            import matlab.unittest.fixtures.TemporaryFolderFixture
            store = fullfile(string(tc.applyFixture(TemporaryFolderFixture).Folder), "tasks");
            [R, cfg] = testExperimentRunner.tiedToy(40);
            c0 = runStressTests(R, cfg, Verbose=false, Workers=0);
            tc.verifyError(@() runStressTests(R, cfg, Verbose=false, Workers=0, TaskStore=store, ...
                StopAfterBatches=2), "runStressTests:stopped");
            tc.verifyNumElements(dir(fullfile(store, "tasks_*.mat")), 2);
            tc.verifyEmpty(dir(fullfile(store, "partial_*")));
            [c1, b1] = runStressTests(R, cfg, Verbose=false, Workers=0, TaskStore=store);
            [~, b0] = runStressTests(R, cfg, Verbose=false, Workers=0);
            tc.verifyEqual(testExperimentRunner.strip(c1), testExperimentRunner.strip(c0));
            tc.verifyEqual(b1, b0);
            tc.verifyGreaterThan(c1.tasks.nTaken, 0);
            tc.verifyLessThan(c1.tasks.statesComputed, c1.tasks.states);
            % A complete store: every task is taken
            c2 = runStressTests(R, cfg, Verbose=false, Workers=0, TaskStore=store);
            tc.verifyEqual(c2.tasks.nTaken, c2.tasks.nTasks);
            tc.verifyEqual(c2.tasks.statesComputed, 0);
            tc.verifyEqual(testExperimentRunner.strip(c2), testExperimentRunner.strip(c0));
            ctx = jsondecode(fileread(fullfile(store, "context.json")));
            tc.verifyEqual(string(fieldnames(ctx)).', ["version", "graph", "representation", "tau", ...
                "engine", "edgeWeights", "removal", "performance", "gccDenominator", "ridership", ...
                "gravity", "parallel", "code"]);
            tc.verifyEqual(strlength(string(ctx.code)), 64);
        end

        function taskStoreExtendsAndShares(tc)
            import matlab.unittest.fixtures.TemporaryFolderFixture
            tmp = string(tc.applyFixture(TemporaryFolderFixture).Folder);
            store = fullfile(tmp, "a");
            [R, cfg] = testExperimentRunner.tiedToy(3);
            runStressTests(R, cfg, Verbose=false, Workers=0, TaskStore=store);
            % More permutations: the first 3 orders are those of the run with
            % 3, so their tasks are taken and only the others computed
            before = string({dir(fullfile(store, "tasks_*.mat")).name});
            [R2, cfg2] = testExperimentRunner.tiedToy(80);
            c2 = runStressTests(R2, cfg2, Verbose=false, Workers=0, TaskStore=store);
            c2d = runStressTests(R2, cfg2, Verbose=false, Workers=0);
            tc.verifyEqual(testExperimentRunner.strip(c2), testExperimentRunner.strip(c2d));
            tc.verifyGreaterThan(c2.tasks.nTaken, 0);
            added = setdiff(string({dir(fullfile(store, "tasks_*.mat")).name}), before);
            nNew = 0;
            for f = added
                B = load(fullfile(store, f), "keys");
                nNew = nNew + numel(B.keys);
            end
            tc.verifyEqual(nNew, c2.tasks.nTasks - c2.tasks.nTaken, "The store gains the computed tasks.");
            % Another configuration of the same context takes every task
            c3 = runStressTests(R2, cfg2, Verbose=false, Workers=0, TaskStore=fullfile(tmp, "b"), ...
                ReuseStores=store);
            tc.verifyEqual(c3.tasks.nTaken, c3.tasks.nTasks);
            tc.verifyEqual(testExperimentRunner.strip(c3), testExperimentRunner.strip(c2d));
            % Another context: an error as this run's store, skipped as a reuse store
            cfg4 = cfg2;
            cfg4.performance = "efficiency";
            tc.verifyError(@() runStressTests(R2, cfg4, Verbose=false, Workers=0, TaskStore=store), ...
                "runStressTests:storeContext");
            c4 = runStressTests(R2, cfg4, Verbose=false, Workers=0, ReuseStores=store);
            tc.verifyEqual(c4.tasks.nTaken, 0);
            % A missing reuse store is no error
            c5 = runStressTests(R2, cfg2, Verbose=false, Workers=0, ReuseStores=fullfile(tmp, "none"));
            tc.verifyEqual(c5.tasks.nTaken, 0);
        end

        % --- Metric subsets ---------------------------------------------------------------
        function subsetOrdersCurvesAndScores(tc)
            names = necNames().metrics.name.';
            m = struct("names", names);
            for k = 1:2
                for name = names
                    m.connectedInLayer(k).(name) = [3; 2; 2; 2; 1];
                    m.isolated(k).(name) = [1; 1; 2; 2; 3];
                end
            end
            cfg = necConfig("rev2", "ranking.permutations", 7);
            oAll = rankStations(m, cfg);
            m1 = m;
            m1.names = "rwbc";
            o1 = rankStations(m1, cfg);
            tc.verifyEqual(o1.rwbc, oAll.rwbc, "A metric run alone draws the orders of the run of all six.");
            tc.verifyEqual(string(fieldnames(o1)).', ["rwbc", "info"]);
            % Curves and scores of RWBC alone
            [R, cfgT] = testExperimentRunner.tiedToy(40);
            [c6, b6] = runStressTests(R, cfgT, Verbose=false, Workers=0);
            [c1, b1] = runStressTests(R, cfgT, Verbose=false, Workers=0, Metrics="rwbc");
            tc.verifyEqual(c1.metrics, "rwbc");
            for meas = ["efficiency", "gcc"]
                tc.verifyEqual(string(fieldnames(c1.(meas))).', "rwbc");
                tc.verifyEqual(c1.(meas).rwbc, c6.(meas).rwbc);
                tc.verifyEqual(b1.(meas).rwbc, b6.(meas).rwbc);
            end
            s6 = resilienceScores(c6, cfgT, b6);
            s1 = resilienceScores(c1, cfgT, b1);
            j = find(names == "rwbc");
            tc.verifyEqual(s1.efficiency.FR, s6.efficiency.FR(:, :, j, :));
            tc.verifyEqual(s1.gcc.FRperm, s6.gcc.FRperm(:, :, j, :, :));
            tc.verifyEqual(s1.efficiency.spread.sd, s6.efficiency.spread.sd(:, :, j, :));
            tc.verifyError(@() runStressTests(R, cfgT, Verbose=false, Workers=0, Metrics="pagerank"), ...
                "runStressTests:metric");
        end

        % --- The runner's completeness check and folder steps (row 40, D50) ---------
        function completeRunNeedsItsMetrics(tc)
            import matlab.unittest.fixtures.TemporaryFolderFixture
            tmp = string(tc.applyFixture(TemporaryFolderFixture).Folder);
            % Tables of one configuration, RWBC alone or all six metrics; the
            % graph file does not exist, so a run that starts fails at once
            head = "set,id,family,rows,preset,overrides,metrics,reuse,notes";
            tabR = fullfile(tmp, "rwbc.csv");
            tabA = fullfile(tmp, "all.csv");
            writelines([head, "t,a,test,40,rev2,graphFile=data/none.mat,rwbc,,completeness"], tabR);
            writelines([head, "t,a,test,40,rev2,graphFile=data/none.mat,all,,completeness"], tabA);
            E = experimentTable(tabR);
            cfgSha = testExperimentRunner.textHash(jsonencode(rmfield(E.cfg{1}, "paths")));
            root = fullfile(tmp, "results");
            runDir = fullfile(root, "t", "a");
            run = @(tab) NEC_runExperiments(Table=tab, Set="t", ResultsRoot=root, Verbose=false);
            % A complete run of these settings with RWBC alone, as saveRun.m
            % leaves it: skipped for the RWBC table
            testExperimentRunner.fakeRun(runDir, cfgSha, "rwbc");
            s = run(tabR);
            tc.verifyEqual(s.event, "skipped");
            % ... but not for the table of all six: renamed, and the new run
            % starts (and fails on the graph file)
            s = run(tabA);
            tc.verifyEqual(s.event, "failed");
            tc.verifyFalse(isfolder(runDir));
            tc.verifyNumElements(dir(fullfile(root, "t", "a__superseded_*")), 1);
            log = readtable(fullfile(root, "t", "runner_log.csv"), TextType="string");
            tc.verifyEqual(log.event.', ["skipped", "superseded", "start", "failed"]);
            % A manifest without experiment.metrics counts as all six
            testExperimentRunner.fakeRun(runDir, cfgSha, missing);
            tc.verifyEqual(run(tabA).event, "skipped");
            s = run(tabR);
            tc.verifyEqual(s.event, "failed");
        end

        function outputsGoWhereTheRunIs(tc)
            % A run saved elsewhere (its manifest records another folder,
            % as for a run copied from the cluster) and read from where it
            % is now: loadRun.m keeps that folder as loadedFrom, and
            % outputFolder.m puts the outputs there (tracker row 40)
            import matlab.unittest.fixtures.TemporaryFolderFixture
            tmp = string(tc.applyFixture(TemporaryFolderFixture).Folder);
            runDir = fullfile(tmp, "copied", "run1");
            mkdir(runDir);
            R = struct("cfg", struct("tau", 0));
            save(fullfile(runDir, "run.mat"), "R");
            elsewhere = "/home/elsewhere/results/run1";
            m = struct("runId", "run1", "runDir", elsewhere, ...
                "files", struct("sha256", fileSha256(fullfile(runDir, "run.mat"))));
            writelines(jsonencode(m), fullfile(runDir, "manifest.json"));
            % The folder as dir.m writes it, as loadRun.m records it (a
            % temporary folder may be named in short 8.3 form on Windows)
            here = string(dir(fullfile(runDir, "manifest.json")).folder);
            [R2, m2] = loadRun(runDir);
            tc.verifyEqual(m2.loadedFrom, here);
            tc.verifyEqual(R2.manifest.loadedFrom, here);
            tc.verifyEqual(outputFolder(R2, "tables"), fullfile(here, "tables"));
            % A run just saved, without loadedFrom, keeps saveRun.m's folder
            R2.manifest = rmfield(R2.manifest, "loadedFrom");
            tc.verifyEqual(outputFolder(R2, "figures"), fullfile(elsewhere, "figures"));
        end

        function folderErrorsContinue(tc)
            import matlab.unittest.fixtures.TemporaryFolderFixture
            import matlab.unittest.fixtures.SuppressedWarningsFixture
            tmp = string(tc.applyFixture(TemporaryFolderFixture).Folder);
            tab = fullfile(tmp, "experiments.csv");
            writelines(["set,id,family,rows,preset,overrides,metrics,reuse,notes", ...
                "t,a,test,40,rev2,graphFile=data/none.mat,all,,folder errors"], tab);
            % A file where the set's folder should be: the folder cannot be
            % made, and the log cannot be written there either
            root = fullfile(tmp, "results");
            mkdir(root);
            writelines("not a folder", fullfile(root, "t"));
            run = @(c) NEC_runExperiments(Table=tab, Set="t", ResultsRoot=root, Verbose=false, ...
                ContinueOnError=c);
            s = tc.verifyWarning(@() run(true), "NEC_runExperiments:log");
            tc.verifyEqual(s.event, "failed");
            tc.verifySubstring(s.message, "NEC_runExperiments:folder");
            tc.applyFixture(SuppressedWarningsFixture("NEC_runExperiments:log"));
            tc.verifyError(@() run(false), "NEC_runExperiments:folder");
        end
    end

    methods (Test, TestTags = {'Regression'})
        % Reads the saved rev2 run (NEC_REV2_RUN): NEC_runTests.m runs it in the
        % regression suite
        function subsetOfTheSavedRun(tc)
            runDir = string(getenv("NEC_REV2_RUN"));
            if runDir == ""
                runDir = fullfile(tc.Root, "results", "rev2_20261106T204838");
            end
            tc.assumeTrue(isfolder(runDir), "No rev2 run: set NEC_REV2_RUN.");
            [R, mf] = loadRun(runDir);
            R.manifest = mf;
            tc.assumeEqual(R.cfg.reporting, "absoluteFirst", "The run must use the rev2 preset.");
            % stationMetrics of RWBC alone: the run's values, bit for bit
            m1 = stationMetrics(R, R.cfg, Metrics="rwbc");
            tc.verifyEqual(m1.names, "rwbc");
            tc.verifyEqual(m1.connected.rwbc, R.metrics.connected.rwbc);
            for k = 1:numel(R.net.S)
                tc.verifyEqual(m1.isolated(k).rwbc, R.metrics.isolated(k).rwbc);
                tc.verifyEqual(m1.connectedInLayer(k).rwbc, R.metrics.connectedInLayer(k).rwbc);
            end
            tc.verifyError(@() stationMetrics(R, R.cfg, Metrics="pagerank"), "stationMetrics:metric");
            % The comparison step on the run restricted to RWBC
            Rs = testExperimentRunner.rwbcOnly(R);
            C1 = compareLenses(Rs, Rs.cfg);
            C6 = compareLenses(R, R.cfg);
            tc.verifyTrue(C1.subset);
            tc.verifyFalse(isfield(C6, "subset"));
            tc.verifyFalse(isfield(C1, "efficiency"), "Rev1's arrays compare the six metrics.");
            pick = @(T) T(T.metric == "RWBC", :);
            tc.verifyEqual(pick(C1.reporting), pick(C6.reporting));
            a = C1.reporting(C1.reporting.metric == "All", :);
            a.metric(:) = "RWBC";
            tc.verifyEqual(a, pick(C1.reporting), """All"" pools RWBC alone.");
            tc.verifyEqual(C1.quadrants.exact.cases, pick(C6.quadrants.exact.cases));
            tc.verifyEqual(pick(C1.quadrants.exact.counts), pick(C6.quadrants.exact.counts));
            tc.verifyEqual(C1.topk.T, pick(C6.topk.T));
            tc.verifyEqual(C1.topk.F, pick(C6.topk.F));
            tc.verifyEqual(C1.topk.P, pick(C6.topk.P));
            tc.verifyEqual(C1.topk.shift, struct("rwbc", {C6.topk.shift.rwbc}));
            tc.verifyEqual(C1.topk.fig3a, C6.topk.fig3a);
            tc.verifyEqual(C1.topk.reported, C6.topk.reported);
            for t = ["T", "F", "P"]
                tc.verifyEqual(pick(C1.topk.byScale.(t)), pick(C6.topk.byScale.(t)), "byScale." + t);
            end
            tc.verifyEqual(C1.crossSystem, C6.crossSystem);
            tc.verifyEqual(C1.decomposition, pick(C6.decomposition));
            tc.verifyEqual(C1.decompositionInfo.baseline, C6.decompositionInfo.baseline);
            % compareConfigurations with a run of RWBC alone (labelled as a
            % gravity run; its values are the baseline's)
            R.compare = C6;
            Rs.compare = C1;
            tmp = string(tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder);
            tc.verifyError(@() makeOutputs(Rs, Folder=tmp), "makeOutputs:subset");
            Rs.cfg.gravity.form = "exponential";
            Rs.manifest.runId = "rwbc_only";
            C = compareConfigurations(runSet({R, Rs}));
            g = C.scores(C.scores.id == "rwbc_only", :);
            tc.verifyEqual(unique(g.metric), "RWBC");
            tc.verifyEqual(height(g), numel(R.scores.measures) * 2 * numel(R.net.S));
            tc.verifyEqual([g.G_I, g.G_C, g.S_I, g.S_C], [g.G_I0, g.G_C0, g.S_I0, g.S_C0]);
            k = C.rankings(C.rankings.id == "rwbc_only", :);
            tc.verifyEqual(unique(k.metric), "RWBC");
            tc.verifyEqual([k.overlapC0, k.overlapI0], ones(height(k), 2));
        end
    end

    methods (Static)
        function [G, P, D] = toyGraph()
            %TOYGRAPH  A random graph of 30 stations in three systems, one
            %   station without ridership; some stations may be unreachable.
            s = RandStream("mt19937ar", Seed=3);
            G = graph(randi(s, 30, 60, 1), randi(s, 30, 60, 1), 1 + rand(s, 60, 1), 30);
            G = simplify(G);
            n = numnodes(G);
            G.Nodes.Name = "s" + string((1:n)');
            G.Nodes.rshp = 100 * rand(s, n, 1);
            G.Nodes.rshp(5) = 0;
            G.Nodes.system = repmat("A", n, 1);
            G.Nodes.system(11:20) = "B";
            G.Nodes.system(21:30) = "C";
            P = G.Nodes.rshp;
            D = distances(G);
        end

        function m = model(form, theta)
            %MODEL  cfg.gravity with a short iteration cap.
            m = struct("form", form, "alpha", theta, "doublyConstrained", true, ...
                "tol", 1e-8, "maxIter", 500, "scale", NaN);
        end

        function [R, cfg] = tiedToy(P)
            %TIEDTOY  testStressTests.tiedToy: path a-f; layer a-b-c-d; connected
            %   values with two tied pairs, isolated values without ties.
            G = graph(["a" "b" "c" "d" "e"], ["b" "c" "d" "e" "f"], [1 2 1 2 1]);
            S = subgraph(G, ["a" "b" "c" "d"]);
            names = necNames().metrics.name.';
            metrics = struct("names", names);
            for name = names
                metrics.connectedInLayer.(name) = [1; 2; 2; 1];
                metrics.isolated.(name) = [4; 3; 2; 1];
            end
            cfg = necConfig("rev1", "performance", ["efficiency" "gcc"], ...
                "ranking.ties", "random", "ranking.permutations", P, "ranking.seed", 7);
            R = struct("net", struct("G", G, "S", {{S}}), "rep", struct("kind", "G"), ...
                "orders", rankStations(metrics, cfg));
        end

        function c = strip(c)
            %STRIP  Curves without the timings and task counts.
            c = rmfield(c, intersect(fieldnames(c), ["tasks", "seconds"]));
        end

        function Rs = rwbcOnly(R)
            %RWBCONLY  A saved run of six metrics as a run of RWBC alone:
            %   metrics, orders, curves and scores restricted to RWBC.
            j = find(string(R.scores.metrics) == "rwbc");
            Rs = R;
            Rs.metrics.names = "rwbc";
            Rs.orders = struct("rwbc", R.orders.rwbc, "info", R.orders.info);
            Rs.curves.metrics = "rwbc";
            for m = string(R.curves.measures)
                Rs.curves.(m) = struct("rwbc", {R.curves.(m).rwbc});     % a K-by-2 cell
            end
            if isfield(R.curves, "accessibilityGroups")
                for g = string(R.curves.accessibilityGroups.groups)
                    Rs.curves.accessibilityGroups.(g) = struct("rwbc", {R.curves.accessibilityGroups.(g).rwbc});
                end
            end
            Rs.scores.metrics = "rwbc";
            for m = string(R.scores.measures)
                s = R.scores.(m);
                s.FR = s.FR(:, :, j, :);
                s.lambdaR = s.lambdaR(:, j);
                if isfield(s, "FRperm")
                    s.FRperm = s.FRperm(:, :, j, :, :);
                end
                if isfield(s, "spread")
                    for f = string(fieldnames(s.spread)).'
                        s.spread.(f) = s.spread.(f)(:, :, j, :);
                    end
                end
                Rs.scores.(m) = s;
            end
            Rs = rmfield(Rs, "compare");
        end

        function fakeRun(runDir, cfgSha, metrics)
            %FAKERUN  A run folder that NEC_runExperiments.m takes as complete
            %   for the settings hash cfgSha: run.mat and manifest.json with
            %   experiment.cfgSha256, the checksum of run.mat and, unless
            %   metrics is missing, experiment.metrics.
            if ~isfolder(runDir)
                mkdir(runDir);
            end
            x = 1;
            save(fullfile(runDir, "run.mat"), "x");
            experiment = struct("id", "a", "cfgSha256", cfgSha);
            if ~ismissing(metrics)
                experiment.metrics = metrics;
            end
            m = struct("runId", "a", "experiment", experiment, ...
                "files", struct("sha256", fileSha256(fullfile(runDir, "run.mat"))));
            writelines(jsonencode(m), fullfile(runDir, "manifest.json"));
        end

        function h = textHash(s)
            %TEXTHASH  SHA-256 of a text's UTF-8 bytes, as NEC_runExperiments.m
            %   hashes a configuration.
            md = java.security.MessageDigest.getInstance("SHA-256");
            md.update(typecast(unicode2native(char(s), "UTF-8"), "int8"));
            h = string(lower(reshape(dec2hex(typecast(md.digest(), "uint8"), 2).', 1, [])));
        end

        function extractLocal(src, names, prefix, folder)
            %EXTRACTLOCAL  Local functions of a file, each written to a file of
            %   its own as <prefix><name>.m, with the calls among them renamed.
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
