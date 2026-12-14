classdef testRunSet < matlab.unittest.TestCase
%TESTRUNSET  The baseline rule and the labels of runSet.m (tracker rows 34 and 40).
%
%   results = runtests("tests/testRunSet.m");
%   table(results)
%
%   Checks, on run states built from the presets (no saved run is read),
%   that runSet.m picks the baseline of a set and labels its runs apart
%   (decision D50):
%     lookalikes      the rev2 set's baseline beside the weighted-DomiRank
%                     run and the RWBC-only gravity run of alpha 1.5, which
%                     share its other settings, and a tau run: the baseline
%                     found, four distinct labels
%     oneMetricSet    a set whose runs all have RWBC alone (the rev1gravity
%                     set): the run of power 1.5 is the baseline, and no
%                     label marks the metric subset
%     ambiguity       two runs that both qualify: runSet:baseline naming
%                     both, and Baseline= choosing one
%     olderRuns       a run without cfg.domirank and R.metrics counts as
%                     the preset's adjacency with all six metrics; the
%                     runner's metrics column stands in for R.metrics
%   and, in lookalikes and oneMetricSet, which runs are comparable with
%   the baseline (the same gravity model, adjacency and metrics; tracker
%   row 40)
%   A few seconds.
%
% See also RUNSET, COMPARECONFIGURATIONS, NEC_RUNEXPERIMENTS.

    methods (TestClassSetup)
        function setPath(tc)
            import matlab.unittest.fixtures.PathFixture
            root = string(fileparts(fileparts(mfilename("fullpath"))));
            tc.applyFixture(PathFixture(root));
            [~, folders] = necPaths(Add=false);
            tc.applyFixture(PathFixture(folders));
        end
    end

    methods (Test)
        function lookalikes(tc)
            base = testRunSet.runState("baseline", necConfig("rev2"), strings(1, 0));
            w = testRunSet.runState("domirank_weighted", necConfig("rev2", "domirank.adjacency", "weighted"), strings(1, 0));
            g = testRunSet.runState("grav_power_1.50", necConfig("rev2"), "rwbc");
            t = testRunSet.runState("tau2", necConfig("rev2", "tau", 2), strings(1, 0));
            runs = runSet({g, w, t, base});
            tc.verifyEqual([runs([runs.isBaseline]).id], "baseline");
            % Sorted by tau, then the preset's adjacency and the set's metrics first
            tc.verifyEqual([runs.id], ["baseline", "grav_power_1.50", "domirank_weighted", "tau2"]);
            tc.verifyEqual([runs.label], ["tau 0", "tau 0, RWBC only", "tau 0, weighted DomiRank", "tau 2"]);
            tc.verifyEqual(runs(2).metrics, "rwbc");
            tc.verifyEqual(runs(1).metrics, necNames().metrics.name.');
            tc.verifyEqual([runs.domirank], ["binary", "binary", "weighted", "binary"]);
            % Comparable with the baseline: the tau run, not the lookalikes
            tc.verifyEqual([runs.comparable], [true, false, false, true]);
        end

        function oneMetricSet(tc)
            ids = "rev1grav_power_" + ["0.50", "1.50", "3.00"];
            alphas = [0.5, 1.5, 3];
            items = cell(1, 3);
            for i = 1:3
                cfg = necConfig("rev1", "gravity.alpha", alphas(i));
                items{i} = testRunSet.runState(ids(i), cfg, "rwbc");
            end
            runs = runSet(items);
            tc.verifyEqual([runs([runs.isBaseline]).id], "rev1grav_power_1.50");
            tc.verifyEqual([runs.label], ["tau 0, power 0.5", "tau 0, power 1.5", "tau 0, power 3"]);
            % Another gravity model: not comparable with the baseline
            tc.verifyEqual([runs.comparable], [false, true, false]);
        end

        function ambiguity(tc)
            a = testRunSet.runState("p3", necConfig("rev2", "ranking.permutations", 3), strings(1, 0));
            b = testRunSet.runState("p100", necConfig("rev2"), strings(1, 0));
            tc.verifyError(@() runSet({a, b}), "runSet:baseline");
            try
                runSet({a, b});
            catch err
                tc.verifySubstring(err.message, "p3, p100");
            end
            runs = runSet({a, b}, Baseline="p100");
            tc.verifyEqual([runs([runs.isBaseline]).id], "p100");
        end

        function baselineTwin(tc)
            % A gravity run of alpha 1.5 with every metric repeats the
            % baseline's settings (the rev2 set since D78): the run named
            % "baseline" is the baseline, wherever it stands in the items
            g = testRunSet.runState("grav_power_1.50", necConfig("rev2"), strings(1, 0));
            base = testRunSet.runState("baseline", necConfig("rev2"), strings(1, 0));
            t = testRunSet.runState("tau1", necConfig("rev2", "tau", 1), strings(1, 0));
            for items = {{g, base, t}, {base, t, g}}
                runs = runSet(items{1});
                tc.verifyEqual([runs([runs.isBaseline]).id], "baseline");
                tc.verifyEqual(nnz([runs.isBaseline]), 1);
                tc.verifyTrue(runs([runs.id] == "grav_power_1.50").comparable);
            end
            % Without a run of that name the choice stays with Baseline=
            g2 = testRunSet.runState("grav_power_1.50b", necConfig("rev2"), strings(1, 0));
            tc.verifyError(@() runSet({g, g2}), "runSet:baseline");
        end

        function olderRuns(tc)
            cfg = rmfield(necConfig("rev2"), "domirank");
            old = struct("cfg", cfg, "manifest", struct("runId", "old"));
            t = testRunSet.runState("tau1", necConfig("rev2", "tau", 1), strings(1, 0));
            runs = runSet({old, t});
            tc.verifyEqual([runs([runs.isBaseline]).id], "old");
            tc.verifyEqual(runs(1).domirank, "");
            tc.verifyEqual(runs(1).label, "tau 0");
            % The runner's metrics column when R.metrics is absent
            gr = struct("cfg", necConfig("rev2"), "experiment", struct("metrics", "rwbc"), ...
                "manifest", struct("runId", "grav"));
            runs = runSet({gr, t, old});
            tc.verifyEqual(runs([runs.id] == "grav").metrics, "rwbc");
            tc.verifyEqual([runs([runs.isBaseline]).id], "old");
        end
    end

    methods (Static)
        function R = runState(id, cfg, metrics)
            %RUNSTATE  A minimal run state for runSet.m: the configuration, the
            %   names of the metrics computed (all six when metrics is empty)
            %   and the manifest's run id.
            names = necNames().metrics.name.';
            if isempty(metrics)
                metrics = names;
            end
            R = struct("cfg", cfg, "metrics", struct("names", metrics), ...
                "manifest", struct("runId", id));
        end
    end
end
