classdef testAnalysisInspection < matlab.unittest.TestCase
%TESTANALYSISINSPECTION  The inspection figures of the analysis runs (tracker rows 44-46 and 50) and Insp6c with D28's sign test.
%
%   results = runtests("tests/testAnalysisInspection.m");
%   table(results)
%
%   Draws each inspection figure that makeAnalysisOutputs.m adds for the
%   analysis runs from small hand-made tables of the form of its inputs,
%   saves it to a temporary folder and checks the values it reports:
%     stationMetricsTau  inspectStationMetricsTau.m: the interchanges'
%                        median percentile rank, the Spearman values and
%                        the systems of panel c in Table 1's order
%     gravityModels      inspectGravityModels.m: the run with the
%                        baseline's model left out, the families' x order
%                        and the sign changes against the baseline
%     signRobustness     inspectSignRobustness.m: each case's range over
%                        the models, its robustness and the rule's outcomes
%     domirankVariant    inspectDomirankVariant.m: the systems in Table 1's
%                        order and the sign changes of dG and dS
%     graphVersions      inspectGraphVersions.m: the versions' labels, the
%                        overlap and the values relative to the first
%                        version
%     quadrantsSignTest  inspectQuadrants.m with SignRobust: the cases the
%                        sign test sets to no change, and an error when it
%                        lacks a case of the run
%   Unit suite (no saved run); a few seconds.
%
% See also MAKEANALYSISOUTPUTS, INSPECTSTATIONMETRICSTAU,
%          INSPECTGRAVITYMODELS, INSPECTSIGNROBUSTNESS,
%          INSPECTDOMIRANKVARIANT, INSPECTGRAPHVERSIONS, INSPECTQUADRANTS.

    properties
        Out (1,1) string
    end

    methods (TestClassSetup)
        function setUp(tc)
            %SETUP  The repository's code folders on the path, a temporary
            %   output folder, and figures closed after each test.
            import matlab.unittest.fixtures.PathFixture
            import matlab.unittest.fixtures.TemporaryFolderFixture
            root = string(fileparts(fileparts(mfilename("fullpath"))));
            tc.applyFixture(PathFixture(root));
            [~, folders] = necPaths(Add=false);
            tc.applyFixture(PathFixture(folders));
            f = tc.applyFixture(TemporaryFolderFixture);
            tc.Out = string(f.Folder);
        end
    end

    methods (TestMethodTeardown)
        function closeFigures(~)
            close all
        end
    end

    methods (Test)
        function stationMetricsTau(tc)
            nm = necNames();
            taus = [0 2];
            % Spearman 1 at tau 0, 0.9 (corridor) and 0.8 (layers) at tau 2
            summary = table();
            for j = 1:height(nm.metrics)
                summary = [summary; table(taus.', repmat(nm.metrics.abbrev(j), 2, 1), [1; 0.9], [1; 0.8], ...
                    VariableNames=["tau", "metric", "spearmanCorridor", "spearmanLayersMean"])]; %#ok<AGROW>
            end
            minutes = table(nm.layers.name, nm.layers.scaleLabel, (1:15).', ...
                VariableNames=["system", "scale", "minutesPerUnit"]);
            % Five stations, the second and the fifth interchanges; every
            % metric 5, 4, 3, 2, 1: percentile ranks 75 and 0, median 37.5
            stations = table(["A"; "A; B"; "B"; "C"; "B; C"], VariableNames="systems");
            for j = 1:height(nm.metrics)
                for t = taus
                    stations.(nm.metrics.name(j) + "_tau" + t) = (5:-1:1).';
                end
            end
            out = inspectStationMetricsTau(summary, minutes, stations, Folder=tc.Out);
            tc.verifyEqual(out.data.percentile, repmat(37.5, 6, 2));
            tc.verifyEqual(out.data.nInterchanges, 2);
            tc.verifyEqual(out.data.spearman(:, 2), repmat(0.9, 6, 1));
            tc.verifyEqual(out.data.spearmanLayers(:, 2), repmat(0.8, 6, 1));
            tc.verifyEqual(out.data.minutes.system, nm.layers.name(nm.order.table1));
            tc.verifyEqual(out.data.minutes.minutesPerUnit, nm.order.table1.');
            tc.verifyTrue(all(isfile(out.files)));
        end

        function gravityModels(tc)
            C = testAnalysisInspection.gravitySet();
            out = inspectGravityModels(C, Folder=tc.Out);
            % The baseline's model once; exponential first, then power
            tc.verifyEqual(out.data.id, ["grav_exponential_1.00"; "grav_power_1.00"; "baseline"]);
            tc.verifyEqual(out.data.x, [1; 4; 5]);
            tc.verifyEqual(out.data.crossShare, [46; 37; 27], AbsTol=1e-12);
            % One sign change, in the exponential run's recovery
            tc.verifyEqual(out.data.signChanges_efficiency, [1; 0; 0]);
            tc.verifyEqual(out.data.dG_efficiency_recovery, [-0.005; 0.0875; 0.0875], AbsTol=1e-12);
            tc.verifyTrue(all(isfile(out.files)));
        end

        function signRobustness(tc)
            C = testAnalysisInspection.gravitySet();
            % The rule: system 1's corridor change in recovery is not robust
            cases = table(repmat("efficiency", 4, 1), ["recovery"; "recovery"; "failure"; "failure"], ...
                ["NYC Subway"; "PATH"; "NYC Subway"; "PATH"], repmat("RWBC", 4, 1), ...
                ["no change"; "gain"; "gain"; "gain"], ["loss"; "loss"; "gain"; "loss"], ...
                [false; true; true; true], true(4, 1), VariableNames=["measure", "phase", "system", ...
                "metric", "corridor", "local", "robustG", "robustS"]);
            cases = [cases; table("efficiency", "recovery", "PATH", "Degree", "gain", "loss", true, true, ...
                VariableNames=cases.Properties.VariableNames)];
            out = inspectSignRobustness(C, struct("cases", cases), Folder=tc.Out);
            d = out.data;
            tc.verifyEqual(height(d), 4);
            r = d(d.phase == "recovery" & d.system == "NYC Subway", :);
            tc.verifyEqual([r.dG, r.dGmin, r.dGmax], [0.1, -0.02, 0.1], AbsTol=1e-12);
            tc.verifyFalse(r.robustG);
            tc.verifyEqual(r.corridor, "no change");
            tc.verifyEqual(nnz(~(d.robustG & d.robustS)), 1);
            tc.verifyTrue(all(isfile(out.files)));
        end

        function domirankVariant(tc)
            ids = ["baseline"; "domirank_weighted"];
            sys = ["PATH"; "NYC Subway"];
            rankings = table(repelem(ids, 2), repelem([true; false], 2), repmat(sys, 2, 1), ...
                repmat("DomiRank", 4, 1), [1; 1; 0.95; 0.9], [1; 1; 0.8; 0.6], [0.2; 0.9; 0.1; 0.85], ...
                VariableNames=["id", "isBaseline", "system", "metric", "spearmanC0", "spearmanI0", "spearmanIC"]);
            % The variant: PATH's dG and NYC Subway's dS change sign
            scores = table(repelem(ids, 2), repelem([true; false], 2), repmat("efficiency", 4, 1), ...
                repmat("recovery", 4, 1), repmat(sys, 2, 1), repmat("DomiRank", 4, 1), ...
                [0.05; 0.02; -0.01; 0.03], [0.01; 0.02; 0.01; -0.02], [0.05; 0.02; 0.05; 0.02], ...
                [0.01; 0.02; 0.01; 0.02], VariableNames=["id", "isBaseline", "measure", "phase", "system", ...
                "metric", "dG", "dS", "dG0", "dS0"]);
            out = inspectDomirankVariant(struct("rankings", rankings, "scores", scores), Folder=tc.Out);
            tc.verifyEqual(out.data.rankings.system, ["NYC Subway"; "PATH"]);
            tc.verifyEqual(out.data.rankings.spearmanIC_variant, [0.85; 0.1]);
            tc.verifyEqual(out.data.rankings.spearmanIC_baseline, [0.9; 0.2]);
            c = out.data.cases;
            tc.verifyEqual(height(c), 2);
            tc.verifyEqual(c.flipG(c.system == "PATH"), true);
            tc.verifyEqual(c.flipS(c.system == "NYC Subway"), true);
            tc.verifyEqual(nnz(c.flipG | c.flipS), 2);
            tc.verifyTrue(all(isfile(out.files)));
        end

        function graphVersions(tc)
            nm = necNames();
            ids = ["graph21Jun"; "graph24Oct"; "baseline"];
            versions = table((1:3).', ids, "data/BosWash_graph_" + ["21Jun"; "24Oct"; "04Nov"] + "2026.mat", ...
                [1659; 1641; 1641], [0.30; 0.30; 0.27], [0.047; 0.048; 0.048], [9; 9; 8], [10; 10; 9.8], ...
                VariableNames=["version", "id", "graphFile", "N0", "crossShare", "effIntact", "accessIntact", ...
                "meanTripCost"]);
            topk = table(repelem((1:3).', 6), repmat(nm.metrics.abbrev, 3, 1), repelem([0.4; 0.5; 0.6], 6), ...
                VariableNames=["version", "metric", "overlapIC"]);
            [v, m, p] = ndgrid(1:3, 1:3, 1:2);
            phases = ["recovery", "failure"];
            scores = table(v(:), nm.measures.name(m(:)), phases(p(:)).', repmat("All", 18, 1), 0.1 * v(:), ...
                -0.01 * v(:), repmat(90, 18, 1), 80 + v(:), VariableNames=["version", "measure", "phase", ...
                "metric", "dG", "dS", "nCases", "nGain"]);
            steps = ["graph21Jun -> graph24Oct"; "graph24Oct -> baseline"];
            [s, l, j] = ndgrid(1:2, 1:2, 1:6);
            lenses = ["connected", "isolated"];
            rankings = table(steps(s(:)), lenses(l(:)).', nm.metrics.abbrev(j(:)), 0.9 + 0.05 * (s(:) - 1), ...
                VariableNames=["step", "lens", "metric", "spearman"]);
            A = struct("versions", versions, "topk", topk, "scores", scores, "rankings", rankings);
            out = inspectGraphVersions(A, Folder=tc.Out);
            tc.verifyEqual(out.data.labels, ["21 Jun", "24 Oct", "4 Nov"]);
            tc.verifyEqual(out.data.overlapIC, repmat([40 50 60], 6, 1), AbsTol=1e-12);
            tc.verifyEqual(out.data.relative.N0, [1; 1641 / 1659; 1641 / 1659], AbsTol=1e-12);
            tc.verifyTrue(all(isnan(out.data.spearmanPrevious(:, 1, :)), "all"));
            tc.verifyEqual(out.data.spearmanPrevious(:, 3, 1), repmat(0.95, 6, 1), AbsTol=1e-12);
            tc.verifyEqual(out.data.dG(:, :, 1), repmat([0.1 0.2 0.3], 3, 1), AbsTol=1e-12);
            tc.verifyTrue(all(isfile(out.files)));
        end

        function quadrantsSignTest(tc)
            % Two systems, two metrics, one measure and phase
            sys = ["NYC Subway"; "PATH"; "NYC Subway"; "PATH"];
            met = ["RWBC"; "RWBC"; "Degree"; "Degree"];
            exact = table(repmat("efficiency", 4, 1), repmat("recovery", 4, 1), sys, ...
                ["Urban"; "Urban"; "Urban"; "Urban"], met, [0.1; 0.2; 0.05; -0.01], [-0.05; 0.02; -0.1; -0.02], ...
                VariableNames=["measure", "phase", "system", "scale", "metric", "dG", "dS"]);
            R.compare.quadrants.exact.cases = exact;
            rule = exact(:, ["measure", "phase", "system", "metric"]);
            rule.corridor = ["gain"; "gain"; "gain"; "loss"];
            rule.local = ["no change"; "gain"; "loss"; "loss"];
            rule.robustG = true(4, 1);
            rule.robustS = [false; true; true; true];
            out = inspectQuadrants(R, SignRobust=struct("cases", rule), Folder=tc.Out);
            tc.verifyEqual(out.data.robust, [false; true; true; true]);
            tc.verifyTrue(all(isfile(out.files)));
            % A sign test that lacks a case of the run
            tc.verifyError(@() inspectQuadrants(R, SignRobust=struct("cases", rule(1:3, :))), ...
                "inspectQuadrants:signRobust");
            % Without the test, the exact cases only
            out = inspectQuadrants(R);
            tc.verifyFalse(ismember("robust", string(out.data.Properties.VariableNames)));
        end
    end

    methods (Static)
        function C = gravitySet()
            %GRAVITYSET  A baseline (power 1.5), a run of the same model and
            %   two other models, RWBC alone, two systems and one measure.
            ids = ["baseline"; "grav_power_1.50"; "grav_power_1.00"; "grav_exponential_1.00"];
            grav = ["power 1.5"; "power 1.5"; "power 1"; "exponential 1"];
            base = [true; false; false; false];
            runs = table(ids, grav, base, [0.27; 0.27; 0.37; 0.46], [0.49; 0.49; 0.56; 0.62], ...
                VariableNames=["id", "gravity", "isBaseline", "crossShare", "crossShareRev1"]);
            sys = ["NYC Subway"; "PATH"];
            rankings = table(repelem(ids, 2), repmat(sys, 4, 1), repmat("RWBC", 8, 1), ...
                [1; 1; 1; 1; 0.98; 0.96; 0.95; 0.93], [1; 1; 1; 1; 0.97; 0.95; 0.9; 0.88], ...
                [0.5; 0.4; 0.5; 0.4; 0.52; 0.42; 0.49; 0.41], [0.5; 0.6; 0.5; 0.6; 0.5; 0.6; 0.4; 0.6], ...
                [0.3; 0.4; 0.3; 0.4; 0.3; 0.4; 0.2; 0.4], VariableNames=["id", "system", "metric", ...
                "spearmanC0", "spearmanI0", "spearmanIC", "overlapIC", "kappaIC"]);
            rankings = [rankings; table("baseline", "PATH", "Degree", 1, 1, 0.1, 0.1, 0.1, ...
                VariableNames=rankings.Properties.VariableNames)];
            % dG and dS per run, phase (recovery, failure) and system; the
            % exponential run reverses NYC Subway's recovery dG
            dG = [0.1 0.075 0.05 0.04; 0.1 0.075 0.05 0.04; 0.1 0.075 0.05 0.04; -0.02 0.01 0.05 0.04];
            dS = [-0.05 -0.03 0.02 0.01; -0.05 -0.03 0.02 0.01; -0.04 -0.03 0.02 0.01; -0.05 -0.02 0.02 0.01];
            phase = ["recovery", "recovery", "failure", "failure"];
            scores = table();
            for r = 1:4
                scores = [scores; table(repmat(ids(r), 4, 1), repmat(base(r), 4, 1), repmat("efficiency", 4, 1), ...
                    phase.', repmat(sys, 2, 1), ["Urban"; "Urban"; "Urban"; "Urban"], repmat("RWBC", 4, 1), ...
                    dG(r, :).', dS(r, :).', dG(1, :).', dS(1, :).', VariableNames=["id", "isBaseline", ...
                    "measure", "phase", "system", "scale", "metric", "dG", "dS", "dG0", "dS0"])]; %#ok<AGROW>
            end
            C = struct("runs", runs, "rankings", rankings, "scores", scores);
        end
    end
end
