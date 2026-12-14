classdef testSignRobustQuadrants < matlab.unittest.TestCase
%TESTSIGNROBUSTQUADRANTS  The quadrant counts of decision D28 as amended (sign robustness).
%
%   results = runtests("tests/testSignRobustQuadrants.m");
%   table(results)
%
%   Checks signRobustQuadrants.m (tracker row 45) on hand-made scores of
%   three layers and one measure, every metric and phase alike, as
%   testComparisonTables.m's quadrantsToy: layer 1 corridor +0.01, local
%   -0.02; layer 2 +0.002, +0.03; layer 3 -0.04, 0. The gravity runs are
%   RWBC-only run states. The tests:
%     sameAsExact    gravity runs that keep every sign (other magnitudes):
%                    outcomes, quadrants and counts are quadrantCounts.m's
%                    at epsilon = 0, every case robust, no count moved
%     reversedSign   one gravity run reverses layer 1's corridor difference
%                    and another loses layer 2's local one (NaN): RWBC's
%                    outcomes there become no change in both phases, the
%                    other metrics keep theirs, the counts move by those
%                    cases (notRobust), and the scores and differences stay
%                    as computed
%     errors         no gravity run, gravity runs of different metrics, a
%                    gravity run without the measure and one of another
%                    number of layers are refused
%   Unit suite (no saved run); under a second.
%
% See also SIGNROBUSTQUADRANTS, QUADRANTCOUNTS, TESTCOMPARISONTABLES.

    methods (TestClassSetup)
        function setUp(tc)
            %SETUP  The repository's code folders on the path for the class.
            import matlab.unittest.fixtures.PathFixture
            root = string(fileparts(fileparts(mfilename("fullpath"))));
            tc.applyFixture(PathFixture(root));
            [~, folders] = necPaths(Add=false);
            tc.applyFixture(PathFixture(folders));
        end
    end

    methods (Test)
        function sameAsExact(tc)
            R = testSignRobustQuadrants.baseline();
            g = {testSignRobustQuadrants.gravity(1.5 * [0.01; 0.002; -0.04], 0.5 * [-0.02; 0.03; 0]), ...
                testSignRobustQuadrants.gravity(0.2 * [0.01; 0.002; -0.04], 2 * [-0.02; 0.03; 0])};
            Q = signRobustQuadrants(R, g);
            Q0 = quadrantCounts(R.scores, R.net.layers, 0);
            tc.verifyEqual(Q.cases.quadrant, Q0.cases.quadrant);
            tc.verifyEqual([Q.cases.corridor, Q.cases.local], [Q0.cases.corridor, Q0.cases.local]);
            tc.verifyTrue(all(Q.cases.robustG & Q.cases.robustS));
            tc.verifyEqual(Q.counts(:, 1:end - 1), Q0.counts);
            tc.verifyEqual(Q.counts.notRobust, zeros(height(Q.counts), 1));
            tc.verifyEqual(Q.rule, "signRobust");
            tc.verifyEqual(Q.metrics, "rwbc");
            tc.verifyEqual(Q.runs, ["unsaved", "unsaved"]);
            tc.verifyEqual(Q.epsilon, [0 0]);
        end

        function reversedSign(tc)
            R = testSignRobustQuadrants.baseline();
            g = {testSignRobustQuadrants.gravity([-0.01; 0.002; -0.04], [-0.02; 0.03; 0]), ...
                testSignRobustQuadrants.gravity([0.01; 0.002; -0.04], [-0.02; NaN; 0])};
            Q = signRobustQuadrants(R, g);
            Q0 = quadrantCounts(R.scores, R.net.layers, 0);
            c = Q.cases(Q.cases.phase == "failure" & Q.cases.metric == "RWBC", :);
            tc.verifyEqual(c.corridor, ["no change"; "gain"; "loss"]);
            tc.verifyEqual(c.local, ["loss"; "no change"; "no change"]);
            tc.verifyEqual(c.quadrant, repmat("within band", 3, 1));
            tc.verifyEqual([c.robustG, c.robustS], logical([0 1; 1 0; 1 1]));
            % Degree keeps the exact outcomes
            d = Q.cases(Q.cases.phase == "failure" & Q.cases.metric == "Degree", :);
            tc.verifyEqual(d.quadrant, ["corridor gain, local loss"; "both improve"; "within band"]);
            % Counts: 18 cases per phase, RWBC's layers 1 and 2 leave their quadrants
            n = Q.counts(Q.counts.phase == "recovery" & Q.counts.metric == "All" & Q.counts.scaleGroup == "All", :);
            tc.verifyEqual([n.nCases, n.bothImprove, n.corridorGainLocalLoss, n.withinBand, n.notRobust], [18 5 5 8 2]);
            u = Q.counts(Q.counts.metric == "RWBC" & Q.counts.scaleGroup == "Urban", :);
            tc.verifyEqual(u.notRobust, [1; 1]);
            % The scores and differences as computed
            tc.verifyEqual([Q.cases.dG, Q.cases.dS, Q.cases.G_C], [Q0.cases.dG, Q0.cases.dS, Q0.cases.G_C]);
        end

        function errors(tc)
            R = testSignRobustQuadrants.baseline();
            ok = testSignRobustQuadrants.gravity([0.01; 0.002; -0.04], [-0.02; 0.03; 0]);
            tc.verifyError(@() signRobustQuadrants(R, {}), "signRobustQuadrants:runs");
            other = ok;
            other.scores.metrics = "domirank";
            tc.verifyError(@() signRobustQuadrants(R, {ok, other}), "signRobustQuadrants:metrics");
            noMeasure = ok;
            noMeasure.scores = struct("measures", "gcc", "gcc", ok.scores.efficiency, "metrics", "rwbc");
            tc.verifyError(@() signRobustQuadrants(R, {noMeasure}), "signRobustQuadrants:measures");
            short = ok;
            short.scores.efficiency.FR = ok.scores.efficiency.FR(1:2, :, :, :);
            tc.verifyError(@() signRobustQuadrants(R, {short}), "signRobustQuadrants:layers");
        end
    end

    methods (Static)
        function R = baseline()
            %BASELINE  Run state of three layers, one measure, the six metrics.
            L = table(["L1"; "L2"; "L3"], ["Urban"; "Regional"; "Urban"], VariableNames=["name", "scaleLabel"]);
            FR = testSignRobustQuadrants.fr([0.01; 0.002; -0.04], [-0.02; 0.03; 0], 6);
            R = struct("scores", struct("measures", "efficiency", "efficiency", struct("FR", FR)), ...
                "net", struct("layers", L));
        end

        function R = gravity(dG, dS)
            %GRAVITY  An RWBC-only gravity run state with differences dG, dS.
            FR = testSignRobustQuadrants.fr(dG, dS, 1);
            R = struct("scores", struct("measures", "efficiency", "efficiency", struct("FR", FR), ...
                "metrics", "rwbc"));
        end

        function FR = fr(dG, dS, nMetric)
            %FR  Scores of three layers: G_I 0.5, S_I 0.4, every metric and phase alike.
            FR = zeros(3, 4, nMetric, 2);
            FR(:, 2, :, :) = 0.5;
            FR(:, 1, :, :) = 0.5 + repmat(dG, 1, 1, nMetric, 2);
            FR(:, 4, :, :) = 0.4;
            FR(:, 3, :, :) = 0.4 + repmat(dS, 1, 1, nMetric, 2);
        end
    end
end
