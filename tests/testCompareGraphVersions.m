classdef testCompareGraphVersions < matlab.unittest.TestCase
%TESTCOMPAREGRAPHVERSIONS  compareGraphVersions.m on a saved run (tracker row 44).
%
%   results = runtests("tests/testCompareGraphVersions.m");
%   results = runtests("tests/testCompareGraphVersions.m", Tag="Regression");
%
%   The tests:
%     sameRunTwice   the saved rev2 check run of tracker row 31
%                    (results/rev2_20261106T204838, the 4 Nov graph, 3
%                    permutations) as two "versions": every step change is
%                    zero, the rankings of the two versions agree on every
%                    station (Spearman 1 for the metrics that vary, 1,641
%                    stations matched in the connected lens per metric), and
%                    the versions table holds the run's N0 and graph
%     tooFewRuns     one run is refused (compareGraphVersions:runs)
%   sameRunTwice reads the saved run and carries the tag Regression
%   (NEC_runTests("regression")); it is skipped where the run is missing.
%   About a minute.
%
% See also COMPAREGRAPHVERSIONS, COMPARECONFIGURATIONS.

    properties (SetAccess = private)
        Root    % repository root
    end

    methods (TestClassSetup)
        function setUp(tc)
            %SETUP  The repository's code folders on the path for the class.
            import matlab.unittest.fixtures.PathFixture
            tc.Root = string(fileparts(fileparts(mfilename("fullpath"))));
            tc.applyFixture(PathFixture(tc.Root));
            [~, folders] = necPaths(Add=false);
            tc.applyFixture(PathFixture(folders));
        end
    end

    methods (Test)
        function tooFewRuns(tc)
            tc.verifyError(@() compareGraphVersions("x"), "compareGraphVersions:runs");
        end
    end

    methods (Test, TestTags = {'Regression'})
        function sameRunTwice(tc)
            f = fullfile(tc.Root, "results", "rev2_20261106T204838");
            tc.assumeTrue(isfile(fullfile(f, "run.mat")), "The saved check run of tracker row 31 is missing.");
            R = loadRun(f);
            A = compareGraphVersions({R, R});
            tc.verifyEqual(A.versions.N0, [1641; 1641]);
            tc.verifyEqual(A.versions.graphFile, repmat(string(R.cfg.graphFile), 2, 1));
            tc.verifyEqual(A.steps.change, zeros(height(A.steps), 1));
            tc.verifyEqual(height(A.topk), 12);
            con = A.rankings(A.rankings.lens == "connected", :);
            tc.verifyEqual(con.nMatched, repmat(sum(sum(R.net.member)), height(con), 1));
            tc.verifyEqual(A.rankings.spearman, ones(height(A.rankings), 1), "AbsTol", 1e-12);
        end
    end
end
