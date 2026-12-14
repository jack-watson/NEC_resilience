classdef testCrossSystemShare < matlab.unittest.TestCase
%TESTCROSSSYSTEMSHARE  Within- and cross-system trip shares under both rules of D21.
%
%   results = runtests("tests/testCrossSystemShare.m");
%   table(results)
%   results = runtests("tests/testCrossSystemShare.m", Tag="Regression");
%
%   Checks crossSystemShare.m (tracker row 23):
%     toyByHand           six stations, two of them interchanges that share
%                         no system: shares worked by hand under the
%                         shared-system rule (the default) and under Rev1's
%                         rule, which counts the two interchanges as one
%                         system and a trip from an interchange to a
%                         station of one of its own systems as cross-system
%     onlyConnectedPairs  pairs without a path do not count, whatever the
%                         trips hold there
%     rev1RuleOnRev1Data  on the Rev1 graph with run A's corridor trips
%                         (gmT), the Rev1 rule gives the published 47.6%
%                         within and 52.4% cross (text and Supplementary
%                         Table 3), the shared-system rule 30.4% cross, and
%                         both rules share out the same trips; the July
%                         gravity sweep's shares
%                         (data/gravity_sweep_tables_Jul2026) are logged,
%                         not tested
%
%   rev1RuleOnRev1Data reads run A's workspace
%   (runs/A_efficiency/rev1ref_workspace.mat) from the Rev1 reference store
%   of tracker row 16 (the environment variable NEC_REV1_REFERENCE, default
%   NEC_rev1_reference beside the repository), after checking it against
%   the store's SHA-256 manifest (since tracker row 40). Without the file it
%   is skipped. It carries
%   the test tag Regression: NEC_runTests("regression") runs it, and the
%   default unit suite of NEC_runTests.m the other two. About 10 seconds
%   with the Rev1 data, under a second without.
%
% See also CROSSSYSTEMSHARE, COMPARELENSES.

    properties (SetAccess = private)
        Root      % repository root
    end

    methods (TestClassSetup)
        function setPath(tc)
            %SETPATH  The repository's folders on the path for the class;
            %   tc.Root is the repository root.
            import matlab.unittest.fixtures.PathFixture
            % The root and the folders of necPaths; the fixtures restore the
            % path after the class
            tc.Root = string(fileparts(fileparts(mfilename("fullpath"))));
            tc.applyFixture(PathFixture(tc.Root));
            tc.applyFixture(PathFixture(fullfile(tc.Root, "tests")));    % testRev1Regression.manifestSha
            [~, folders] = necPaths(Add=false);
            tc.applyFixture(PathFixture(folders));
        end
    end

    methods (Test)
        function toyByHand(tc)
            % A: L1, L2; B: L1; C: L2; D: L3; E: L1; F: L3, L4. Links A-B,
            % A-C, C-D, B-E, D-F; one trip between every ordered pair (30).
            names = ["A" "B" "C" "D" "E" "F"];
            G = graph(["A" "A" "C" "B" "D"], ["B" "C" "D" "E" "F"], ones(1, 5), names);
            G.Nodes.layers = {["L1"; "L2"]; "L1"; "L2"; "L3"; "L1"; ["L3"; "L4"]};
            member = logical([1 1 0 0; 1 0 0 0; 0 1 0 0; 0 0 1 0; 1 0 0 0; 0 0 1 1]);
            net = struct("G", G, "member", member);
            T = ones(6) - eye(6);
            % The shared-system rule, reported by default
            cs = crossSystemShare(T, net);
            tc.verifyEqual(cs.reported, "sharedSystem");
            % Shared system: A-B, A-C, A-E, B-E, D-F within (10 ordered trips)
            tc.verifyEqual(cs.table.withinTrips', [10 4]);
            tc.verifyEqual(cs.table.crossTrips', [20 26]);
            tc.verifyEqual(cs.crossShare, 2/3, "AbsTol", 1e-15);
            % Rev1: labels B = E = "L1", A = F = "Multiple systems"
            tc.verifyEqual(cs.labels, ["Multiple systems"; "L1"; "L2"; "L3"; "L1"; "Multiple systems"]);
            % Reported under Rev1's rule: within only A-F and B-E (4 of 30)
            cs1 = crossSystemShare(T, net, "rev1");
            tc.verifyEqual(cs1.crossShare, 26/30, "AbsTol", 1e-15);
            tc.verifyEqual(cs1.withinShare, 4/30, "AbsTol", 1e-15);
        end

        function onlyConnectedPairs(tc)
            % Pairs without a path do not count, whatever T holds there.
            G = graph(["A" "C"], ["B" "D"], [1 1]);
            G.Nodes.layers = {"L1"; "L1"; "L2"; "L2"};
            net = struct("G", G, "member", logical([1 0; 1 0; 0 1; 0 1]));
            T = ones(4) - eye(4);
            % Two linked pairs, each within one system: 4 trips within
            % under both rules; the 8 trips between the pairs have no path
            cs = crossSystemShare(T, net);
            tc.verifyEqual(cs.table.withinTrips', [4 4]);
            tc.verifyEqual(cs.table.crossTrips', [0 0]);
        end
    end

    % The test that reads the Rev1 reference store (test tag Regression)
    methods (Test, TestTags = {'Regression'})
        function rev1RuleOnRev1Data(tc)
            % Run A's corridor trips on the Rev1 graph: the Rev1 rule gives
            % the published 47.6% within and 52.4% cross (main text and
            % Supplementary Table 3, baseline row), the shared-system rule
            % 30.4% cross (ledger, D21). The July gravity sweep's table
            % (run D) gives 47.8% and 52.2% for the same model; its graph
            % carries other edge weights (logged, not tested).
            % Run A's workspace in the Rev1 reference store
            % (NEC_REV1_REFERENCE, default beside the repository), checked
            % against the store's manifest (rel, its path there, with /)
            store = string(getenv("NEC_REV1_REFERENCE"));
            if store == ""
                store = fullfile(fileparts(tc.Root), "NEC_rev1_reference");
            end
            rel = "runs/A_efficiency/rev1ref_workspace.mat";
            wsFile = fullfile(store, rel);
            tc.assumeTrue(isfile(wsFile), "The Rev1 reference store (tracker row 16) is not available.");
            tc.assertEqual(fileSha256(wsFile), testRev1Regression.manifestSha(store, rel), ...
                rel + " fails its SHA-256 check.");
            S = load(wsFile, "gmT");
            % Both rules on the Rev1 graph, reporting Rev1's, over the
            % station pairs at a finite distance on G
            net = loadNetwork(necConfig("rev1"));
            cs = crossSystemShare(S.gmT, net, "rev1", distances(net.G));
            row = cs.table(cs.table.rule == "rev1", :);
            tc.verifyEqual(round(100 * row.withinShare, 1), 47.6);
            tc.verifyEqual(round(100 * row.crossShare, 1), 52.4);
            tc.verifyEqual(cs.crossShare, row.crossShare);
            % The shared-system rule, and the same trips under both rules
            shared = cs.table(cs.table.rule == "sharedSystem", :);
            tc.verifyEqual(round(100 * shared.crossShare, 1), 30.4);
            tc.verifyEqual(row.withinTrips + row.crossTrips, shared.withinTrips + shared.crossTrips, ...
                "RelTol", 1e-12);
            % The July sweep's row of the same model (power law, theta 1.5),
            % logged for comparison
            ref = readtable(fullfile(tc.Root, "data", "gravity_sweep_tables_Jul2026", "systemShareTbl.csv"), ...
                TextType="string");
            r = ref(ref.deterrence == "power" & abs(ref.theta - 1.5) < 1e-12, :);
            tc.log(matlab.unittest.Verbosity.Terse, sprintf( ...
                "Rev1 rule on run A's trips: within %.6f, cross %.6f; July sweep table: within %.6f, cross %.6f", ...
                row.withinShare, row.crossShare, r.withinSystemShare, r.crossSystemShare));
        end
    end
end
