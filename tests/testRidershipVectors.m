classdef testRidershipVectors < matlab.unittest.TestCase
%TESTRIDERSHIPVECTORS  Connected-lens ridership rules "sum" and "largest" (D17; tracker row 27).
%
%   results = runtests("tests/testRidershipVectors.m");
%   table(results)
%
%   Checks ridershipVectors.m and its use in loadNetwork.m and tripDemand.m
%   under the two connected-lens rules of D17: "sum", each station's total
%   (G.Nodes.rshp), and "largest", the complete-overlap bound, which gives
%   each multi-system station its largest system value. The tests:
%     toyRules          on a six-station toy: "sum" returns G.Nodes.rshp
%                       exactly; "largest" gives each multi-system station
%                       its largest system value and leaves single-system
%                       stations (even one whose total differs from its
%                       column) and a multi-system station with one value
%                       unchanged; the totals and the station table
%     toyTrips          tripDemand.m on the toy: the corridor trips under
%                       "sum" are gravityOD's on G.Nodes.rshp bit for bit,
%                       under "largest" gravityOD's on the bound, with each
%                       station producing its bound (doubly constrained);
%                       the layer trips are identical under both rules
%     graphOf4November  the 4 Nov graph: 96 multi-system stations, 95
%                       changed (Pennsauken has one value), 178,169,041
%                       boardings removed (6.67%), and three stations
%                       checked by hand against the graph's system columns:
%                       Penn Station NYC, 30th St and Union Station DC; the
%                       isolated lens and the single-system stations are
%                       the same under both rules
%     rev1GraphRefused  the Rev1 graph's totals are not the sums of their
%                       system values, so "largest" is refused there
%     errors            an unknown rule, or more than one; tripDemand on a
%                       network whose connected ridership follows another
%                       rule, or has none (the bare toy)
%   The tests read only the toy and graph files of data/ that git tracks
%   (BosWash_graph_04Nov2026.mat, and BosWash_graph_21Jun2026.mat through
%   the rev1 preset), so the class is untagged and in the default unit
%   suite of NEC_runTests.m. About 20 seconds.
%
% See also RIDERSHIPVECTORS, LOADNETWORK, TRIPDEMAND.

    methods (TestClassSetup)
        function setPath(tc)
            % The repository root and the NEC code folders on the path
            % while the class runs (necPaths.m)
            import matlab.unittest.fixtures.PathFixture
            root = string(fileparts(fileparts(mfilename("fullpath"))));
            tc.applyFixture(PathFixture(root));
            [~, folders] = necPaths(Add=false);
            tc.applyFixture(PathFixture(folders));
        end
    end

    methods (Test)
        function toyRules(tc)
            net = testRidershipVectors.toy();
            % "sum": the station totals, unchanged; X, Y and Z are
            % multi-system, Z with a value for one system only
            [r, info] = ridershipVectors(net, "sum");
            tc.verifyTrue(isequal(r, double(net.G.Nodes.rshp)), "sum must return the station totals exactly.");
            tc.verifyEqual([info.nMultiSystem, info.nChanged, info.nOneValue], [3 0 1]);
            tc.verifyEqual(info.removed, 0);
            % "largest": X and Y take their largest system value (B's); Z,
            % with one value, and the single-system stations keep their
            % totals
            [r, info] = ridershipVectors(net, "largest");
            %         a    X     Y   Z   b   lone
            want = [10; 50; 40; 30; 5; 70];
            tc.verifyEqual(r, want);
            tc.verifyEqual([info.nMultiSystem, info.nChanged, info.nOneValue], [3 2 1]);
            % The totals: 255 in all, of which the bound removes 30 at X
            % and 20 at Y
            tc.verifyEqual(info.totalSum, 10 + 80 + 60 + 30 + 5 + 70);
            tc.verifyEqual(info.removed, 30 + 20);
            tc.verifyEqual(info.removedShare, 50 / 255, "AbsTol", 1e-15);
            % The station table: one row per multi-system station
            S = info.stations;
            tc.verifyEqual(S.name, ["X"; "Y"; "Z"]);
            tc.verifyEqual(S.systems, ["A | B"; "A | B | C"; "B | C"]);
            tc.verifyEqual(S.values, ["30 | 50"; "15 | 40 | 5"; "30 | no value"]);
            tc.verifyEqual(S.largestSystem, ["B"; "B"; "B"]);
            tc.verifyEqual(S.removed, [30; 20; 0]);
        end

        function toyTrips(tc)
            net = testRidershipVectors.toy();
            % The representation of G (buildRepresentation.m): the station
            % distances of G and of each layer
            rep = struct("kind", "G", "tau", 0, "D", distances(net.G), ...
                "layerD", {cellfun(@distances, net.S, "UniformOutput", false)});
            % The rev1 preset under each rule; the toy with each rule's
            % ridership, as loadNetwork.m sets it; the trips of each
            cfgS = necConfig("rev1");
            cfgL = necConfig("rev1", "ridership.connected", "largest");
            netS = net;
            [netS.rshp, netS.ridership] = ridershipVectors(net, "sum");
            netL = net;
            [netL.rshp, netL.ridership] = ridershipVectors(net, "largest");
            odS = tripDemand(netS, rep, cfgS);
            odL = tripDemand(netL, rep, cfgL);
            % The corridor trips: the gravity model on each rule's
            % ridership, bit for bit, labelled with the rule; the two
            % differ
            tc.verifyTrue(isequal(odS.corridor.T, gravityOD(rep.D, double(net.G.Nodes.rshp), cfgS.gravity)));
            tc.verifyTrue(isequal(odL.corridor.T, gravityOD(rep.D, netL.rshp, cfgL.gravity)));
            tc.verifyEqual([odS.corridor.ridership, odL.corridor.ridership], ["sum", "largest"]);
            tc.verifyFalse(isequal(odS.corridor.T, odL.corridor.T));
            tc.verifyEqual(sum(odL.corridor.T, 2), netL.rshp, "AbsTol", 2e-8 * sum(netL.rshp), ...
                "Doubly constrained: each station produces its ridership.");
            % The layer trips do not depend on the connected-lens rule
            for k = 1:numel(net.S)
                tc.verifyTrue(isequal(odS.layer(k).T, odL.layer(k).T), sprintf("Layer %d trips changed.", k));
            end
        end

        function graphOf4November(tc)
            % The 4 Nov graph under the rev2 preset with the bound
            net = loadNetwork(necConfig("rev2", "ridership.connected", "largest"));
            info = net.ridership;
            tc.verifyEqual(info.rule, "largest");
            tc.verifyEqual([info.nMultiSystem, info.nChanged, info.nOneValue], [96 95 1]);
            tc.verifyEqual(info.totalSum, 2669278580, "AbsTol", 0.5);    % 2,669,278,579.70
            tc.verifyEqual(info.removed, 178169041, "AbsTol", 0.5);      % 178,169,041.18
            tc.verifyEqual(round(100 * info.removedShare, 2), 6.67);
            % Each multi-system total is the sum of its system values (to
            % rounding); one such station has fewer than two values
            tc.verifyLessThan(info.maxRelMismatch, 1e-14);
            tc.verifyEqual(info.stations.name(info.stations.nValues < 2), "Pennsauken");
            % By hand, from the graph's system columns (G.Nodes.rshp_<code>)
            B = load(fullfile(necPaths(Add=false), "data", "BosWash_graph_04Nov2026.mat"), "G");
            V = B.G.Nodes;
            hand = {"Penn Station NYC", ["rshp_LIRR", "rshp_NJT", "rshp_Amtrak", "rshp_NYC"]; ...
                    "30th St", ["rshp_NJT", "rshp_SEPTAReg", "rshp_Amtrak", "rshp_SEPTAMetro"]; ...
                    "Union Station, Washington, DC", ["rshp_MARC", "rshp_VRE", "rshp_Amtrak", "rshp_WMATA"]};
            for q = 1:size(hand, 1)
                % The station's bound is its largest system value, its
                % total their sum, and the table's removed value the
                % difference
                i = find(string(V.Name) == hand{q, 1});
                tc.assertNumElements(i, 1);
                v = arrayfun(@(c) double(V.(c)(i)), hand{q, 2});
                tc.verifyEqual(net.rshp(i), max(v), hand{q, 1} + ": not the largest system value");
                tc.verifyEqual(double(V.rshp(i)), sum(v), "RelTol", 1e-14, hand{q, 1} + ": total is not the sum");
                row = info.stations(info.stations.name == hand{q, 1}, :);
                tc.verifyEqual(row.removed, double(V.rshp(i)) - max(v), "AbsTol", 1e-6);
            end
            % The isolated lens is the same under both rules.
            netS = loadNetwork(necConfig("rev2"));
            tc.verifyTrue(isequaln(net.rshpLayer, netS.rshpLayer));
            % Under "sum" the vector is the station totals, and the
            % single-system stations agree between the rules
            tc.verifyTrue(isequal(netS.rshp, double(netS.G.Nodes.rshp)));
            single = sum(net.member, 2) < 2;
            tc.verifyTrue(isequal(net.rshp(single), netS.rshp(single)), "A single-system station changed.");
        end

        function rev1GraphRefused(tc)
            % The Rev1 graph loads under "sum"; its totals are far from the
            % sums of their system values, so "largest" is refused,
            % directly and through loadNetwork.m
            net = loadNetwork(necConfig("rev1"));
            tc.verifyEqual(net.ridership.rule, "sum");
            tc.verifyGreaterThan(net.ridership.maxRelMismatch, 0.5);
            tc.verifyError(@() ridershipVectors(net, "largest"), "ridershipVectors:inconsistent");
            tc.verifyError(@() loadNetwork(necConfig("rev1", "ridership.connected", "largest")), ...
                "ridershipVectors:inconsistent");
        end

        function errors(tc)
            net = testRidershipVectors.toy();
            % An unknown rule, or more than one
            tc.verifyError(@() ridershipVectors(net, "half"), "ridershipVectors:rule");
            tc.verifyError(@() ridershipVectors(net, ["sum", "largest"]), "ridershipVectors:rule");
            % tripDemand refuses a network whose connected ridership
            % follows another rule than the configuration's, or has none
            % (the bare toy)
            netS = net;
            [netS.rshp, netS.ridership] = ridershipVectors(net, "sum");
            rep = struct("kind", "G", "tau", 0, "D", distances(net.G), ...
                "layerD", {cellfun(@distances, net.S, "UniformOutput", false)});
            tc.verifyError(@() tripDemand(netS, rep, necConfig("rev1", "ridership.connected", "largest")), ...
                "tripDemand:ridership");
            tc.verifyError(@() tripDemand(net, rep, necConfig("rev1")), "tripDemand:ridership");
        end
    end

    methods (Static)
        function net = toy()
            %TOY  Six stations and three systems: X (A, B), Y (A, B, C) and
            %   Z (B, C, with no value for C) are multi-system; a, b and lone
            %   are single-system, and lone's total (70) differs from its
            %   column (60), which "largest" must not touch.
            %   net = testRidershipVectors.toy() returns the fields of the
            %   network step that ridershipVectors.m and tripDemand.m read:
            %   G (Name, rshp), S, stationIdx, rshpLayer, layers (short)
            %   and N0.
            names = ["a"; "X"; "Y"; "Z"; "b"; "lone"];
            rshp = [10; 80; 60; 30; 5; 70];
            % G: the station totals and the links a-X, X-Y, Y-Z, Y-lone,
            % Z-b and b-lone
            G = graph([1 2 3 3 4 5], [2 3 4 6 5 6], [1 1.5 1 2 1 1.25], ...
                table(cellstr(names), rshp, 'VariableNames', {'Name', 'rshp'}));
            % Each system's stations, its values there (NaN: none) and its
            % layer subgraph
            idx = {[1 2 3].', [2 3 4 5].', [3 4 6].'};
            vals = {[10 30 15].', [50 40 30 5].', [5 NaN 60].'};
            S = cell(3, 1);
            for k = 1:3
                S{k} = subgraph(G, idx{k});
            end
            % The system codes, and the network struct
            layers = table(["A"; "B"; "C"], VariableNames="short");
            net = struct("G", G, "S", {S}, "stationIdx", {idx(:)}, "rshpLayer", {vals(:)}, ...
                "layers", layers, "N0", numnodes(G));
        end
    end
end
