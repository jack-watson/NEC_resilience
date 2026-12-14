classdef testNecSetup < matlab.unittest.TestCase
%TESTNECSETUP  Configuration, names, path set-up, network loading and run storage.
%
%   results = runtests("tests/testNecSetup.m");
%   table(results)
%
%   Checks the pieces that tracker row 18 added around the pipeline steps:
%     necConfig    both presets, overrides by name, and its errors
%     necNames     the 15 layers and 6 metrics in their canonical order
%     necPaths     the code folders and none of the folders that stay off
%                  the path (tests, data, results, .git, provenance/ unless
%                  Provenance=true, and the DomiRank port's +domirank, tests
%                  and examples: the package is found through its parent
%                  folder, tracker row 31); and no shadowing: which -all
%                  finds exactly one copy of every function and script in
%                  them
%     steps        each step refuses, with its own error identifier,
%                  settings it does not know (representations, rules,
%                  forms, measures, removal modes and options, among them
%                  DomiRank's, row 31, and the experiment runner's gravity
%                  and ridership options, row 35) and settings it cannot
%                  use: tau > 0 and layer-only removal on G (they need the
%                  PEG), a network loaded under another ridership rule,
%                  accessibility without trips, random ties without
%                  permutations, zero significant digits, a giant-component
%                  denominator that is not built (D33) and a negative
%                  epsilon. The test's name dates from row 18, when the
%                  settings it tried were those that later rows built.
%     loadNetwork  the Rev1 graph (21 June 2026) and the graph of 4 November
%                  2026: station counts, layers, weights, ridership; N0 is
%                  the station count of the intact graph (tracker row 19)
%     saveRun, loadRun  a round trip, and the checksum check
%   The tests read only files that git tracks (the graph files in data/)
%   and write only to a temporary folder: they need no environment
%   variable, saved run or reference store. About 10 seconds. The tier 1
%   regression against Rev1 is testRev1Regression.m.
%
% See also NECCONFIG, NECNAMES, NECPATHS, LOADNETWORK, SAVERUN, LOADRUN.

    properties (SetAccess = private)
        Root      % repository root
        Folders   % necPaths folders
    end

    methods (TestClassSetup)
        function setPath(tc)
            % The repository root and its code folders (necPaths), on the
            % path while the tests run
            import matlab.unittest.fixtures.PathFixture
            tc.Root = string(fileparts(fileparts(mfilename("fullpath"))));
            tc.applyFixture(PathFixture(tc.Root));
            [~, tc.Folders] = necPaths(Add=false);
            tc.applyFixture(PathFixture(tc.Folders));
        end
    end

    methods (Test)
        % --- necConfig --------------------------------------------------------
        function presetsHaveTheSameFields(tc)
            % Both presets set the same fields, nested ones included; rev2 is
            % the default preset
            tc.verifyEqual(testNecSetup.fieldPaths(necConfig("rev1")), ...
                testNecSetup.fieldPaths(necConfig("rev2")));
            tc.verifyEqual(necConfig().preset, "rev2");
        end

        function rev1Preset(tc)
            % The settings of the rev1 preset, which reproduces Rev1 bit for bit
            c = necConfig("rev1");
            tc.verifyEqual(c.graphFile, "data/BosWash_graph_21Jun2026.mat");
            tc.verifyEqual([c.representation, c.edgeWeights, c.efficiencyWeights], ...
                ["G", "segment", "haversine"]);
            tc.verifyEqual(c.tau, 0);
            tc.verifyEqual(c.ridership, struct("connected", "sum", "layerMissing", 1, ...
                "layerMissingRule", "nan"));
            tc.verifyEqual(c.gravity, struct("form", "power", "alpha", 1.5, ...
                "doublyConstrained", true, "tol", 1e-8, "maxIter", 30000, "scale", NaN, ...
                "layerScale", "localMedian", "firstStage", "none"));   % row 35
            tc.verifyEqual(c.ranking, struct("significantDigits", Inf, "ties", "index", ...
                "permutations", 0, "seed", 0));
            tc.verifyEqual([c.domirank.adjacency, c.removal, c.performance, c.gccDenominator, ...
                c.crossSystemShare, c.reporting, c.epsilon], ...
                ["weighted", "station", "efficiency", "intact", "rev1", "meanPercent", "none"]);
            tc.verifyEqual(c.topk, struct("k", 10, "p", [], "floor", []));
            tc.verifyEqual(c.domirank, testNecSetup.domirankSettings("weighted", "iterative", "port"));
            tc.verifyEqual(c.epsilonValue, 0);
            tc.verifyTrue(c.benefitCost);
            tc.verifyFalse(c.parallel);
            tc.verifyEqual(c.outputs, struct("donut", "rev1"));
        end

        function rev2Preset(tc)
            % The settings of the rev2 preset, the revised analysis
            c = necConfig("rev2");
            tc.verifyEqual(c.graphFile, "data/BosWash_graph_04Nov2026.mat");
            tc.verifyEqual([c.representation, c.efficiencyWeights], ["PEG", "segment"]);
            tc.verifyEqual(c.ranking, struct("significantDigits", 12, "ties", "random", ...
                "permutations", 100, "seed", 1));    % D19 with 100 permutations (D35)
            tc.verifyEqual(c.domirank, testNecSetup.domirankSettings("binary", "analytical", "rounded"));   % D22, D34, D37
            tc.verifyEqual(c.performance, ["efficiency", "gcc", "accessibility"]);
            tc.verifyEqual([c.gccDenominator, c.crossSystemShare, c.reporting, c.epsilon], ...
                ["intact", "sharedSystem", "absoluteFirst", "twiceMaxGravityChange"]);
            tc.verifyTrue(isnan(c.epsilonValue), "The band is computed in tracker row 45 (D28).");
            tc.verifyEqual(necConfig("rev2", "epsilonValue", [0.005 0.01]).epsilonValue, [0.005 0.01]);
            tc.verifyTrue(c.parallel);
            tc.verifyEqual(c.gravity, necConfig("rev1").gravity);   % the Rev1 model (row 35)
            tc.verifyEqual(c.ridership, necConfig("rev1").ridership);
            tc.verifyEqual(c.topk, struct("k", [5 10 20], "p", [0.05 0.10 0.20], ...
                "floor", 3));
            tc.verifyFalse(c.benefitCost);
            tc.verifyEqual(c.outputs, struct("donut", "layers"));
        end

        function overridesByName(tc)
            % Settings overridden by name, nested ones by dotted names
            c = necConfig("rev1", "performance", 'gcc', "gravity.alpha", 2, "benefitCost", 0);
            tc.verifyEqual(c.performance, "gcc");     % text is stored as a string
            tc.verifyEqual(c.gravity.alpha, 2);
            tc.verifyEqual(c.benefitCost, false);     % logical stays logical
            tc.verifyEqual(c.preset, "rev1");
            c = necConfig("rev1", "performance", ["efficiency" "gcc"]);
            tc.verifyEqual(c.performance, ["efficiency", "gcc"]);   % several measures (row 20)
        end

        function configErrors(tc)
            % An unknown preset or name, a name without a value, and values of
            % the wrong type
            tc.verifyError(@() necConfig("rev3"), "necConfig:preset");
            tc.verifyError(@() necConfig("rev1", "nonsense", 1), "necConfig:unknownName");
            tc.verifyError(@() necConfig("rev1", "gravity.beta", 1), "necConfig:unknownName");
            tc.verifyError(@() necConfig("rev1", "tau"), "necConfig:pairs");
            tc.verifyError(@() necConfig("rev1", "tau", "two"), "necConfig:type");
            tc.verifyError(@() necConfig("rev1", "graphFile", 3), "necConfig:type");
        end

        % --- necNames ---------------------------------------------------------
        function layerAndMetricNames(tc)
            % The 15 layers and the six metrics: keys, names, labels, orders
            n = necNames();
            L = n.layers;
            tc.verifyEqual(height(L), 15);
            tc.verifyEqual(numel(unique(L.key)), 15);
            tc.verifyEqual(L.key, L.scale + "|" + L.system);
            tc.verifyEqual(L.rshpVar, "rshp_" + L.short);
            tc.verifyEqual(unique(L.scale).', ["Commuter", "National", "Urban"]);
            tc.verifyEqual(numel(unique(L.tableName)), 15);
            tc.verifyEqual(sort(n.order.table1), 1:15);     % a permutation (row 22)
            tc.verifyEqual(L.scaleLabel(n.order.table1(1:7)).', ["Intercity", repmat("Urban", 1, 6)]);
            tc.verifyEqual(sort(n.order.rev1), 1:15);
            M = n.metrics;
            tc.verifyEqual(M.name.', ["degree", "closeness", "efficiencyDelta", ...
                "betweenness", "rwbc", "domirank"]);
            tc.verifyEqual(M.label.', ["Degree", "Closeness", "Efficiency", ...
                "Betweenness", "Betweenness (weighted)", "DomiRank"]);
            tc.verifyEqual(M.abbrev.', ["Degree", "Closeness", "Efficiency", ...
                "Betweenness", "RWBC", "DomiRank"]);   % the top-k tables (row 21)
        end

        % --- necPaths ---------------------------------------------------------
        function pathFolders(tc)
            % The root first, then every code folder; none of the folders that
            % stay off the analysis path; the DomiRank package; provenance/
            % last when asked for
            [root, folders] = necPaths(Add=false);
            tc.verifyEqual(root, tc.Root);
            tc.verifyEqual(folders(1), root);
            tc.verifyTrue(all(isfolder(folders)));
            rel = replace(erase(folders(2:end), root + filesep), filesep, "/");
            tc.verifyEqual(setdiff(["config", "pipeline", "network", "demand", "metrics", ...
                "stress", "scores", "outputs", "outputs/inspection", "plotting", ...
                "external/DomiRank"], rel), ...
                strings(1, 0), "A code folder is missing from necPaths.");
            tc.verifyEmpty(intersect(rel, ["tests", "tests/fixtures", "data", "results", ".git", "provenance", ...
                "external/DomiRank/+domirank", "external/DomiRank/tests", ...
                "external/DomiRank/examples"]), ...
                "necPaths adds a folder that must stay off the analysis path.");
            % The DomiRank port is the package +domirank (tracker row 31)
            tc.verifyEqual(string(which("domirank.domirank")), ...
                fullfile(root, "external", "DomiRank", "+domirank", "domirank.m"));
            [~, withProv] = necPaths(Add=false, Provenance=true);
            tc.verifyEqual(withProv(end), fullfile(root, "provenance"));
        end

        function noShadowing(tc)
            % Every function and script in the necPaths folders is found once,
            % in its own file: no NEC file shadows a MATLAB function or another
            % NEC file (Contents.m files are skipped).
            bad = strings(0, 1);
            for f = tc.Folders
                d = dir(fullfile(f, "*.m"));
                for i = 1:numel(d)
                    name = erase(string(d(i).name), ".m");
                    if name == "Contents"
                        continue
                    end
                    w = string(which(char(name), "-all"));
                    if numel(w) ~= 1 || ~strcmpi(w, fullfile(f, d(i).name))
                        bad(end + 1, 1) = name + ": " + strjoin(w, " | "); %#ok<AGROW>
                    end
                end
            end
            tc.verifyEqual(bad, strings(0, 1), "which -all finds these names more than once.");
        end

        % --- Steps refuse settings they do not know or cannot use -------------
        function stepsRefuseUnbuiltSettings(tc)
            % An unknown representation, and tau > 0 on G (it needs the PEG)
            tc.verifyError(@() buildRepresentation(struct(), necConfig("rev1", "representation", "L")), ...
                "buildRepresentation:unknown");
            tc.verifyError(@() buildRepresentation(struct(), necConfig("rev1", "tau", 2)), ...
                "buildRepresentation:tau");
            % Connected ridership (tracker row 27): a network loaded under
            % another rule, and an unknown rule
            tc.verifyError(@() tripDemand(struct(), struct(), ...
                necConfig("rev1", "ridership.connected", "largest")), "tripDemand:ridership");
            tc.verifyError(@() loadNetwork(necConfig("rev2", "ridership.connected", "half")), ...
                "ridershipVectors:rule");
            % Station metrics on an unknown representation
            tc.verifyError(@() stationMetrics(struct("rep", struct("kind", "L")), ...
                necConfig("rev1")), "stationMetrics:representation");
            % DomiRank settings (tracker row 31)
            tc.verifyError(@() domirankStation(graph(1, 2), struct("adjacency", "distance")), ...
                "domirankStation:setting");
            tc.verifyError(@() domirankStation(graph(1, 2), necConfig("rev2", "domirank.solver", "newton").domirank), ...
                "domirankStation:setting");
            % Ranking (tracker row 23)
            tc.verifyError(@() rankStations(struct(), necConfig("rev1", "ranking.ties", "random")), ...
                "rankStations:permutations");
            tc.verifyError(@() rankStations(struct(), necConfig("rev1", "ranking.ties", "first")), ...
                "rankStations:ties");
            tc.verifyError(@() rankStations(struct(), necConfig("rev1", "ranking.significantDigits", 0)), ...
                "rankStations:digits");
            % An unknown deterrence form (gravityOD.m builds the power and
            % exponential forms; tracker row 35)
            tc.verifyError(@() gravityOD(ones(2) - eye(2), [1; 1], struct("form", "gaussian")), ...
                "gravityOD:form");
            % Gravity and ridership options of the experiment runner (tracker
            % row 35); net passes tripDemand's ridership check under the rev1
            % rule ("sum"), so that the checks of the options are reached
            net = struct("ridership", struct("rule", "sum"));
            tc.verifyError(@() tripDemand(net, struct(), necConfig("rev1", "gravity.layerScale", "global")), ...
                "tripDemand:layerScale");
            tc.verifyError(@() tripDemand(net, struct(), necConfig("rev1", "gravity.firstStage", "segment")), ...
                "tripDemand:firstStage");
            tc.verifyError(@() tripDemand(net, struct(), necConfig("rev1", "ridership.layerMissingRule", "zero")), ...
                "tripDemand:layerMissingRule");
            % Stress tests (tracker rows 20 and 28-30): an unknown measure,
            % accessibility without the run's trips, an unknown removal mode
            tc.verifyError(@() performanceMeasures("throughput"), "performanceMeasures:unknown");
            tc.verifyError(@() runStressTests(struct("rep", struct("kind", "G")), ...
                necConfig("rev1", "performance", "accessibility")), "runStressTests:trips");
            tc.verifyError(@() runStressTests(struct("rep", struct("kind", "G")), ...
                necConfig("rev1", "removal", "layerOnly")), "runStressTests:removal");
            % Layer-only removal needs the PEG (tracker rows 24-25)
            tc.verifyError(@() runStressTests(struct("rep", struct("kind", "G")), ...
                necConfig("rev1", "removal", "layer")), "runStressTests:removal");
            % Unknown representations and rules, a giant-component denominator
            % that is not built (D33) and a negative epsilon (tracker rows 20,
            % 23 and 28-30)
            tc.verifyError(@() runStressTests(struct("rep", struct("kind", "L")), ...
                necConfig("rev1")), "runStressTests:representation");
            tc.verifyError(@() performanceMeasures("gcc", "L"), "performanceMeasures:representation");
            tc.verifyError(@() runStressTests(struct("rep", struct("kind", "G")), ...
                necConfig("rev1", "gccDenominator", "stations")), "runStressTests:gccDenominator");
            tc.verifyError(@() crossSystemShare(zeros(2), struct(), "both"), "crossSystemShare:rule");
            tc.verifyError(@() compareLenses(struct(), necConfig("rev2", "reporting", "medianFirst")), ...
                "compareLenses:reporting");
            tc.verifyError(@() quadrantCounts(struct("measures", strings(1, 0)), table(), -1), ...
                "quadrantCounts:epsilon");
        end

        % --- loadNetwork ------------------------------------------------------
        function rev1Graph(tc)
            % The Rev1 graph of 21 June 2026, loaded under the rev1 preset
            net = loadNetwork(necConfig("rev1"));
            tc.verifyEqual(net.N0, 1659);
            tc.verifyEmpty(net.fieldsMatchLayers, "The Rev1 graph has no layer lists.");
            testNecSetup.checkNetwork(tc, net);
            % Rev1 as run: the efficiency loss used the loader's haversine weights.
            tc.verifyEqual(net.Geff.Edges.Weight, net.Ghav.Edges.Weight);
            tc.verifyEqual(sum(net.member, "all"), 1769);    % platforms of the PEG (tracker row 2)
            tc.verifyEqual(nnz(sum(net.member, 2) >= 2), 88);  % interchanges
        end

        function graphOf4November(tc)
            % The graph of 4 November 2026, loaded under the rev2 preset
            net = loadNetwork(necConfig("rev2"));
            tc.verifyEqual(net.N0, 1641);
            tc.verifyEqual(numedges(net.G), 1797);
            tc.verifyTrue(net.fieldsMatchLayers, ...
                "Scale and system fields must name the scales and systems of each station's layers.");
            testNecSetup.checkNetwork(tc, net);
            tc.verifyEqual(net.Geff.Edges.Weight, net.G.Edges.Weight);   % segment lengths (D18)
            tc.verifyEqual(sum(net.member, "all"), 1758);
            tc.verifyEqual(nnz(sum(net.member, 2) >= 2), 96);
        end

        % --- saveRun and loadRun ----------------------------------------------
        function saveAndLoadRun(tc)
            % A toy run state saved to a temporary folder and loaded back
            import matlab.unittest.fixtures.TemporaryFolderFixture
            tmp = tc.applyFixture(TemporaryFolderFixture);
            R = struct();
            R.cfg = necConfig("rev1", "paths.results", string(tmp.Folder));
            R.net = struct("file", fullfile(tc.Root, "data", "BosWash_graph_21Jun2026.mat"));
            R.timings = struct("total", 1.5);
            R.payload = magic(4);
            m = saveRun(R, RunId="roundTrip");
            runDir = fullfile(string(tmp.Folder), "roundTrip");
            tc.verifyEqual(m.runDir, runDir);
            tc.verifyTrue(isfile(fullfile(runDir, "manifest.json")));
            tc.verifyEqual(m.graphSha256, fileSha256(R.net.file));
            tc.verifyEqual(m.preset, "rev1");
            [R2, m2] = loadRun(runDir);
            tc.verifyEqual(R2.payload, R.payload);
            tc.verifyEqual(string(m2.files.sha256), m.files.sha256);
            % A second save under the same run id is refused
            tc.verifyError(@() saveRun(R, RunId="roundTrip"), "saveRun:exists");
            % A run.mat changed after saving no longer matches its manifest.
            S = load(fullfile(runDir, "run.mat"));
            S.R.payload(1) = 0;
            save(fullfile(runDir, "run.mat"), "-struct", "S", "-v7.3");
            tc.verifyError(@() loadRun(runDir), "loadRun:checksum");
        end
    end

    methods (Static)
        function checkNetwork(tc, net)
            %CHECKNETWORK  Consistency of the network part of the run state.
            %   CHECKNETWORK(tc, net) verifies, in the test case tc, the
            %   network net of loadNetwork.m: N0 stations in G, link weights
            %   of segment lengths rescaled to [1, 2], the "sum" ridership
            %   rule (D17), and for each of the 15 layers its stations, their
            %   membership and their ridership; every station in a layer.
            G = net.G;
            L = net.layers;
            tc.verifyEqual(numnodes(G), net.N0);
            tc.verifyEqual(numel(net.S), 15);
            tc.verifyEqual(height(L), 15);
            tc.verifyEqual(G.Edges.Weight, rescale(G.Edges.segment_km, 1, 2));
            tc.verifyEqual(net.rshp, double(G.Nodes.rshp));          % "sum" (D17)
            tc.verifyEqual(net.ridership.rule, "sum");
            tc.verifyEqual(net.ridership.nChanged, 0);
            tc.verifyEqual(size(net.member), [net.N0, 15]);
            for k = 1:15
                idx = net.stationIdx{k};
                tc.verifyTrue(issorted(idx) && numel(unique(idx)) == numel(idx));
                tc.verifyEqual(string(net.S{k}.Nodes.Name), string(G.Nodes.Name(idx)));
                tc.verifyEqual(find(net.member(:, k)), idx(:));
                tc.verifyEqual(L.nStations(k), numnodes(net.S{k}));
                tc.verifyEqual(net.rshpLayer{k}, double(net.S{k}.Nodes.(L.rshpVar(k))));
            end
            tc.verifyTrue(all(any(net.member, 2)), "Every station belongs to a layer.");
        end

        function s = domirankSettings(adjacency, solver, search)
            %DOMIRANKSETTINGS  cfg.domirank of a preset: Rev1's sigma grid,
            %   objective and Euler settings in both (D22, D34, D37).
            %   s = DOMIRANKSETTINGS(adjacency, solver, search) is the struct
            %   expected for the given adjacency, solver and sigma search.
            s = struct("adjacency", adjacency, "solver", solver, "bound", "lambdaMin", ...
                "gridIntervals", 100, "gridStart", 1e-6, "gridSafety", 0.9999, "sampling", 0, ...
                "objective", "sum", "search", search, "dt", 0.1, "epsilon", 1e-5, "maxIter", 1000, ...
                "checkStep", 10);
        end

        function p = fieldPaths(s, prefix)
            %FIELDPATHS  Sorted dotted names of the leaves of a nested struct.
            %   p = FIELDPATHS(s) is a sorted string column: the names of the
            %   fields of s that are not scalar structs, and recursively those
            %   of its scalar struct fields, as "a.b.c". FIELDPATHS(s, prefix)
            %   puts prefix before each name (default "").
            if nargin < 2, prefix = ""; end
            p = strings(0, 1);
            for f = string(fieldnames(s)).'
                q = prefix + f;
                if isstruct(s.(f)) && isscalar(s.(f))
                    p = [p; testNecSetup.fieldPaths(s.(f), q + ".")]; %#ok<AGROW>
                else
                    p(end + 1, 1) = q; %#ok<AGROW>
                end
            end
            p = sort(p);
        end
    end
end
