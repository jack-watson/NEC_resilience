classdef testStressTests < matlab.unittest.TestCase
%TESTSTRESSTESTS  Stress tests and scores on small toy networks (tracker rows 20 and 23).
%
%   results = runtests("tests/testStressTests.m");
%   table(results)
%
%   The corridor G is the path a-b-c-d-e with unit weights; its one layer S
%   is the path a-b-c. Every metric removes the layer's stations in the
%   connected order a, b, c and in the isolated order c, b, a, and restores
%   them in the same order. On this toy, under the rev1 preset with both
%   performance measures (Rev1's engine), the tests check
%     curveLayout          the layout of runStressTests.m's curves
%     giantComponentByHand  the giant component against values worked by
%                          hand
%     statesOfEachCurve    the states of each curve (the station sets of G
%                          and S after every removal and restoration):
%                          efficiency against all-pairs distances and the
%                          giant component, on the graphs of the stations
%                          present, built here
%     measuresRunAloneOrTogether  measures run together give, bit for
%                          bit, the curves they give alone
%     gccAsRev1            performanceMeasures("gcc") against Rev1's
%                          gcc_size.m on every state (a local function of
%                          this file since tracker row 37, D48)
%     scoresByHand         resilienceScores.m: rho_r, D_f and lambda_r
%                          against values worked by hand
%     rev1CallOfScores     Rev1's call (a cell of curves) gives the scores
%                          of the structured call bit for bit
%     scoresCheckTheMeasures  a configuration whose measures are not the
%                          curves' is refused
%     stateEngineAsRev1Engine  the state engine of tracker row 23 gives the
%                          curves of Rev1's engine: the same values after
%                          every removal, and within 1e-15 after
%                          restorations
%   and, for random tie-breaking (tracker row 23, D19), on a six-station
%   path whose four-station layer has two tied pairs in the connected lens:
%     permutedOrdersAsRunAlone  each distinct order's curves, computed
%                          only at the states inside tied blocks, equal
%                          those of that order run alone; the mean curve
%                          weights the orders by the permutations that
%                          drew them
%     scoresOverPermutations  the scores are the mean over the
%                          permutations, with their spread
%   The toys are built in memory and no file is read, so the class is
%   untagged and in the default unit suite of NEC_runTests.m. A few
%   seconds. The Rev1 data are checked by testRev1Regression.m.
%
% See also RUNSTRESSTESTS, PERFORMANCEMEASURES, RESILIENCESCORES.

    properties (SetAccess = private)
        R         % toy run state: R.net.G, R.net.S, R.rep, R.orders
        Cfg       % rev1 preset with both performance measures
        Curves    % runStressTests(R, Cfg)
    end

    properties (Constant)
        Con = ["a" "b" "c"]   % connected order
        Iso = ["c" "b" "a"]   % isolated order
    end

    methods (TestClassSetup)
        function setUp(tc)
            % The repository root and the NEC code folders on the path
            % while the class runs (necPaths.m)
            import matlab.unittest.fixtures.PathFixture
            root = string(fileparts(fileparts(mfilename("fullpath"))));
            tc.applyFixture(PathFixture(root));
            [~, folders] = necPaths(Add=false);
            tc.applyFixture(PathFixture(folders));

            % The toy: G the path a-b-c-d-e, S its subgraph a-b-c; every
            % metric's orders a, b, c (connected) and c, b, a (isolated)
            G = graph(["a" "b" "c" "d"], ["b" "c" "d" "e"], [1 1 1 1]);
            S = subgraph(G, ["a" "b" "c"]);
            orders = struct();
            for name = necNames().metrics.name.'
                orders.(name) = struct("connected", {{[1; 2; 3]}}, "isolated", {{[3; 2; 1]}});
            end
            % The run state of the toy on G
            tc.R = struct("net", struct("G", G, "S", {{S}}), "rep", struct("kind", "G"), ...
                "orders", orders);
            % The rev1 preset with both measures, and the curves the tests
            % share (Rev1's engine: G, one order per lens)
            tc.Cfg = necConfig("rev1", "performance", ["efficiency" "gcc"]);
            tc.Curves = runStressTests(tc.R, tc.Cfg, Verbose=false);
        end
    end

    methods (Test)
        function curveLayout(tc)
            % The measures, labels and metrics; per metric a 1-by-2 cell
            % (G, S) of 2-by-7 curves: rows the connected and isolated
            % orders, columns the 2n+1 states
            c = tc.Curves;
            tc.verifyEqual(c.measures, ["efficiency", "gcc"]);
            tc.verifyEqual(c.labels, ["Efficiency", "GCC"]);
            tc.verifyEqual(c.metrics, necNames().metrics.name.');
            for m = c.measures
                for name = c.metrics
                    tc.verifyEqual(size(c.(m).(name)), [1 2]);
                    tc.verifyEqual(size(c.(m).(name){1, 1}), [2 7]);   % 2n+1 states, n = 3
                    tc.verifyEqual(size(c.(m).(name){1, 2}), [2 7]);
                end
            end
        end

        function giantComponentByHand(tc)
            % Rows: connected order, isolated order; columns: intact, three
            % removals (the last is t_{f-r}), three restorations.
            gExp = [5 4 3 2 2 2 5; 5 2 2 2 3 4 5] / 5;
            sExp = [3 2 1 0 1 2 3; 3 2 1 0 1 2 3] / 3;
            % The same for every metric: all have the same orders
            for name = tc.Curves.metrics
                tc.verifyEqual(tc.Curves.gcc.(name){1, 1}, gExp, "AbsTol", 1e-15);
                tc.verifyEqual(tc.Curves.gcc.(name){1, 2}, sExp, "AbsTol", 1e-15);
            end
        end

        function statesOfEachCurve(tc)
            % Giant component and efficiency of the graph of each state, built
            % here from the station set present (removeAndRestore.m restores
            % every original link between present stations).
            G = tc.R.net.G;
            S = tc.R.net.S{1};
            orders = {tc.Con, tc.Iso};
            % Each lens (r = 1 connected, 2 isolated), against the RWBC
            % curves (every metric has the same orders)
            for r = 1:2
                states = testStressTests.presentSets(orders{r}, string(G.Nodes.Name));
                statesS = testStressTests.presentSets(orders{r}, string(S.Nodes.Name));
                gEff = cellfun(@(p) testStressTests.efficiencySum(subgraph(G, p)), states);
                sEff = cellfun(@(p) testStressTests.efficiencySum(subgraph(S, p)), statesS);
                gGcc = cellfun(@(p) testStressTests.largestComponent(subgraph(G, p)), states);
                sGcc = cellfun(@(p) testStressTests.largestComponent(subgraph(S, p)), statesS);
                tc.verifyEqual(tc.Curves.efficiency.rwbc{1, 1}(r, :), gEff / gEff(1), "AbsTol", 1e-14);
                tc.verifyEqual(tc.Curves.efficiency.rwbc{1, 2}(r, :), sEff / sEff(1), "AbsTol", 1e-14);
                tc.verifyEqual(tc.Curves.gcc.rwbc{1, 1}(r, :), gGcc / gGcc(1), "AbsTol", 1e-15);
                tc.verifyEqual(tc.Curves.gcc.rwbc{1, 2}(r, :), sGcc / sGcc(1), "AbsTol", 1e-15);
            end
        end

        function measuresRunAloneOrTogether(tc)
            % One pass with both measures gives, bit for bit, the curves of
            % one pass per measure (Rev1 ran one measure per run).
            for m = ["efficiency", "gcc"]
                alone = runStressTests(tc.R, necConfig("rev1", "performance", m), Verbose=false);
                for name = tc.Curves.metrics
                    tc.verifyTrue(isequal(alone.(m).(name), tc.Curves.(m).(name)), ...
                        m + " curves of " + name + " differ when run alone.");
                end
            end
        end

        function gccAsRev1(tc)
            % performanceMeasures("gcc") returns Rev1's gcc_size.m (below) on
            % every state.
            f = performanceMeasures("gcc");
            G = tc.R.net.G;
            % Every state of the isolated order on G, as the state struct
            % that the measures take
            for p = testStressTests.presentSets(tc.Iso, string(G.Nodes.Name))
                pms = struct("G", subgraph(G, p{1}), "numNodes", numnodes(G));
                y = ones(numel(p{1}), 1);
                tc.verifyEqual(f{1}(y, pms), gcc_size(y, pms));
            end
        end

        function scoresByHand(tc)
            % rho_r = mean of states n+1..2n+1; D_f = 1 - mean of states 1..n;
            % lambda_r = (rho_r(G_C)/rho_r(G_I)) / (rho_r(S_I)/rho_r(S_C)).
            sc = resilienceScores(tc.Curves, tc.Cfg);
            tc.verifyEqual(sc.measures, ["efficiency", "gcc"]);
            % FR: layers x (G_C, G_I, S_C, S_I) x six metrics x (rho_r,
            % D_f)
            FR = sc.gcc.FR;
            tc.verifyEqual(size(FR), [1 4 6 2]);
            for j = 1:6
                tc.verifyEqual(FR(1, :, j, 1), [2.2/4, 2.8/4, 0.5, 0.5], "AbsTol", 1e-15);
                tc.verifyEqual(FR(1, :, j, 2), [0.2, 0.4, 1/3, 1/3], "AbsTol", 1e-15);
            end
            % lambda_r of every metric; efficiency's has the same size
            tc.verifyEqual(sc.gcc.lambdaR, repmat((2.2/2.8) / (2/2), 1, 6), "AbsTol", 1e-15);
            tc.verifyEqual(size(sc.efficiency.lambdaR), [1 6]);
        end

        function rev1CallOfScores(tc)
            % resilienceScores(E_arr_all), as calcMultiResFR.m was called,
            % returns the FRmatAll of the structured call bit for bit.
            sc = resilienceScores(tc.Curves, tc.Cfg);
            for m = ["efficiency", "gcc"]
                E_arr_all = cellfun(@(name) tc.Curves.(m).(name), cellstr(tc.Curves.metrics), ...
                    "UniformOutput", false);
                tc.verifyTrue(isequal(resilienceScores(E_arr_all), sc.(m).FR));
            end
        end

        function scoresCheckTheMeasures(tc)
            % The rev1 preset's one measure ("efficiency") is not the
            % curves' two
            tc.verifyError(@() resilienceScores(tc.Curves, necConfig("rev1")), ...
                "resilienceScores:measures");
        end

        % --- Tracker row 23: the state engine and random tie-breaking (D19) ---
        function stateEngineAsRev1Engine(tc)
            % The state engine, serially, on the same toy and settings
            c = runStressTests(tc.R, tc.Cfg, Engine="states", Workers=0, Verbose=false);
            tc.verifyEqual(c.engine, "states");
            tc.verifyEqual(tc.Curves.engine, "rev1");
            % Removal states (columns 1 to n+1) bit for bit; restorations,
            % whose graphs list the stations in another order, within 1e-15
            n = 3;
            for m = c.measures
                for name = c.metrics
                    for s = 1:2
                        a = c.(m).(name){1, s};
                        b = tc.Curves.(m).(name){1, s};
                        tc.verifyTrue(isequal(a(:, 1:n + 1), b(:, 1:n + 1)), ...
                            "Removal states differ: " + m + ", " + name);
                        tc.verifyEqual(a, b, "AbsTol", 1e-15);
                    end
                end
            end
        end

        function permutedOrdersAsRunAlone(tc)
            % The tied toy and its preset (400 permutations): R is local,
            % not the property tc.R, hence the PROP suppressions
            [R, cfg] = testStressTests.tiedToy(400); %#ok<PROP> local R, not tc.R
            [c, byOrder] = runStressTests(R, cfg, Verbose=false); %#ok<PROP> local R, not tc.R
            tc.verifyEqual(c.engine, "states");
            tc.verifyEqual(c.permutations, 400);
            % Degree: the two tied pairs give 2 x 2 = 4 connected orders
            name = "degree";
            U = double(R.orders.(name).connected{1}); %#ok<PROP> local R, not tc.R
            tc.verifyEqual(size(U, 2), 4, "The two tied pairs give four orders.");
            for m = c.measures
                b = byOrder.(m).(name){1, 1};
                tc.verifyEqual(size(b.G), [4 9]);
                % Each order run alone by the state engine, without
                % permutations
                for u = 1:4
                    R1 = R; %#ok<PROP> local R, not tc.R
                    R1.orders.(name) = struct("connected", {{U(:, u)}}, ...
                        "isolated", {R.orders.(name).isolated}); %#ok<PROP> local R, not tc.R
                    c1 = runStressTests(R1, necConfig("rev1", "performance", cfg.performance), ...
                        Engine="states", Workers=0, Metrics=name, Verbose=false);
                    tc.verifyTrue(isequal(b.G(u, :), c1.(m).(name){1, 1}(1, :)), ...
                        sprintf("%s: order %d on G differs from the order run alone.", m, u));
                    tc.verifyTrue(isequal(b.S(u, :), c1.(m).(name){1, 2}(1, :)), ...
                        sprintf("%s: order %d on S differs from the order run alone.", m, u));
                end
                % The mean curves weight each order by its share of the
                % 400 draws
                w = accumarray(b.draw, 1, [4 1]) / 400;
                tc.verifyEqual(c.(m).(name){1, 1}(1, :), w.' * b.G, "AbsTol", 1e-15);
                tc.verifyEqual(c.(m).(name){1, 2}(1, :), w.' * b.S, "AbsTol", 1e-15);
                % The isolated lens has no ties: one order, drawn by all 400.
                bi = byOrder.(m).(name){1, 2};
                tc.verifyEqual(size(bi.G, 1), 1);
                tc.verifyEqual(c.(m).(name){1, 1}(2, :), bi.G);
            end
        end

        function scoresOverPermutations(tc)
            % The tied toy's curves and their scores over the 400
            % permutations (a local R, not tc.R: the PROP suppressions)
            [R, cfg] = testStressTests.tiedToy(400); %#ok<PROP> local R, not tc.R
            [c, byOrder] = runStressTests(R, cfg, Verbose=false); %#ok<PROP> local R, not tc.R
            sc = resilienceScores(c, cfg, byOrder);
            tc.verifyEqual(sc.permutations, 400);
            for m = c.measures
                FR = sc.(m).FR;
                Fp = sc.(m).FRperm;
                tc.verifyEqual(size(Fp), [1 4 6 2 400]);
                % (sums of 400 values in another order: agreement to 1e-12)
                tc.verifyEqual(FR, mean(Fp, 5), "AbsTol", 1e-12);
                tc.verifyEqual(sc.(m).spread.sd, std(Fp, 0, 5), "AbsTol", 1e-12);
                tc.verifyEqual(sc.(m).spread.min, min(Fp, [], 5));
                tc.verifyEqual(sc.(m).spread.max, max(Fp, [], 5));
                % Isolated lens (columns 2 and 4): no ties, so no spread, and
                % the scores of its one order as the unpermuted call gives them.
                tc.verifyEqual(sc.(m).spread.sd(1, [2 4], :, :), zeros(1, 2, 6, 2));
                plain = resilienceScores(c, cfg);
                tc.verifyTrue(isequal(FR(1, [2 4], :, :), plain.(m).FR(1, [2 4], :, :)));
                % The scores of the mean curve are the mean of the scores.
                tc.verifyEqual(plain.(m).FR, FR, "AbsTol", 1e-12);
            end
            % The connected lens's ties spread the efficiency scores
            tc.verifyTrue(any(sc.efficiency.spread.sd(1, [1 3], :, :) > 0, "all"), ...
                "The connected lens's tied orders should spread the efficiency scores.");
        end
    end

    methods (Static)
        function [R, cfg] = tiedToy(P)
            %TIEDTOY  Path a-f; layer a-b-c-d; connected values with two tied
            %   pairs ({b, c} then {a, d}), isolated values without ties.
            %   [R, cfg] = testStressTests.tiedToy(P) returns the run state
            %   (orders from rankStations.m) and the rev1 preset with both
            %   measures and random tie-breaking over P permutations, seed 7.
            G = graph(["a" "b" "c" "d" "e"], ["b" "c" "d" "e" "f"], [1 2 1 2 1]);
            S = subgraph(G, ["a" "b" "c" "d"]);
            % The same values for every metric
            names = necNames().metrics.name.';
            metrics = struct("names", names);
            for name = names
                metrics.connectedInLayer.(name) = [1; 2; 2; 1];
                metrics.isolated.(name) = [4; 3; 2; 1];
            end
            % Random tie-breaking, and the orders it draws
            cfg = necConfig("rev1", "performance", ["efficiency" "gcc"], ...
                "ranking.ties", "random", "ranking.permutations", P, "ranking.seed", 7);
            R = struct("net", struct("G", G, "S", {{S}}), "rep", struct("kind", "G"), ...
                "orders", rankStations(metrics, cfg));
        end

        function sets = presentSets(order, names)
            %PRESENTSETS  Indices of the stations present in each of the 2n+1 states.
            %   sets = testStressTests.presentSets(order, names): order, the
            %   station names in removal order; names, the graph's station
            %   names; sets, a 1-by-(2n+1) cell of node indices (intact, n
            %   removals, n restorations).
            n = numel(order);
            sets = cell(1, 2*n + 1);
            % Stations out: none, the first c-1 removed, or the last
            % 2n+1-c still out after c-n-1 restorations
            for c = 1:2*n + 1
                if c == 1
                    removed = strings(1, 0);
                elseif c <= n + 1
                    removed = order(1:c - 1);
                else
                    removed = order(c - n:n);
                end
                sets{c} = find(~ismember(names, removed)).';   % node indices
            end
        end

        function e = efficiencySum(H)
            %EFFICIENCYSUM  Sum of 1/d over ordered pairs of distinct stations.
            %   e = testStressTests.efficiencySum(H) for graph H; the
            %   diagonal is set to Inf, so it adds 0.
            D = distances(H);
            D(1:size(D, 1) + 1:end) = Inf;
            e = sum(1 ./ D, "all");
        end

        function g = largestComponent(H)
            %LARGESTCOMPONENT  Stations in the largest connected component.
            %   g = testStressTests.largestComponent(H): 0 for a graph
            %   without stations.
            if numnodes(H) == 0
                g = 0;
            else
                [~, b] = conncomp(H);
                g = max(b);
            end
        end
    end
end


function GCC = gcc_size(y, params)
%GCC_SIZE  Rev1's giant-component measure, the reference of the test gccAsRev1.
%
%   GCC = GCC_SIZE(y, params) is the number of stations in the largest
%   connected component of the graph params.G (0 for a graph without
%   stations). y, the state vector of Rev1's stress-test engine, is not
%   read. The code is Rev1's gcc_size.m as run, moved here from the
%   repository root when the file retired (tracker row 37, decision D48):
%   its isa tests compare a class name with "graph" and are always false,
%   so params must be a struct with the graph in field G.
%
% See also PERFORMANCEMEASURES.

if nargin > 1 && isstruct(params) && ~isa(class(y), 'graph')
    G = params.G;
elseif isa(class(params), 'graph')
    G = params;
elseif isa(class(y), 'graph')
    G = y;
end

[~, binsizes] = conncomp(G);

if height(G.Nodes) > 0
    GCC = max(binsizes);
else
    GCC = 0;
end

end
