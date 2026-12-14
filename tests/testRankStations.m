classdef testRankStations < matlab.unittest.TestCase
%TESTRANKSTATIONS  Station orders: rounding (D20) and random tie-breaking (D19).
%
%   results = runtests("tests/testRankStations.m");
%   table(results)
%
%   On toy values with ties and near-ties, given to all six metrics alike,
%   checks rankStations.m (tracker row 23):
%     indexTiesAsRev1         with Rev1's settings each order is
%                             sort(v, "descend"), ties in node order, one
%                             column, with its tied blocks; nothing is drawn
%     roundingTiesNearTies    values equal to 12 significant digits are
%                             tied; values as computed are not
%     randomTiesStayInBlocks  every order keeps the blocks in place and
%                             permutes the stations inside them; each of the
%                             3! orders of a block of three is drawn about
%                             equally often; the column each permutation
%                             drew is recorded; identical orders are kept
%                             once; a lens without ties has one order; the
%                             draws table counts the tied stations, the
%                             largest block and the orders
%     seedsAndSubstreams      the same seed gives the same orders, another
%                             seed other orders; each metric, layer and lens
%                             draws from its own substream (orders.info.draws,
%                             with the generator and the seed in
%                             orders.info), from which a draw can be
%                             repeated alone
%     nanRanksFirst           NaN ranks first and is tied with NaN
%     valuesUnchanged         the caller's metric values are unchanged after
%                             a call with rounding
%
%   The tests build their inputs in memory and read no file, so they carry
%   no test tag and run in the default unit suite of NEC_runTests.m. About
%   a second.
%
% See also RANKSTATIONS, NECCONFIG.

    properties (SetAccess = private)
        Names      % the six metric names
    end

    methods (TestClassSetup)
        function setPath(tc)
            %SETPATH  The repository's folders on the path for the class, and
            %   the six metric names in tc.Names.
            import matlab.unittest.fixtures.PathFixture
            % The root and the folders of necPaths; the fixtures restore the
            % path after the class
            root = string(fileparts(fileparts(mfilename("fullpath"))));
            tc.applyFixture(PathFixture(root));
            [~, folders] = necPaths(Add=false);
            tc.applyFixture(PathFixture(folders));
            % The metric names, in the order of necNames
            tc.Names = necNames().metrics.name.';
        end
    end

    methods (Test)
        function indexTiesAsRev1(tc)
            % Rev1's settings (index ties, values as computed): three tied
            % 3s, a 2 and two tied 1s
            v = [3; 1; 3; 2; 1; 3];
            o = rankStations(tc.metrics({v}, {v}), necConfig("rev1"));
            [~, ref] = sort(v, "descend");
            % Every metric, both lenses: the stable descending sort, one
            % column drawn once, blocks of 3, 1 and 2
            for name = tc.Names
                tc.verifyEqual(o.(name).connected{1}, ref);
                tc.verifyEqual(o.(name).isolated{1}, ref);
                tc.verifyEqual(o.(name).connectedDraw{1}, 1);
                tc.verifyEqual(o.(name).connectedBlocks{1}, [3 1 2]);
            end
            % The settings recorded; no substream used
            tc.verifyEqual(o.info.ties, "index");
            tc.verifyEqual(o.info.permutations, 1);
            tc.verifyTrue(all(isnan(o.info.draws.substream)));
        end

        function roundingTiesNearTies(tc)
            v = [0.5; 0.3 * 3; 0.9; 0.1];          % 0.3*3 is 0.8999999999999999
            asComputed = rankStations(tc.metrics({v}, {v}), necConfig("rev1"));
            rounded = rankStations(tc.metrics({v}, {v}), ...
                necConfig("rev1", "ranking.significantDigits", 12));
            % As computed, 0.9 ranks above 0.3*3; rounded to 12 digits the
            % two tie and keep node order
            tc.verifyEqual(asComputed.degree.connected{1}, [3; 2; 1; 4]);
            tc.verifyEqual(asComputed.degree.connectedBlocks{1}, [1 1 1 1]);
            tc.verifyEqual(rounded.degree.connected{1}, [2; 3; 1; 4], ...
                "Tied after rounding, so in node order.");
            tc.verifyEqual(rounded.degree.connectedBlocks{1}, [2 1 1]);
            tc.verifyEqual(rounded.info.significantDigits, 12);
        end

        function randomTiesStayInBlocks(tc)
            % A block of three tied stations and a tied pair, P = 600
            % permutations from seed 3; the isolated values have no ties
            v = [5; 2; 2; 2; 7; 1; 1];
            P = 600;
            o = rankStations(tc.metrics({v}, {(1:7)'}), tc.randomCfg(P, 3));
            U = double(o.degree.connected{1});
            draw = o.degree.connectedDraw{1};
            % The distinct orders (columns of U) and the one each permutation
            % drew
            tc.verifyEqual(size(U, 1), 7);
            tc.verifyEqual(numel(draw), P);
            tc.verifyEqual(size(unique(U.', "rows"), 1), size(U, 2), "Orders are kept once.");
            tc.verifyEqual(size(U, 2), 12, "3! orders of the block of three times 2! of the pair.");
            tc.verifyEqual(o.degree.connectedBlocks{1}, [1 1 3 2]);
            % Every order: stations 5 and 1 first, then the block of three
            % and the pair, each permuted within
            for u = 1:size(U, 2)
                tc.verifyEqual(U(1:2, u), [5; 1]);
                tc.verifyEqual(sort(U(3:5, u)), [2; 3; 4]);
                tc.verifyEqual(sort(U(6:7, u)), [6; 7]);
            end
            % Each of the six orders of the block of three, about P/6 times
            blockOrder = U(3:5, draw).';
            [~, ~, g] = unique(blockOrder, "rows");
            counts = accumarray(g, 1);
            tc.verifyEqual(numel(counts), 6);
            tc.verifyLessThan(max(abs(counts - P / 6)), 40);     % about 4 standard deviations
            % The isolated lens has no ties: one order for every permutation
            tc.verifyEqual(o.degree.isolated{1}, (7:-1:1)');
            tc.verifyEqual(o.degree.isolatedDraw{1}, ones(P, 1));
            % The draws table: 5 tied stations, the largest block 3, 12 orders
            row = o.info.draws(o.info.draws.metric == "degree" & o.info.draws.lens == "connected", :);
            tc.verifyEqual([row.nTied, row.largestBlock, row.nOrders], [5 3 12]);
        end

        function seedsAndSubstreams(tc)
            v = (1:12)' * 0 + 1;                    % one block of 12
            m = tc.metrics({v, v}, {v, v});         % two layers
            % Seed 1 twice and seed 2, 50 permutations each
            a = rankStations(m, tc.randomCfg(50, 1));
            b = rankStations(m, tc.randomCfg(50, 1));
            c = rankStations(m, tc.randomCfg(50, 2));
            tc.verifyEqual(a.degree.connected, b.degree.connected);
            tc.verifyNotEqual(a.degree.connected{1}, c.degree.connected{1});
            % Different lenses, layers and metrics draw different orders
            tc.verifyNotEqual(a.degree.connected{1}, a.degree.isolated{1});
            tc.verifyNotEqual(a.degree.connected{1}, a.degree.connected{2});
            tc.verifyNotEqual(a.degree.connected{1}, a.closeness.connected{1});
            % One substream per metric, layer and lens (6 x 2 x 2); the
            % generator and the seed recorded
            d = a.info.draws;
            tc.verifyEqual(height(d), 6 * 2 * 2);
            tc.verifyEqual(numel(unique(d.substream)), height(d));
            tc.verifyEqual(a.info.generator, "threefry4x64_20");
            tc.verifyEqual(a.info.seed, 1);
            % A draw can be repeated alone from its substream
            r = d(d.metric == "closeness" & d.layer == 2 & d.lens == "isolated", :);
            s = RandStream("threefry4x64_20", "Seed", 1);
            s.Substream = r.substream;
            U = rand(s, 12, 50);
            [~, q] = sort(U(:, 1));
            tc.verifyEqual(double(a.closeness.isolated{2}(:, a.closeness.isolatedDraw{2}(1))), q);
        end

        function nanRanksFirst(tc)
            % Index ties: the two NaN first, in node order, then the values
            % 2 and 1
            v = [2; NaN; 1; NaN];
            o = rankStations(tc.metrics({v}, {v}), necConfig("rev1"));
            tc.verifyEqual(o.degree.connected{1}, [2; 4; 1; 3]);
            tc.verifyEqual(o.degree.connectedBlocks{1}, [2 1 1]);
            % Random ties: two orders, the NaN pair first in both
            r = rankStations(tc.metrics({v}, {v}), tc.randomCfg(40, 5));
            U = double(r.degree.connected{1});
            tc.verifyEqual(size(U, 2), 2);
            tc.verifyEqual(sort(U(1:2, :)), [2 2; 4 4]);
        end

        function valuesUnchanged(tc)
            % A call with rounding leaves the caller's values as they were
            v = [0.5; 0.3 * 3; 0.9];
            m = tc.metrics({v}, {v});
            rankStations(m, necConfig("rev1", "ranking.significantDigits", 12));
            tc.verifyEqual(m.connectedInLayer(1).degree, v);
        end
    end

    methods
        function m = metrics(tc, con, iso)
            %METRICS  Metrics struct with the same values for all six metrics.
            %   con and iso are cells of value vectors, one per layer, for
            %   the connected and the isolated lens; m holds names and, per
            %   layer, connectedInLayer and isolated (the fields of
            %   stationMetrics.m that rankStations reads).
            m = struct("names", tc.Names);
            for k = 1:numel(con)
                for name = tc.Names
                    m.connectedInLayer(k, 1).(name) = con{k};
                    m.isolated(k, 1).(name) = iso{k};
                end
            end
        end

        function cfg = randomCfg(~, P, seed)
            %RANDOMCFG  The rev1 preset with rounding to 12 significant
            %   digits and random tie-breaking: P permutations from seed.
            cfg = necConfig("rev1", "ranking.significantDigits", 12, "ranking.ties", "random", ...
                "ranking.permutations", P, "ranking.seed", seed);
        end
    end
end
