classdef testDomirankStation < matlab.unittest.TestCase
%TESTDOMIRANKSTATION  DomiRank in the shared metric layer (domirankStation.m).
%
%   results = runtests("tests/testDomirankStation.m");
%   table(results)
%
%   Checks domirankStation.m (tracker row 31) against the DomiRank port in
%   external/DomiRank (package +domirank) and against eig:
%     rev1Call        Rev1's settings (weighted adjacency, Euler recursion,
%                     automatic sigma) give the scores, convergence flag and
%                     info struct of Rev1's call domirank(g, "Analytical",
%                     false), bit for bit, on a weighted toy (an empty
%                     settings struct, which takes Rev1's values) and on
%                     PATH, a layer of the 4 Nov graph (the rev1 preset's
%                     settings)
%     analytical      the rev2 settings (binary adjacency, analytical solve,
%                     rounded search; D22, D34, D37): the scores are the
%                     sparse solve of (I + sigma*A)*Gamma = sigma*A*1, bit
%                     for bit; sigma is the last minimum of the search
%                     objective, on the grid of 101 values from 1e-6 to
%                     0.9999/|lambda_min|, and the objective counts whole
%                     stations of DomiRank's own attack order; the
%                     diagnostics agree with eig
%     roundedSearch   search "rounded" against a recomputation from the
%                     port's functions, and against search "port" on the
%                     same grid, on a toy whose tied stations are
%                     structurally equivalent
%     binary          binary adjacency ignores the edge weights; weighted
%                     adjacency reads them
%     bounds          "lambdaMin" (the paper) and "lambdaMax" (the authors'
%                     code) give the same grid and sigma on a bipartite
%                     graph, with scores within 1e-9, and different grids
%                     on a non-bipartite one
%     eulerAgreement  where the Euler recursion converges (sigma below half
%                     the bound), its scores and its deviation diagnostic
%                     match the analytical solve
%     pegMergedGraph  on the 4 Nov graph the rev2 settings give the same
%                     DomiRank on G and on the station graph merged from the
%                     platform-expanded graph, bit for bit (D7, D30), with
%                     the same diagnostics, the run time and the port's
%                     info struct aside; the graph has 1,641 stations and
%                     1,797 links, and the final solve converges below the
%                     bound (lambda_min and sigma are logged)
%     settingsErrors  unknown settings and values are refused
%
%   rev1Call and pegMergedGraph read the 4 Nov graph
%   (data/BosWash_graph_04Nov2026.mat, which git tracks); the other tests
%   build their graphs in memory. No test tag: the tests run in the
%   default unit suite of NEC_runTests.m. About 40 seconds, most of it in
%   pegMergedGraph.
%
% See also DOMIRANKSTATION, STATIONMETRICS, PEGSTATIONCENTRALITY, NECCONFIG.

    methods (TestClassSetup)
        function setPath(tc)
            %SETPATH  The repository's folders on the path for the class.
            import matlab.unittest.fixtures.PathFixture
            % The root and the folders of necPaths; the fixtures restore the
            % path after the class
            root = string(fileparts(fileparts(mfilename("fullpath"))));
            tc.applyFixture(PathFixture(root));
            [~, folders] = necPaths(Add=false);
            tc.applyFixture(PathFixture(folders));
        end
    end

    methods (Test)
        function rev1Call(tc)
            % The weighted toy: Rev1's call, and domirankStation with an
            % empty settings struct (Rev1's values)
            g = testDomirankStation.toy();
            [conv, ref, refInfo] = domirank.domirank(g, "Analytical", false);
            [s, dg] = domirankStation(g, struct());
            tc.verifyTrue(isequal(s, ref), "Scores differ from Rev1's call.");
            tc.verifyEqual(dg.converged, conv);
            tc.verifyTrue(isequaln(dg.info, refInfo), "The info struct differs from Rev1's call.");
            tc.verifyEqual([dg.adjacency, dg.solver, dg.bound], ["weighted", "iterative", "lambdaMin"]);

            % A layer of the 4 Nov graph, with the rev1 preset's settings
            net = loadNetwork(necConfig("rev2"));
            k = find(net.layers.short == "PATH");
            [conv, ref, refInfo] = domirank.domirank(net.S{k}, "Analytical", false);
            [s, dg] = domirankStation(net.S{k}, necConfig("rev1").domirank);
            tc.verifyTrue(isequal(s, ref) && isequal(dg.converged, conv) && isequaln(dg.info, refInfo), ...
                "PATH: the rev1 settings do not reproduce Rev1's call.");
        end

        function analytical(tc)
            % The rev2 settings on the toy
            g = testDomirankStation.toy();
            st = necConfig("rev2").domirank;
            tc.verifyEqual([st.adjacency, st.solver, st.bound], ["binary", "analytical", "lambdaMin"]);
            [s, dg] = domirankStation(g, st);
            % The scores: the sparse solve of the steady state at the chosen
            % sigma
            A = spones(adjacency(g));
            n = size(A, 1);
            x = (speye(n) + dg.sigma .* A) \ (dg.sigma .* (A * ones(n, 1)));
            tc.verifyTrue(isequal(s, x), "The scores are not the sparse solve of the steady state.");
            % The spectrum, and the grid of 101 sigma values up to 0.9999 of
            % the bound
            ev = eig(full(A));
            tc.verifyEqual(dg.lambdaMin, min(ev), AbsTol=1e-12);
            tc.verifyEqual(dg.lambdaMax, max(ev), AbsTol=1e-12);
            tc.verifyEqual(dg.sigmaBound, 1 / -min(ev), RelTol=1e-12);
            tc.verifyEqual(dg.gridPoints, 101);
            tc.verifyEqual(dg.grid, linspace(1e-6, 0.9999 * dg.sigmaBound, 101).', RelTol=1e-12);
            tc.verifyEqual(dg.gridTop, dg.grid(end));
            tc.verifyEqual(dg.sigma, dg.grid(dg.gridIndex));
            tc.verifyEqual(dg.share, dg.sigma / dg.sigmaBound);
            tc.verifyLessThanOrEqual(dg.share, 0.9999 + 1e-12);
            % The choice: the last minimum of the objective
            tc.verifyEqual(dg.gridIndex, find(dg.objectiveCurve == min(dg.objectiveCurve), 1, "last"), ...
                "Of tied minima the largest sigma is chosen.");
            tc.verifyEqual(dg.objective, min(dg.objectiveCurve));
            tc.verifyEqual(dg.atGridTop, dg.gridIndex == 101);
            tc.verifyEqual(dg.search, "rounded");
            % The rounded search counts whole stations; its tied minima
            counts = dg.info.optimalSigmaInfo.counts;
            tc.verifyEqual(counts, round(counts), "The rounded search counts whole stations.");
            tc.verifyEqual(dg.tiedMinima, nnz(counts == min(counts)));
            % The final solve, and the toy's size and spectrum
            tc.verifyTrue(dg.converged);
            tc.verifyEqual([dg.iterations, dg.deviation], [1, 0]);
            tc.verifyLessThan(dg.residual, 1e-12);
            tc.verifyEqual([dg.nStations, dg.nLinks, dg.nComponents], [numnodes(g), numedges(g), 1]);
            tc.verifyFalse(dg.bipartite);   % the toy has a triangle
            % The objective: the search scores DomiRank's own attack order,
            % from the scores rounded to 12 significant digits (D37)
            a = domirank.generate_attack(round(s, 12, "significant"));
            lcc = domirank.network_attack_sampled(A, a, "Sampling", 1, "IncludeFinal", true);
            tc.verifyEqual(dg.objective, sum(lcc), AbsTol=1e-12);
        end

        function roundedSearch(tc)
            % Two copies of a branch hang off one station, so their stations
            % are structurally equivalent and tie in exact arithmetic.
            g = graph([1 2 3 1 5 6 1 8], [2 3 4 5 6 7 8 9], [], 9);
            st = necConfig("rev2").domirank;
            [~, dg] = domirankStation(g, st);
            A = spones(adjacency(g));
            % The counts of every grid sigma, recomputed from the port's
            % functions: analytical solve, attack by the scores rounded to
            % 12 digits, and the largest component after every removal in
            % whole stations (c0 = 9 intact)
            c0 = 9;
            counts = zeros(101, 1);
            for i = 1:101
                [~, x] = domirank.domirank(A, "Analytical", true, "Sigma", dg.grid(i));
                a = domirank.generate_attack(round(x, 12, "significant"));
                lcc = domirank.network_attack_sampled(A, a, "Sampling", 0, "IncludeFinal", true);
                counts(i) = sum(round(lcc * c0));
            end
            tc.verifyEqual(dg.info.optimalSigmaInfo.counts, counts);
            tc.verifyEqual(dg.objectiveCurve, counts / c0);
            tc.verifyEqual(dg.gridIndex, find(counts == min(counts), 1, "last"));
            % The port's search scores the same grid
            [~, dp] = domirankStation(g, setfield(st, "search", "port")); %#ok<SFLD> a copy with one setting changed, inline
            tc.verifyEqual(dp.grid, dg.grid);
            tc.verifyEqual(dp.search, "port");
            % Removing either of two equivalent stations leaves isomorphic
            % graphs, so on this toy the two tie rules give the same curve.
            tc.verifyEqual(dp.objectiveCurve, dg.objectiveCurve, AbsTol=1e-12);
        end

        function binary(tc)
            % The rev2 settings on the toy and on the same graph with unit
            % weights
            g = testDomirankStation.toy();
            st = necConfig("rev2").domirank;
            g1 = graph(g.Edges.EndNodes(:, 1), g.Edges.EndNodes(:, 2), ones(numedges(g), 1), numnodes(g));
            [s, dg] = domirankStation(g, st);
            [s1, dg1] = domirankStation(g1, st);
            tc.verifyTrue(isequal(s, s1) && dg.sigma == dg1.sigma, "Binary adjacency must ignore the weights.");
            % Weighted adjacency reads the weights
            [sw, dgw] = domirankStation(g, setfield(st, "adjacency", "weighted")); %#ok<SFLD> a copy with one setting changed, inline
            tc.verifyNotEqual(sw, s, "The weighted adjacency reads the weights.");
            tc.verifyEqual(dgw.adjacency, "weighted");
        end

        function bounds(tc)
            % The rev2 settings with either bound; on a path (bipartite) the
            % two coincide
            st = necConfig("rev2").domirank;
            stMax = setfield(st, "bound", "lambdaMax"); %#ok<SFLD> a copy with one setting changed
            p = graph(1:6, 2:7);                          % a path: bipartite
            [a, da] = domirankStation(p, st);
            [b, db] = domirankStation(p, stMax);
            tc.verifyTrue(da.bipartite && db.bipartite);
            tc.verifyEqual(db.gridTop, da.gridTop, RelTol=1e-12);
            tc.verifyEqual(db.gridIndex, da.gridIndex);
            % Near the bound (I + sigma*A) is nearly singular, so the last-bit
            % difference between lambda_min and -lambda_max grows in the scores.
            tc.verifyEqual(b, a, RelTol=1e-9);
            % Off bipartite graphs they differ: a grid up to 0.9999 of each
            % bound, the same spectrum
            g = testDomirankStation.toy();                % has a triangle
            [~, dg] = domirankStation(g, st);
            [~, dh] = domirankStation(g, stMax);
            tc.verifyEqual(dg.gridTop, 0.9999 / -dg.lambdaMin, RelTol=1e-12);
            tc.verifyEqual(dh.gridTop, 0.9999 / dh.lambdaMax, RelTol=1e-12);
            tc.verifyLessThan(dh.gridTop, dg.gridTop, "1/lambda_max is the lower bound off bipartite graphs.");
            tc.verifyEqual([dh.lambdaMin, dh.lambdaMax], [dg.lambdaMin, dg.lambdaMax], AbsTol=1e-12);
        end

        function eulerAgreement(tc)
            % A path of 7 stations, with the sigma grid kept below half the
            % bound and Euler settings that run far enough (as the port's
            % own test): the recursion converges and matches the
            % analytical solve. Near the bound, Rev1's settings do not
            % converge (tracker row 31).
            p = graph(1:6, 2:7);
            st = struct("adjacency", "binary", "solver", "iterative", "dt", 0.02, ...
                "epsilon", 1e-9, "maxIter", 20000, "gridIntervals", 10, "gridSafety", 0.5);
            [s, dg] = domirankStation(p, st);
            [x, dx] = domirankStation(p, setfield(st, "solver", "analytical")); %#ok<SFLD> a copy with one setting changed, inline
            tc.verifyTrue(dg.converged, dg.message);
            % Where both searches choose the same sigma, the same scores to
            % 1e-6
            if dg.sigma == dx.sigma
                tc.verifyEqual(s, x, AbsTol=1e-6);
            end
            % The deviation diagnostic, against the exact solution at the
            % Euler run's sigma
            exact = (speye(7) + dg.sigma .* spones(adjacency(p))) \ (dg.sigma .* (spones(adjacency(p)) * ones(7, 1)));
            tc.verifyEqual(dg.deviation, max(abs(s - exact)) / max(abs(exact)), AbsTol=1e-15);
            tc.verifyLessThan(dg.deviation, 1e-5);
        end

        function pegMergedGraph(tc)
            % The 4 Nov graph and its PEG under the rev2 preset
            cfg = necConfig("rev2");
            net = loadNetwork(cfg);
            rep = buildRepresentation(net, cfg);
            tc.fatalAssertEqual(rep.kind, "PEG");
            % DomiRank on the PEG's merged station graph and on G
            [M, info] = pegStationCentrality(rep.H, rep.peg, Metrics="domirank", ...
                DomiRank=cfg.domirank, Verbose=false);
            [s, dg] = domirankStation(net.G, cfg.domirank);
            tc.verifyTrue(isequal(M.domirank, s), "DomiRank on the PEG's merged station graph differs from G's.");
            % The same diagnostics but the run time and the port's info
            % struct (the fields in keep are left out of the comparison),
            % and the same grid and objective curve, bit for bit
            keep = ["seconds", "info", "grid", "objectiveCurve"];
            tc.verifyEqual(rmfield(info.domirank, keep), rmfield(dg, keep));
            tc.verifyTrue(isequal(info.domirank.grid, dg.grid) && isequal(info.domirank.objectiveCurve, dg.objectiveCurve));
            % The graph's size, and a final solve that converges below the
            % bound
            tc.verifyEqual([dg.nStations, dg.nLinks], [1641, 1797]);
            tc.verifyTrue(dg.converged && dg.sigma < dg.sigmaBound);
            tc.log(1, sprintf("4 Nov graph, binary: lambda_min %.6f, sigma %.6f (%.4f of the bound, grid index %d)", ...
                dg.lambdaMin, dg.sigma, dg.share, dg.gridIndex));
        end

        function settingsErrors(tc)
            % An unknown setting, unknown values of four settings, and the
            % objective "auc" under the rounded search
            g = testDomirankStation.toy();
            tc.verifyError(@() domirankStation(g, struct("adjacencyRule", "binary")), "domirankStation:setting");
            tc.verifyError(@() domirankStation(g, struct("adjacency", "distance")), "domirankStation:setting");
            tc.verifyError(@() domirankStation(g, struct("solver", "newton")), "domirankStation:setting");
            tc.verifyError(@() domirankStation(g, struct("bound", "spectralRadius")), "domirankStation:setting");
            tc.verifyError(@() domirankStation(g, struct("search", "exact")), "domirankStation:setting");
            tc.verifyError(@() domirankStation(g, struct("search", "rounded", "objective", "auc")), ...
                "domirankStation:setting");
        end
    end

    methods (Static)
        function g = toy()
            %TOY  Eight stations: a triangle, a branch and a tail, with
            %   weights in [1, 2] as rescale(segment_km, 1, 2) gives them.
            %   g is a weighted graph of 8 nodes and 8 edges.
            s = [1 1 2 3 4 5 5 7];
            t = [2 3 3 4 5 6 7 8];
            w = [1.0 1.3 1.7 2.0 1.1 1.5 1.2 1.9];
            g = graph(s, t, w, 8);
        end
    end
end
