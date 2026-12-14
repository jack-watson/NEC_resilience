classdef (TestTags = {'Regression'}) testRev2Outputs < matlab.unittest.TestCase
%TESTREV2OUTPUTS  The Rev2 display items and inspection figures of tracker row 34.
%
%   setenv("NEC_REV2_RUN", runDir)    % a run saved with the rev2 preset
%   results = runtests("tests/testRev2Outputs.m");
%   table(results)
%
%   Draws the Rev2 output functions from a saved rev2 run into a temporary
%   folder and checks each item against the run's own tables. The run is
%   the folder named by the environment variable NEC_REV2_RUN, by default
%   results/rev2_20261106T204838 (the rev2 check run of tracker row 31); it
%   must use the rev2 preset, whose reporting rule (cfg.reporting =
%   "absoluteFirst") writes the Rev2 tables, and another run is a fatal
%   failure. Without the folder every test is skipped. Every test runs
%   after the class set-up that reads the run, so the class is tagged
%   Regression: NEC_runTests.m leaves it out of its default unit suite and
%   runs it in the regression suite (its option Rev2Run sets NEC_REV2_RUN).
%
%   The comment 3-4 items compare configurations. Their set (runSet.m) is
%   the run and four copies of it relabelled as other configurations, with
%   its results unchanged (local_as): tau 2; the complete-overlap ridership
%   rule (D17); layer-only removal at tau 0 and at tau 2. runSet.m takes the
%   run itself as the baseline (tau 0, summed ridership, whole-station
%   removal, power 1.5): the copies share its gravity model, DomiRank
%   adjacency and metrics, so the two conditions of D50 (the preset's
%   adjacency and every metric of the set) hold for all five runs, and no
%   label marks either. Every copy must agree with the baseline exactly.
%
%   The tests:
%     quadrantCountTable   tableQuadrantCounts.m: one printed row per
%                          measure and phase; in the pooled rows the five
%                          categories add up to the 90 cases (six metrics,
%                          15 systems)
%     systemLevelTable     tableSystemLevel.m: 30 rows (two phases, the 15
%                          systems in the order of Table 1), dG and dS the
%                          score differences, quadrants that follow their
%                          signs; the LaTeX rows hold \midrule and leave
%                          math unescaped
%     weightedMeansTable   tableWeightedMeans.m: the means of
%                          R.compare.reporting, the ridership-weighted
%                          Spearman mean of R.compare.topk.byScale, and the
%                          printed top-k rows in the notation of
%                          Supplementary Table 1 (K, p, kappa, r_s, phi;
%                          overlaps in percent)
%     domirankTable        tableDomirank.m: 16 networks (the corridor and
%                          the 15 layers) with the sigma and grid index of
%                          R.metrics.domirankDiagnostics; a network printed
%                          as bipartite has a symmetric spectrum
%     overlapChanceFigure  figureOverlapChance.m: one point per list of the
%                          top-k table at its chance level k/N; six panels
%     decompositionFigure  figureDecomposition.m: the own, cross and other
%                          changes add up to the net change; the plotted
%                          values are R.compare.decomposition's in percent
%     decompositionFigurePrint  figureDecomposition.m at print size
%                          (Fig. 5, D88): two panels of one x range, a
%                          header block over each and the key, 183 by 96
%                          mm, and the values of the screen figure
%     configurationComparison  compareConfigurations.m on the set: the
%                          baseline, the labels and exact agreement
%     sensitivityTable     tableSensitivity.m: tau in minutes, top-10
%                          overlaps of 100%, the local scores of S^k, and a
%                          printed table reduced to the configuration
%                          columns
%     transferRemovalFigure  figureTransferRemoval.m: four panels and the
%                          points of each
%     transferRemovalFigurePrint  figureTransferRemoval.m at print size
%                          (Fig. 7, D88): four panels, a header block over
%                          each and the key, and the values of the screen
%                          figure, on runs that all agree
%     displacementFigure   figure5.m at print size (Fig. 6): the scale
%                          means' two plot boxes square and of one size,
%                          the six panels' plot boxes of one height, and
%                          the inset of Amtrak's failure-phase means, with
%                          its tick labels, inside the plot box of the
%                          failure means and over none of its marks
%     rankShiftFigure      figure3a.m at print size (Fig. 3a; D66): the
%                          plot box of Rev1's printed panel, 24.8 by 55.8
%                          mm, the legend above it, x ticks at -60%, -30%
%                          and 0%, and no element that meets another or
%                          reaches past the figure's edges (necOverlaps.m)
%     inspectionOfOneRun   inspectionFigures.m: the six single-run figures
%     inspectionOfASet     inspectionFigures.m: the six multi-run figures
%     setsLeaveOutOtherRuns  the set with a weighted-DomiRank copy added:
%                          makeConfigurationOutputs.m and inspectionFigures.m
%                          leave the copy out with a warning (tracker row 40)
%     makeOutputsAddsRev2Items  makeOutputs.m lists the six Rev2 items
%     latexEscaping        writeTableFiles.m escapes _ and % outside $...$
%
% See also MAKEOUTPUTS, MAKECONFIGURATIONOUTPUTS, INSPECTIONFIGURES, RUNSET,
%          COMPARECONFIGURATIONS, NEC_RUNTESTS.

    properties (SetAccess = private)
        R         % the saved rev2 run
        Out       % temporary output folder
        Runs      % the run and four relabelled copies of it (runSet.m)
        C         % compareConfigurations of that set
        Figures0  % figures open before the class, which its teardown leaves
    end

    methods (TestClassSetup)
        function load(tc)
            % The repository root and the NEC code folders on the path
            % while the class runs (necPaths.m)
            import matlab.unittest.fixtures.PathFixture
            import matlab.unittest.fixtures.TemporaryFolderFixture
            % The figures already open, which the class teardown leaves open
            tc.Figures0 = findall(groot, "Type", "figure");
            root = string(fileparts(fileparts(mfilename("fullpath"))));
            tc.applyFixture(PathFixture(root));
            [~, folders] = necPaths(Add=false);
            tc.applyFixture(PathFixture(folders));
            % The run folder: NEC_REV2_RUN, else the rev2 check run of
            % tracker row 31; without it every test is skipped
            runDir = string(getenv("NEC_REV2_RUN"));
            if runDir == ""
                runDir = fullfile(root, "results", "rev2_20261106T204838");
            end
            tc.assumeTrue(isfolder(runDir), "No rev2 run: set NEC_REV2_RUN.");
            % The run: loadRun.m checks run.mat against its manifest and
            % adds the manifest as R.manifest, set again here (runSet.m
            % reads the run id there); the Rev2 tables need the rev2
            % preset
            [run, m] = loadRun(runDir);
            run.manifest = m;
            tc.fatalAssertEqual(run.cfg.reporting, "absoluteFirst", "The run must use the rev2 preset.");
            tc.R = run;
            % A temporary folder for every file the tests write, removed
            % after the class
            tmp = tc.applyFixture(TemporaryFolderFixture);
            tc.Out = string(tmp.Folder);
            % The comment 3-4 set: the run (the baseline) and four copies
            % labelled tau 2, complete overlap, and layer only at tau 0
            % and 2, compared once for the tests that use the set
            copies = {local_as(run, "copy_tau2", 2, "sum", "station"), ...
                local_as(run, "copy_largest", 0, "largest", "station"), ...
                local_as(run, "copy_layer0", 0, "sum", "layer"), ...
                local_as(run, "copy_layer2", 2, "sum", "layer")};
            tc.Runs = runSet([{run}, copies]);
            tc.C = compareConfigurations(tc.Runs);
        end
    end

    methods (TestClassTeardown)
        function closeFigures(tc)
            % The figures the class opened and left open, e.g. after a
            % failed check, hidden ones too; no other figure of the session
            % (tracker row 40)
            open = findall(groot, "Type", "figure");
            delete(open(~ismember(open, tc.Figures0)));
        end
    end

    methods (Test)
        function quadrantCountTable(tc)
            o = tableQuadrantCounts(tc.R, Folder=tc.Out);
            % One printed row per performance measure and phase
            measures = unique(tc.R.compare.quadrants.exact.cases.measure);
            tc.verifyEqual(height(o.display), 2 * numel(measures));
            % The rows that pool the six metrics and the 15 systems: the
            % five categories add up to their cases, 90 in each
            P = o.table(o.table.metric == "All" & o.table.scaleGroup == "All", :);
            total = P.bothImprove + P.corridorGainLocalLoss + P.localGainCorridorLoss + P.bothDecline + P.withinBand;
            tc.verifyEqual(total, P.nCases);
            tc.verifyTrue(all(P.nCases == 90));
            % The CSV, display CSV and LaTeX files
            tc.verifyTrue(all(isfile(o.files)));
        end

        function systemLevelTable(tc)
            % The default table (efficiency, RWBC): two phases of the 15
            % systems, in the order of Table 1
            o = tableSystemLevel(tc.R, Folder=tc.Out);
            T = o.table;
            nm = necNames();
            tc.verifyEqual(height(T), 30);
            tc.verifyEqual(T.system(1:15), nm.layers.name(nm.order.table1));
            % The changes are the score differences, and the quadrants
            % follow their signs (exact signs while no band is set,
            % tracker row 45)
            tc.verifyEqual(T.dG, T.G_C - T.G_I, AbsTol=1e-15);
            tc.verifyEqual(T.dS, T.S_C - T.S_I, AbsTol=1e-15);
            tc.verifyTrue(all(T.quadrant(T.dG > 0 & T.dS < 0) == "corridor gain, local loss"));
            tc.verifyTrue(all(T.quadrant(T.dG > 0 & T.dS > 0) == "both improve"));
            % The LaTeX rows: \midrule between the phases, math as written
            tex = fileread(o.files(3));
            tc.verifySubstring(tex, "\midrule");
            tc.verifySubstring(tex, "$\rho_r$");       % math left unescaped
        end

        function weightedMeansTable(tc)
            o = tableWeightedMeans(tc.R, Folder=tc.Out);
            % The scores: RWBC in recovery on the corridor (efficiency),
            % unweighted, node- and ridership-weighted, as the reporting
            % rule gives them (reportingStats.m, R.compare.reporting)
            Rp = tc.R.compare.reporting;
            r = Rp(Rp.measure == "efficiency" & Rp.metric == "RWBC" & Rp.scaleGroup == "All" & ...
                Rp.phase == "recovery" & Rp.scope == "corridor", :);
            s = o.scores(o.scores.metric == "RWBC" & o.scores.phase == "recovery" & o.scores.scope == "corridor", :);
            tc.verifyEqual([s.I, s.C, s.I_node, s.C_ridership], [r.I, r.C, r.I_node, r.C_ridership]);
            % Top-k: one printed row per metric; RWBC's ridership-weighted
            % Spearman mean over all systems is that of the reported
            % column (R.compare.topk.reported; tie-aware under D19)
            tc.verifyEqual(height(o.topkDisplay), 8);
            B = tc.R.compare.topk.byScale.F;
            b = B(B.metric == "RWBC" & B.scaleGroup == "All" & B.variable == tc.R.compare.topk.reported.F(1), :);
            t = o.topk(o.topk.metric == "RWBC" & o.topk.statistic == "Spearman", :);
            tc.verifyEqual(t.meanRidershipWeighted, b.meanRidershipWeighted);
            % The printed top-k rows (Supplementary Table 8) in the notation
            % of Supplementary Table 1 (audit D2), overlaps in percent
            tc.verifyEqual(o.topkDisplay.Statistic.', ["Overlap (%), $K=10$", "$\kappa$, $K=10$", ...
                "Jaccard index, $K=10$", "Overlap (%), $p=10\%$", "$\kappa$, $p=10\%$", ...
                "Spearman $r_s$", "RBO, chance-corrected, $\varphi=0.9$", ...
                "RBO, chance-corrected, $\varphi=0.98$"]);
            % The two rows of 14 Dec 2026 (code task 16): the Jaccard index of
            % the lists of K = 10 and the chance-corrected RBO at persistence
            % 0.98, each the row of R.compare.topk.byScale
            BTk = tc.R.compare.topk.byScale.T;
            j = BTk(BTk.metric == "RWBC" & BTk.scaleGroup == "All" & BTk.variable == "jaccard" & ...
                BTk.listType == "fixed" & abs(BTk.listParam - 10) < 1e-12, :);
            tj = o.topk(o.topk.metric == "RWBC" & o.topk.statistic == "Jaccard, K = 10", :);
            tc.verifyEqual([tj.meanUnweighted, tj.meanNodeWeighted, tj.meanRidershipWeighted, tj.median, tj.min, tj.max], ...
                [j.meanUnweighted, j.meanNodeWeighted, j.meanRidershipWeighted, j.median, j.min, j.max]);
            tc.verifyEqual(o.topkDisplay.Unweighted(3), compose("%.3f", j.meanUnweighted));
            b98 = B(B.metric == "RWBC" & B.scaleGroup == "All" & B.variable == "rboCC_p98", :);
            t98 = o.topk(o.topk.metric == "RWBC" & o.topk.statistic == "RBO (chance-corrected), phi = 0.98", :);
            tc.verifyEqual([t98.meanNodeWeighted, t98.median], [b98.meanNodeWeighted, b98.median]);
            tc.verifyEqual(o.topkDisplay.Median(8), compose("%.3f", b98.median));
            v = o.topk(o.topk.metric == "RWBC" & o.topk.statistic == "Overlap, K = 10", :);
            tc.verifyEqual(o.topkDisplay.Unweighted(1), compose("%.1f", 100 * v.meanUnweighted));
            % Two tables, three files each
            tc.verifyEqual(numel(o.files), 6);
        end

        function domirankTable(tc)
            % One row per network, the corridor and the 15 layers; sigma
            % and its grid index as printed from the stored diagnostics
            o = tableDomirank(tc.R, Folder=tc.Out);
            D = tc.R.metrics.domirankDiagnostics;
            tc.verifyEqual(height(o.display), 16);
            tc.verifyEqual(o.display.sigma, compose("%.4f", D.sigma));
            tc.verifyEqual(o.display.GridIndex, string(D.gridIndex));
            % Bipartite by two-colouring: a bipartite network has a
            % symmetric spectrum, not always the reverse (audit A14)
            T = o.table;
            tc.verifyTrue(all(T.symmetricSpectrum(T.bipartite)));
            yn = ["no"; "yes"];
            tc.verifyEqual(o.display.Bipartite, yn(1 + double(T.bipartite)));
        end

        function overlapChanceFigure(tc)
            % One point per list of the top-k table, at its chance level
            % k/N; one panel per metric; the files written
            o = figureOverlapChance(tc.R, Folder=tc.Out);
            T = tc.R.compare.topk.T;
            tc.verifyEqual(height(o.data), height(T));
            tc.verifyEqual(o.data.overlapChance, o.data.k ./ o.data.N, AbsTol=1e-12);
            tc.verifyEqual(numel(findobj(o.figure, "Type", "axes")), 6);
            tc.verifyTrue(all(isfile(o.files)));
            close(o.figure)
        end

        function decompositionFigure(tc)
            o = figureDecomposition(tc.R, Folder=tc.Out);
            % In each phase the user groups add up to the net change
            for p = ["recovery", "failure"]
                d = o.data.(p);
                tc.verifyEqual(d.own + d.cross + d.other, d.net, AbsTol=1e-10);
            end
            % The plotted recovery change of NYC Subway's own trips is the
            % stored decomposition's (a share of A_G(0)) in percent
            D = tc.R.compare.decomposition;
            r = D(D.metric == "RWBC" & D.phase == "recovery" & D.system == "NYC Subway", :);
            tc.verifyEqual(o.data.recovery.own(o.data.recovery.system == "NYC Subway"), 100 * r.dA_own, AbsTol=1e-12);
            close(o.figure)
        end

        function decompositionFigurePrint(tc)
            % Fig. 5 at print size (D88): two panels of one x range, and
            % three overlay axes (a header block over each panel and the
            % key), 183 by 96 mm
            o = figureDecomposition(tc.R, Display="manuscript", Print=true);
            s = figureDecomposition(tc.R);
            ax = findall(o.figure, "Type", "axes");
            tag = string(get(ax, "Tag"));
            tc.verifyEqual(nnz(tag == "necOverlay"), 3);
            pan = ax(~ismember(tag, ["necOverlay", "necLegend"]));
            tc.assertNumElements(pan, 2);
            tc.verifyEqual(pan(1).XLim, pan(2).XLim);
            tc.verifyEqual(o.figure.Position(3:4), [necStyle().print.double / 10, 9.6], AbsTol=0.05);
            % The values drawn are those of the screen figure
            tc.verifyEqual(o.data.recovery, s.data.recovery);
            tc.verifyEqual(o.data.failure, s.data.failure);
            close([o.figure, s.figure])
        end

        function configurationComparison(tc)
            % Five runs, the saved run the baseline (sorted first), with
            % the labels of runSet.m
            Cc = tc.C;
            tc.verifyEqual(height(Cc.runs), 5);
            tc.verifyEqual(Cc.runs.isBaseline, [true; false; false; false; false]);
            tc.verifyEqual(Cc.runs.label.', ["tau 0", "tau 2", "tau 0, complete overlap", ...
                "tau 0, layer only", "tau 2, layer only"]);
            % Every copy holds the baseline's results, so it agrees with it
            % exactly
            tc.verifyEqual(Cc.rankings.spearmanC0, ones(height(Cc.rankings), 1), AbsTol=1e-12);
            tc.verifyEqual(Cc.rankings.overlapC0, ones(height(Cc.rankings), 1));
            tc.verifyEqual(Cc.scores.dG, Cc.scores.dG0);
            % One rankings row per run, layer and metric
            tc.verifyEqual(height(Cc.rankings), 5 * 15 * 6);
        end

        function sensitivityTable(tc)
            % One row per configuration
            o = tableSensitivity(tc.C, tc.R, Folder=tc.Out);
            T = o.table;
            tc.verifyEqual(height(T), 5);
            % tau in minutes: each system's minutes per cost unit is
            % positive, the urban range ends at tau times the largest
            % urban value, and the baseline prints 0
            tc.verifyTrue(all(o.minutes.minutesPerUnit > 0));
            u = o.minutes.minutesPerUnit(o.minutes.scale == "Urban");
            tc.verifyEqual(T.tauUrbanMax, T.tau * max(u), AbsTol=1e-12);
            tc.verifyEqual(o.display.("tau min urban")(1), "0");
            % Each copy's connected top-10 lists are the baseline's
            tc.verifyEqual(T.OC0, 100 * ones(5, 1));
            % The local columns (audit A8): means over the systems of the
            % layer scores of RWBC under network efficiency
            s = tc.C.scores(tc.C.scores.metric == "RWBC" & tc.C.scores.measure == "efficiency" & ...
                tc.C.scores.id == tc.C.runs.id(1), :);
            tc.verifyEqual(T.RClocal(1), mean(s.S_C(s.phase == "recovery")), AbsTol=1e-12);
            tc.verifyEqual(T.DIlocal(1), mean(s.S_I(s.phase == "failure")), AbsTol=1e-12);
            % All rows agree, so the printed table keeps only the
            % configuration columns
            tc.verifyEqual(width(o.display), 5);
            tc.verifyTrue(all(isfile(o.files)));
        end

        function transferRemovalFigure(tc)
            % Four panels: rankings in a and b, corridor gains in c and d
            o = figureTransferRemoval(tc.C, Folder=tc.Out);
            tc.verifyEqual(numel(findobj(o.figure, "Type", "axes")), 4);
            tc.verifyEqual(unique(o.data.panel).', ["a", "b", "c", "d"]);
            % Points: six metrics x (two whole-station runs + one
            % complete-overlap run) in a and b; plus two layer-only runs in
            % c and d
            tc.verifyEqual(nnz(o.data.panel == "a"), 18);
            tc.verifyEqual(nnz(o.data.panel == "c"), 30);
            close(o.figure)
        end

        function transferRemovalFigurePrint(tc)
            % Fig. 7 at print size (D88): four panels, and five overlay
            % axes (a header block over each panel and the key). The
            % runs of the set all agree, so the limits, ticks and notes
            % are those of equal values. The values drawn are those of
            % the screen figure
            o = figureTransferRemoval(tc.C, Print=true);
            s = figureTransferRemoval(tc.C);
            ax = findall(o.figure, "Type", "axes");
            tag = string(get(ax, "Tag"));
            tc.verifyEqual(nnz(tag == "necOverlay"), 5);
            tc.verifyEqual(nnz(~ismember(tag, ["necOverlay", "necLegend"])), 4);
            tc.verifyEqual(o.data, s.data);
            close([o.figure, s.figure])
        end

        function displacementFigure(tc)
            % Fig. 6 at print size: six panels and the inset (tag "inset")
            o = figure5(tc.R, Print=true);
            fig = o.figure;
            drawnow
            inset = findall(fig, "Type", "axes", "Tag", "inset");
            tc.assertNumElements(inset, 1);
            ax = findall(fig, "Type", "axes");
            ax = ax(~ismember(string(get(ax, "Tag")), ["inset", "necLegend", "necOverlay"]));
            tc.assertNumElements(ax, 6);
            % Plot boxes, [x y w h] in points: the scale means' two square
            % and of one size; all six of one height (a point and a half
            % allows for the screen's pixels)
            B = zeros(6, 4);
            for i = 1:6
                B(i, :) = local_plotBox(ax(i));
            end
            ttl = arrayfun(@(a) join(string(a.Title.String), " "), ax);
            sm = startsWith(ttl, "Scale means");
            tc.assertEqual(nnz(sm), 2);
            tc.verifyEqual(B(sm, 3), B(sm, 4), "AbsTol", 1, "The scale means' plot boxes are not square.");
            tc.verifyLessThanOrEqual(range(B(sm, 3)), 1, "The scale means' plot boxes differ in size.");
            tc.verifyLessThanOrEqual(range(B(:, 4)), 1.5, "The six plot boxes differ in height.");
            % The inset with its tick labels (tight box) inside the plot
            % box of the failure means
            panel = ax(sm & endsWith(ttl, "Failure"));
            b = local_plotBox(panel);
            inset.Units = "points";
            ip = inset.Position;
            ti = inset.TightInset;
            t = [ip(1:2) - ti(1:2), ip(3:4) + ti(1:2) + ti(3:4)];
            tc.verifyGreaterThanOrEqual(t(1:2), b(1:2));
            tc.verifyLessThanOrEqual(t(1:2) + t(3:4), b(1:2) + b(3:4));
            % None of the panel's marks (markers, and 50 points along each
            % line) under the inset's tight box
            x = zeros(0, 1); y = zeros(0, 1);
            for h = findobj(panel, "Type", "line", "-or", "Type", "scatter").'
                xd = h.XData(:); yd = h.YData(:);
                if h.Type == "line" && numel(xd) == 2
                    w = linspace(0, 1, 50).';
                    xd = xd(1) + w * diff(xd); yd = yd(1) + w * diff(yd);
                end
                x = [x; xd]; y = [y; yd]; %#ok<AGROW>
            end
            tc.verifyNotEmpty(x);
            px = b(1) + (x - panel.XLim(1)) / diff(panel.XLim) * b(3);
            py = b(2) + (y - panel.YLim(1)) / diff(panel.YLim) * b(4);
            under = px > t(1) & px < t(1) + t(3) & py > t(2) & py < t(2) + t(4);
            tc.verifyFalse(any(under), "Marks of the failure means lie under the inset.");
            close(fig)
        end

        function rankShiftFigure(tc)
            % Fig. 3a at print size (D66): one plot axes of Rev1's printed
            % plot box and one necLegend.m legend above it
            o = figure3a(tc.R, Print=true);
            fig = o.figure;
            tc.addTeardown(@() close(fig));
            drawnow
            ax = findall(fig, "Type", "axes");
            isLeg = string(get(ax, "Tag")) == "necLegend";
            la = ax(isLeg);
            ax = ax(~isLeg);
            tc.assertNumElements(ax, 1);
            tc.assertNumElements(la, 1);
            ax.Units = "points";
            la.Units = "points";
            pt = 72 / 25.4;             % points per millimetre
            tc.verifyEqual(ax.InnerPosition(3:4), [24.8, 55.8] * pt, "AbsTol", 0.05 * pt);
            tc.verifyGreaterThanOrEqual(la.Position(2), ax.InnerPosition(2) + ax.InnerPosition(4));
            tc.verifyEqual(ax.XTick, [-0.6, -0.3, 0]);
            % Nothing meets, and nothing reaches past the figure's edges
            T = necOverlaps(fig, Print=false);
            tc.verifyEqual(height(T), 0, "Fig. 3a: " + strjoin(T.kind + ": " + T.a + " | " + T.b, "; "));
        end

        function inspectionOfOneRun(tc)
            % The six single-run figures (the run measured accessibility,
            % so 6a and 6b are drawn), each saved
            f = inspectionFigures(tc.R, Folder=fullfile(tc.Out, "insp1"));
            tc.verifyEqual([f.name], ["inspectTopkListSizes", "inspectTopkAgreement", "inspectWeighting", ...
                "inspectAccessibilityCurves", "inspectDecomposition", "inspectQuadrants"]);
            tc.verifyTrue(all(isfile(vertcat(f.files))));
        end

        function inspectionOfASet(tc)
            % The six multi-run figures of the set, each saved (Scope
            % "multi": without the baseline's single-run figures);
            % inspectTauRankings finds degree and DomiRank identical in
            % every configuration
            f = inspectionFigures(tc.Runs, Comparison=tc.C, Scope="multi", Folder=fullfile(tc.Out, "insp2"));
            tc.verifyEqual([f.name], ["inspectTauRankings", "inspectTauDemand", "inspectGatewayRanks", ...
                "inspectRidershipBound", "inspectLayerRemovalCurves", "inspectLayerRemovalScores"]);
            tc.verifyTrue(all(isfile(vertcat(f.files))));
            tc.verifyTrue(f(1).data.degreeDomirankInvariant);
        end

        function setsLeaveOutOtherRuns(tc)
            % A weighted-DomiRank copy of the run in the set: the comment
            % 3-4 items and the inspection figures leave it out with a
            % warning and compare the others (runSet.m's comparable runs;
            % tracker row 40)
            w = local_as(tc.R, "copy_weighted", 0, "sum", "station");
            w.cfg.domirank.adjacency = "weighted";
            runs = runSet([{tc.Runs.R}, {w}]);
            tc.verifyFalse(runs([runs.id] == "copy_weighted").comparable);
            tc.verifyEqual(nnz([runs.comparable]), numel(tc.Runs));
            items = tc.verifyWarning(@() makeConfigurationOutputs(runs, Folder=fullfile(tc.Out, "cfgW")), ...
                "makeConfigurationOutputs:runsLeftOut");
            tc.verifyEqual(height(items), 3);
            T = readtable(fullfile(tc.Out, "cfgW", "tables", "Configurations_runs.csv"), TextType="string");
            tc.verifyEqual(sort(T.id), sort([tc.Runs.id].'));
            f = tc.verifyWarning(@() inspectionFigures(runs, Scope="multi", Folder=fullfile(tc.Out, "insp3")), ...
                "inspectionFigures:runsLeftOut");
            tc.verifyNotEmpty(f);
        end

        function makeOutputsAddsRev2Items(tc)
            % Every item of the run, in a folder of its own; the six Rev2
            % items must be among them
            items = makeOutputs(tc.R, Folder=fullfile(tc.Out, "all"));
            need = ["Quadrant count table", "System-level table", "Weighted aggregates", ...
                "DomiRank settings table", "Overlap against k/N", "Decomposition figure"];
            tc.verifyEqual(setdiff(need, items.item), strings(1, 0));
        end

        function latexEscaping(tc)
            % _ and % are escaped outside $...$ and math is left as
            % written; the third line of the .tex file is the first row,
            % after two comment lines
            T = table("a_b", "$\rho_r$", "5%", VariableNames=["x", "y", "z"]);
            f = writeTableFiles(T, T, tc.Out, "Escape");
            tex = string(readlines(f(3)));
            tc.verifyEqual(tex(3), "a\_b & $\rho_r$ & 5\% \\");
        end
    end
end


function b = local_plotBox(ax)
%LOCAL_PLOTBOX  The plot box of an axes of figure5.m, [x y w h] in points
%   from the figure's lower-left corner (its tiled layout fills the figure).
u = ax.Units;
ax.Units = "points";
b = tightPosition(ax);
ax.Units = u;
end


function R = local_as(R, id, tau, rule, removal)
%LOCAL_AS  A copy of run R labelled as another configuration (its results unchanged).
%   R = LOCAL_AS(R, id, tau, rule, removal) sets the run id
%   R.manifest.runId and three settings that runSet.m labels: the
%   transfer penalty R.cfg.tau, the connected ridership rule
%   R.cfg.ridership.connected ("sum" or "largest") and the removal mode
%   R.cfg.removal ("station" or "layer"). Every other field, the results
%   included, stays the run's.
R.manifest.runId = id;
R.cfg.tau = tau;
R.cfg.ridership.connected = rule;
R.cfg.removal = removal;
end
