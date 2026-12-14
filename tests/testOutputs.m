classdef (TestTags = {'Regression'}) testOutputs < matlab.unittest.TestCase
%TESTOUTPUTS  Tables and figures of a saved rev1 run against Rev1 (tracker row 22).
%
%   setenv("NEC_OUTPUTS_RUN", runDir)
%   results = runtests("tests/testOutputs.m");
%   table(results)
%
%   Draws every table and figure of the run saved in the folder named by
%   the environment variable NEC_OUTPUTS_RUN (or else NEC_REGRESSION_RUN)
%   with makeOutputs.m, diagnostics included, into a temporary folder, and
%   compares them with the Rev1 reference (tracker row 16; decision D32,
%   tier 1). The run must use the rev1 preset (the graph of 21 June 2026)
%   with both performance measures, as testRev1Regression.m requires, and
%   hold the results of the top-k step (tracker row 21).
%     tables    Table 1 against Section 12's ssT of run A and the
%               published table; Supplementary Table 2 and the ridership
%               statistics of Supplementary Fig. 9 against the published
%               values; the results workbooks against runs A (efficiency)
%               and B (giant component), cell for cell, and the top-k
%               workbook written
%     figures   the data of every plotted object (lines, markers, bars,
%               histograms, patches, reference lines, graph plots and text;
%               other objects by their class) of each figure against the
%               same figure of runs A, B or C, read from the saved .fig
%               files: Figs. 3a, 4b and 5, Supplementary Figs. 1, 2, 3, 8
%               and 9, the corridor maps, lambda_r, the degree
%               distributions and the curves of each layer. Fig. 4a, which
%               no Rev1 code drew, is checked against the definitions of
%               the archive copy of bosWashMain.m.
%   Inputs outside the repository: the saved run (no default) and the Rev1
%   reference store, the folder named by NEC_REV1_REFERENCE or else
%   NEC_rev1_reference beside the repository. Without either the tests are
%   skipped. Every test needs both (the class setup reads them), so the
%   class is tagged Regression (tracker row 40). About 4 minutes, most of
%   it loading the run and drawing the outputs.
%
% See also MAKEOUTPUTS, TESTREV1REGRESSION, TESTREV2OUTPUTS.

    properties (SetAccess = private)
        R         % the saved run
        Store     % Rev1 reference store
        Out       % temporary output folder
        Items     % makeOutputs's table
        Names     % necNames()
        Figures0  % figures open before the class, which its teardown leaves
    end

    methods (TestClassSetup)
        function makeAll(tc)
            import matlab.unittest.fixtures.PathFixture
            import matlab.unittest.fixtures.TemporaryFolderFixture
            % The figures already open, which the class teardown leaves open
            tc.Figures0 = findall(groot, "Type", "figure");
            % The repository's code folders on the path while the tests run
            root = string(fileparts(fileparts(mfilename("fullpath"))));
            tc.applyFixture(PathFixture(root));
            [~, folders] = necPaths(Add=false);
            tc.applyFixture(PathFixture(folders));
            tc.Names = necNames();
            % The Rev1 reference store and the saved run; skipped without them
            store = string(getenv("NEC_REV1_REFERENCE"));
            if store == ""
                store = fullfile(fileparts(root), "NEC_rev1_reference");
            end
            tc.assumeTrue(isfolder(store), "Rev1 reference store not found: " + store);
            tc.Store = store;
            runDir = string(getenv("NEC_OUTPUTS_RUN"));
            if runDir == ""
                runDir = string(getenv("NEC_REGRESSION_RUN"));
            end
            tc.assumeTrue(runDir ~= "", "Set NEC_OUTPUTS_RUN to a run saved with the rev1 preset.");
            % The run must be of the rev1 preset, with both measures and top-k
            [run, m] = loadRun(runDir);
            run.manifest = m;
            tc.fatalAssertEqual(run.cfg.preset, "rev1");
            tc.fatalAssertEqual(string(run.cfg.performance), ["efficiency", "gcc"]);
            tc.fatalAssertTrue(isfield(run.compare, "topk"), "The run predates the top-k step (tracker row 21).");
            tc.R = run;
            % Every table and figure, diagnostics included, drawn into a
            % temporary folder; the warning about table rows added with
            % default values is off while they are drawn
            tmp = tc.applyFixture(TemporaryFolderFixture);
            tc.Out = string(tmp.Folder);
            ws = warning("off", "MATLAB:table:RowsAddedExistingVars");
            c = onCleanup(@() warning(ws));
            tc.Items = makeOutputs(run, Folder=tc.Out, Diagnostics=true, Close=true);
            tc.log(1, sprintf("%d items written to %s", height(tc.Items), tc.Out));
        end
    end

    methods (TestClassTeardown)
        function closeFigures(tc)
            % The figures the class opened, hidden ones too, and no other
            % figure of the session (tracker row 40)
            open = findall(groot, "Type", "figure");
            delete(open(~ismember(open, tc.Figures0)));
        end
    end

    methods (Test)
        % --- Tables -----------------------------------------------------------
        function table1AgainstRev1(tc)
            % Table 1's values against run A's ssT (Section 12), exactly
            out = table1(tc.R);
            T = out.table;
            W = load(fullfile(tc.Store, "runs", "A_efficiency", "rev1ref_workspace.mat"), "ssT");
            ref = W.ssT;
            tc.verifyTrue(isequal(T.nodes, ref.Nodes));
            tc.verifyTrue(isequal(T.edges, ref.Edges));
            tc.verifyTrue(isequal(T.cycles, ref.Loops));
            tc.verifyTrue(isequal(T.meanDegree, ref.("Avg Degree")));
            tc.verifyTrue(isequaln(T.meanShortestPath, ref.("Avg Shortest Path")));
            tc.verifyTrue(isequal(string(T.system), string(ref.System)));
        end

        function table1AsPublished(tc)
            % Table 1 of the manuscript (Rev1). Five printed values differ in
            % the last digit from the Rev1 graph (ledger, Data issues): mean
            % degree of CT Rail (printed 1.910), Metro-North (1.983), NYC
            % Subway (2.231) and Washington Metro (2.083), and LIRR's mean
            % path (4.081 km).
            out = table1(tc.R);
            D = out.display;
            pub = ["Amtrak" "Intercity" "100" "100" "4" "2.000" "29.79"
                "MBTA Subway" "Urban" "126" "128" "6" "2.032" "0.8698"
                "NYC Subway" "Urban" "423" "472" "> 10^4" "2.231" "0.8155"
                "PATH" "Urban" "13" "14" "2" "2.154" "1.928"
                "SEPTA Metro" "Urban" "172" "176" "19" "2.047" "1.154"
                "Baltimore SL/LRL" "Urban" "47" "45" "0" "1.915" "1.566"
                "Washington Metro" "Urban" "97" "101" "7" "2.083" "2.165"
                "MBTA Commuter Rail" "Regional" "140" "140" "2" "2.000" "4.686"
                "CT Rail" "Regional" "22" "21" "0" "1.910" "11.60"
                "Metro-North Railroad" "Regional" "114" "113" "0" "1.983" "3.865"
                "Long Island Rail Road" "Regional" "125" "127" "6" "2.032" "4.081"
                "NJ Transit" "Regional" "167" "177" "146" "2.120" "4.911"
                "SEPTA Regional Rail" "Regional" "162" "162" "1" "2.000" "2.712"
                "MARC" "Regional" "42" "42" "1" "2.000" "8.421"
                "Virginia Railway Express" "Regional" "19" "18" "0" "1.895" "7.961"];
            got = [D.System, D.Scale, string(D.Nodes), string(D.Edges), D.Cycles, ...
                D.("Mean degree"), D.("Mean path (km)")];
            % The Rev1 graph's values where the print differs
            fix = ["CT Rail", "6", "1.909"; "Metro-North Railroad", "6", "1.982"; ...
                "NYC Subway", "6", "2.232"; "Washington Metro", "6", "2.082"; ...
                "Long Island Rail Road", "7", "4.080"];
            for i = 1:height(fix)
                pub(pub(:, 1) == fix(i, 1), double(fix(i, 2))) = fix(i, 3);
            end
            tc.verifyEqual(got, pub);
        end

        function supplementaryTable2AsPublished(tc)
            % Supplementary Table 2 as the Rev1 supplement printed it
            out = supplementaryTable2(tc.R);
            D = out.display;
            pub = ["22" "-0.359" "-0.203" "40" "9.80" "9.18"
                "125" "0.825" "0.830" "40" "22.45" "8.14"
                "42" "0.311" "0.229" "40" "12.70" "10.71"
                "140" "0.939" "0.859" "60" "13.40" "7.24"
                "114" "0.516" "0.395" "40" "27.95" "23.98"
                "167" "0.738" "0.655" "30" "48.75" "18.69"
                "162" "0.574" "0.500" "40" "34.90" "28.11"
                "19" "0.147" "0.123" "50" "5.70" "5.37"
                "100" "0.867" "0.773" "80" "6.05" "8.92"
                "47" "0.345" "0.301" "10" "15.95" "13.11"
                "126" "0.732" "0.662" "60" "9.45" "14.94"
                "423" "0.680" "0.548" "30" "66.05" "68.01"
                "13" "-0.181" "-0.103" "70" "4.80" "5.23"
                "172" "0.853" "0.722" "40" "22.20" "15.67"
                "97" "0.586" "0.452" "70" "12.20" "19.42"];
            tc.verifyEqual(D{:, 2:end}, pub);
        end

        function ridershipStatistics(tc)
            % The caption of Supplementary Fig. 9: mean 1,785,705, standard
            % deviation 5,900,427, median 517,228; New York Penn Station
            % ("Penn Station NYC" in the graph) 168,519,579.
            out = supplementaryFigure9(tc.R);
            close(out.figure)
            s = out.data.stats;
            tc.verifyEqual(round([s.mean, s.std, s.median, s.maxRidership]), ...
                [1785705, 5900427, 517228, 168519579]);
            tc.verifyEqual(s.maxStation, "Penn Station NYC");
        end

        function workbooksAgainstRev1(tc)
            % The results workbook of each measure against Rev1's (runs A and
            % B), sheet by sheet and cell for cell; the top-k workbook written
            runs = struct("efficiency", "A_efficiency", "gcc", "B_gcc");
            sheets = ["Mean_all", "Best_metrics", "rhor_GC", "rhor_SC", "Df_GC", "Df_SC", ...
                "rhor_GI", "rhor_SI", "Df_GI", "Df_SI"];
            for m = ["efficiency", "gcc"]
                f = fullfile(tc.Out, "tables", "NEC_resilience_summary_" + m + ".xlsx");
                ref = fullfile(tc.Store, "runs", runs.(m), "results", "NEC_resilience_summary.xlsx");
                tc.verifyTrue(isfile(f), f + " not written.");
                for s = sheets
                    A = readcell(f, Sheet=s);
                    B = readcell(ref, Sheet=s);
                    tc.verifyEqual(size(A), size(B), m + ", sheet " + s);
                    if isequal(size(A), size(B))
                        tc.verifyTrue(all(cellfun(@testOutputs.sameCell, A, B), "all"), ...
                            m + ", sheet " + s + ": cells differ.");
                    end
                end
            end
            tc.verifyTrue(isfile(fullfile(tc.Out, "tables", "NEC_topk_summary.xlsx")));
        end

        % --- Figures ----------------------------------------------------------
        function figuresAgainstRev1(tc)
            % Each figure of figureMap against its Rev1 figure, plotted object
            % by plotted object (figureData)
            map = testOutputs.figureMap(tc.Names);
            counts = zeros(height(map), 1);
            for i = 1:height(map)
                % The output (in figures/ or figures/diagnostics/) and the
                % Rev1 figure
                if map.folder(i) == ""
                    f = fullfile(tc.Out, "figures", map.file(i) + ".fig");
                else
                    f = fullfile(tc.Out, "figures", map.folder(i), map.file(i) + ".fig");
                end
                ref = fullfile(tc.Store, "runs", map.run(i), "rev1ref_figures", map.ref(i) + ".fig");
                tc.verifyTrue(isfile(f), map.file(i) + ".fig not written.");
                tc.assertTrue(isfile(ref), "Missing reference " + ref);
                if ~isfile(f), continue, end
                % The data of both figures, compared object by object
                a = openfig(f, "invisible");
                b = openfig(ref, "invisible");
                [da, db] = deal(testOutputs.figureData(a), testOutputs.figureData(b));
                close([a, b])
                tc.verifyGreaterThan(numel(db), 0, map.file(i) + ": no plotted objects in the reference");
                tc.verifyEqual(numel(da), numel(db), map.file(i) + ": number of plotted objects");
                counts(i) = numel(db);
                n = min(numel(da), numel(db));
                bad = strings(0, 1);
                for j = 1:n
                    if ~isequaln(da{j}, db{j})
                        bad(end + 1) = "object " + j + " (" + da{j}{1} + ")"; %#ok<AGROW>
                    end
                end
                tc.verifyEmpty(bad, map.file(i) + " vs " + map.run(i) + "/" + map.ref(i) + ": " + strjoin(bad, ", "));
            end
            tc.log(1, sprintf("%d figures, %d plotted objects compared", height(map), sum(counts)));
        end

        function figure4aFromTheArchiveDefinitions(tc)
            % Fig. 4a's data against the archive's definitions, computed here:
            % the connected-order minus the isolated-order RWBC efficiency
            % curve on 1,000 points (three layers, both scopes), the urban (S)
            % and regional (G) means, and zero at both ends of every curve
            out = figure4a(tc.R, Measure="efficiency");
            close(out.figure)
            d = out.data;
            E = tc.R.curves.efficiency.rwbc;
            tc.verifyEqual(d.xlq, linspace(0, 1, 1000));
            for k = [1 9 12]
                for c = 1:2
                    x = E{k, c};
                    tc.verifyEqual(d.EDq{k, c}, interp1(linspace(0, 1, size(x, 2)), x(1, :) - x(2, :), d.xlq));
                end
            end
            tc.verifyEqual(d.EDqUrbSsAvg, mean(vertcat(d.EDq{10:15, 2}), 1));
            tc.verifyEqual(d.EDqComGsAvg, mean(vertcat(d.EDq{1:8, 1}), 1));
            % The curves start and end at zero difference (both orders start
            % from the intact network and end restored).
            tc.verifyEqual(cellfun(@(x) x(1), d.EDq), zeros(15, 2));
            tc.verifyEqual(cellfun(@(x) x(end), d.EDq), zeros(15, 2), "AbsTol", 1e-12);
        end
    end

    methods (Static)
        function map = figureMap(names)
            %FIGUREMAP  Each output figure and its Rev1 counterpart.
            %   map = FIGUREMAP(names) is a table, one row per figure: file
            %   (the output's name), run (the Rev1 run: A_efficiency, B_gcc
            %   or C_top10), ref (the Rev1 figure's name) and folder ("" or
            %   "diagnostics"); names is necNames().
            file = ["Fig3a_rankShift"; "Fig4b_curves"; "Fig5_displacement"; ...
                "FigS1_rankShiftBySystem"; "FigS2_displacementAll_efficiency"; ...
                "FigS3_displacementAll_gcc"; "FigS8_stationDonut"; ...
                "FigS9a_ridershipCorridor"; "FigS9b_ridershipLayers"; ...
                "Diag_map_basic"; "Diag_map_efficiency"; "Diag_map_betweenness"; ...
                "Diag_map_ridership"; "Diag_map_rwbc"; "Diag_lambdaR_efficiency"; ...
                "Diag_degreeDistributions"];
            run = ["A_efficiency"; "A_efficiency"; "A_efficiency"; "C_top10"; "A_efficiency"; ...
                "B_gcc"; "A_efficiency"; "A_efficiency"; "A_efficiency"; repmat("A_efficiency", 7, 1)];
            ref = ["fig031_Rank_Change_Summary"; "fig009"; ...
                "fig032_Displacement_scatter_plot_cls_btw_diff_fail_recov"; "fig008"; ...
                "fig034_Displacement_scatter_plot_all"; "fig026_Displacement_scatter_plot_all"; ...
                "fig004_Boston_Washington_viz_donut"; "fig029_NEC_ridership_distribution"; ...
                "fig030_Indv_ridership_distributions"; "fig001_Boston_Washington_viz_basic"; ...
                "fig002_Boston_Washington_viz_efficiency"; "fig003_Boston_Washington_viz_betweenness"; ...
                "fig005_Boston_Washington_viz_ridership"; ...
                "fig006_Boston_Washington_viz_ridership_weighted_betweenness_centrality"; ...
                "fig027"; "fig028_Degree_distributions"];
            folder = [repmat("", 9, 1); repmat("diagnostics", 7, 1)];
            % The curves of each layer: run A's figures 12-26, in layer order
            k = (1:height(names.layers)).';
            file = [file; "Diag_curves_" + names.layers.short + "_efficiency"];
            run = [run; repmat("A_efficiency", numel(k), 1)];
            ref = [ref; compose("fig%03d", 11 + k)];
            folder = [folder; repmat("diagnostics", numel(k), 1)];
            map = table(file, run, ref, folder);
        end

        function D = figureData(fig)
            %FIGUREDATA  Data of every plotted object of a figure.
            %   D = FIGUREDATA(fig) is a cell row, one cell per child of each
            %   axes of fig, in the order of findall and of each axes'
            %   Children (front to back): the class and the data compared,
            %   XData and YData (lines, scatter, areas, stairs, bars;
            %   patches with Vertices; graph plots with MarkerSize and
            %   NodeColor), Data and BinEdges (histograms), Value (reference
            %   lines), or Position and String (text); other objects by class.
            D = {};
            ax = findall(fig, "Type", "axes");
            for a = ax(:).'
                ch = a.Children;
                for c = ch(:).'
                    switch class(c)
                        case {'matlab.graphics.chart.primitive.Line', ...
                                'matlab.graphics.chart.primitive.Scatter', ...
                                'matlab.graphics.chart.primitive.Area', ...
                                'matlab.graphics.chart.primitive.Stair'}
                            D{end + 1} = {class(c), c.XData, c.YData}; %#ok<AGROW>
                        case 'matlab.graphics.chart.primitive.Bar'
                            D{end + 1} = {class(c), c.XData, c.YData}; %#ok<AGROW>
                        case 'matlab.graphics.chart.primitive.Histogram'
                            D{end + 1} = {class(c), c.Data, c.BinEdges}; %#ok<AGROW>
                        case 'matlab.graphics.primitive.Patch'
                            D{end + 1} = {class(c), c.XData, c.YData, c.Vertices}; %#ok<AGROW>
                        case 'matlab.graphics.chart.decoration.ConstantLine'
                            D{end + 1} = {class(c), c.Value}; %#ok<AGROW>
                        case 'matlab.graphics.chart.primitive.GraphPlot'
                            D{end + 1} = {class(c), c.XData, c.YData, c.MarkerSize, c.NodeColor}; %#ok<AGROW>
                        case 'matlab.graphics.primitive.Text'
                            D{end + 1} = {class(c), c.Position, string(c.String)}; %#ok<AGROW>
                        otherwise
                            D{end + 1} = {class(c)}; %#ok<AGROW>
                    end
                end
            end
        end

        function tf = sameCell(a, b)
            %SAMECELL  Equal workbook cells (numbers exactly, text as strings).
            %   tf = SAMECELL(a, b) for two cells of readcell: numbers by
            %   isequaln, text as strings, missing equal to missing, logicals
            %   by value; any other pair differs.
            if isnumeric(a) && isnumeric(b)
                tf = isequaln(a, b);
            elseif (ischar(a) || isstring(a)) && (ischar(b) || isstring(b))
                tf = string(a) == string(b);
            elseif isa(a, "missing") && isa(b, "missing")
                tf = true;
            elseif islogical(a) && islogical(b)
                tf = a == b;
            else
                tf = false;
            end
        end
    end
end
