function items = makeOutputs(run, opts)
%MAKEOUTPUTS  Every table and figure of a run, from its saved results.
%
%   items = MAKEOUTPUTS(runDir) loads the run saved in runDir, a run folder
%   or run id as loadRun.m takes it, and draws its display items into
%   <folder>/tables and <folder>/figures, where <folder> is the run folder
%   it was read from (R.manifest.loadedFrom, outputFolder.m), wherever the
%   run was saved (since tracker row 40).
%   Figures are saved as .fig and 300-dpi .png (saveFigureFiles.m), tables
%   as .csv, _display.csv and .tex. The items, in the order drawn (item:
%   function, file names):
%     Tables
%       Table 1: table1.m, Table1
%       Supplementary Table 2: supplementaryTable2.m, TableS2
%       Results workbooks: writeWorkbook.m, NEC_resilience_summary_<m>.xlsx
%         for every measure m, NEC_topk_summary.xlsx and, for a run with
%         Rev2 tables or accessibility, NEC_comparison_summary.xlsx with
%         NEC_system_table.csv and NEC_domirank_settings.csv as they apply
%     Main-text figures, Figs. 4a, 4b and 5 for the run's first performance
%     measure (R.curves.measures(1))
%       Fig. 3a: figure3a.m, Fig3a_rankShift
%       Fig. 4a: figure4a.m, Fig4a_curveDifferences
%       Fig. 4b: figure4b.m, Fig4b_curves
%       Fig. 5: figure5.m, Fig5_displacement
%     Supplementary figures
%       Supplementary Fig. 1: supplementaryFigure1.m, FigS1_rankShiftBySystem
%       Supplementary Fig. 2: displacementAllMetrics.m, when the run
%         measured the efficiency, FigS2_displacementAll_efficiency
%       Supplementary Fig. 3: the same for the giant component ("gcc"),
%         FigS3_displacementAll_gcc
%       Supplementary Fig. 8: supplementaryFigure8.m, FigS8_stationDonut
%       Supplementary Fig. 9: supplementaryFigure9.m, FigS9a_ridershipCorridor,
%         FigS9b_ridershipLayers and FigS9_ridershipStats.csv
%     Rev2 display items of one run, when the comparison step wrote the Rev2
%     tables (R.compare.reporting and R.compare.quadrants: cfg.reporting =
%     "absoluteFirst"; tracker row 34)
%       Quadrant count table: tableQuadrantCounts.m, TableQuadrantCounts
%       System-level table: tableSystemLevel.m (efficiency), TableSystemLevel
%       Weighted aggregates: tableWeightedMeans.m (efficiency),
%         TableWeightedScores and TableWeightedTopk
%       DomiRank settings table: tableDomirank.m, TableDomiRank, when the run
%         holds R.metrics.domirankDiagnostics (tracker row 31)
%       Overlap against k/N: figureOverlapChance.m, FigOverlapChance
%       Decomposition figure: figureDecomposition.m (accessibility),
%         FigDecomposition, when the run measured accessibility
%         (R.compare.decomposition)
%   Figs. 1, 2 and 3b, Supplementary Fig. 4 and the interchange figure of
%   the Supplement are drawn outside MATLAB (ArcGIS Pro and PowerPoint); the
%   gravity-model items (Supplementary Tables 3-4, Figs. 5-7) come from the
%   experiment runner (tracker row 35). The items that compare several
%   configurations, the comment 3-4 figure and the table parallel to
%   Supplementary Table 4, are drawn by makeConfigurationOutputs.m.
%
%   items = MAKEOUTPUTS(R) does the same for a run state already in memory
%   (runPipeline.m, NEC_main.m), in the folders of outputFolder.m: under
%   results/unsaved/ of the repository for a run that was not saved.
%
%   A run of some metrics only (the experiment runner's RWBC-only gravity
%   runs, R.compare.subset; tracker row 35) has none of these items, which
%   compare the six metrics: its results enter makeConfigurationOutputs.m
%   and the gravity items of tracker row 45, and makeOutputs refuses it
%   with the error makeOutputs:subset.
%
%   items = MAKEOUTPUTS(___, Name=Value) sets
%     Folder       root folder of tables/ and figures/ (default: the run's,
%                  as above)
%     Diagnostics  also draw diagnosticFigures.m for the first measure into
%                  figures/diagnostics, item "Diagnostics" (default false)
%     Alluvial     with Diagnostics, also the 90 alluvial diagrams (false)
%     Inspection   also draw the single-run inspection figures of comments
%                  5 and 6 (inspectionFigures.m) into figures/inspection,
%                  item "Inspection figures" (default false; tracker row
%                  34, D40)
%     Close        close each figure once saved (default true)
%
% OUTPUT
%   items  table, one row per item: item (the name above), source (the
%          function), measure (the performance measure drawn, "" for none;
%          the run's measures for the workbooks) and files (the paths
%          written)
%
% See also NEC_MAIN, LOADRUN, SAVEFIGUREFILES, OUTPUTFOLDER,
%          MAKECONFIGURATIONOUTPUTS, INSPECTIONFIGURES, DIAGNOSTICFIGURES.

arguments
    run
    opts.Folder (1,1) string = ""
    opts.Diagnostics (1,1) logical = false
    opts.Alluvial (1,1) logical = false
    opts.Inspection (1,1) logical = false
    opts.Close (1,1) logical = true
end

% The run state: given, or read with its manifest (loadRun.m)
if isstruct(run)
    R = run;
else
    [R, m] = loadRun(string(run));
    R.manifest = m;
end
% The folders of the items: the run's (outputFolder.m) or under Folder
if opts.Folder == ""
    tablesDir = outputFolder(R, "tables");
    figuresDir = outputFolder(R, "figures");
else
    tablesDir = fullfile(opts.Folder, "tables");
    figuresDir = fullfile(opts.Folder, "figures");
end
% A run of some metrics only has none of these items (tracker row 35)
if isfield(R, "compare") && isfield(R.compare, "subset") && R.compare.subset
    error("makeOutputs:subset", ...
        "Run of the metrics %s only: its items come from makeConfigurationOutputs.m (tracker rows 35, 45).", ...
        strjoin(string(R.compare.metrics), ", "));
end
% The run's performance measures; Figs. 4a, 4b and 5 and the diagnostics
% draw the first. items collects one element per item (local_add)
measures = string(R.curves.measures);
first = measures(1);
items = struct("item", {}, "source", {}, "measure", {}, "files", {});

% Tables, written to tablesDir
items = local_add(items, "Table 1", "table1", "", table1(R, Folder=tablesDir), opts.Close);
items = local_add(items, "Supplementary Table 2", "supplementaryTable2", "", ...
    supplementaryTable2(R, Folder=tablesDir), opts.Close);
items = local_add(items, "Results workbooks", "writeWorkbook", strjoin(measures, ", "), ...
    struct("files", writeWorkbook(R, tablesDir)), opts.Close);

% Main-text figures, saved to figuresDir
items = local_add(items, "Fig. 3a", "figure3a", "", figure3a(R, Folder=figuresDir), opts.Close);
items = local_add(items, "Fig. 4a", "figure4a", first, figure4a(R, Measure=first, Folder=figuresDir), opts.Close);
items = local_add(items, "Fig. 4b", "figure4b", first, figure4b(R, Measure=first, Folder=figuresDir), opts.Close);
items = local_add(items, "Fig. 5", "figure5", first, figure5(R, Measure=first, Folder=figuresDir), opts.Close);

% Supplementary figures; Figs. 2 and 3 only for the measures the run has
items = local_add(items, "Supplementary Fig. 1", "supplementaryFigure1", "", ...
    supplementaryFigure1(R, Folder=figuresDir), opts.Close);
if any(measures == "efficiency")
    items = local_add(items, "Supplementary Fig. 2", "displacementAllMetrics", "efficiency", ...
        displacementAllMetrics(R, Measure="efficiency", Folder=figuresDir), opts.Close);
end
if any(measures == "gcc")
    items = local_add(items, "Supplementary Fig. 3", "displacementAllMetrics", "gcc", ...
        displacementAllMetrics(R, Measure="gcc", Folder=figuresDir), opts.Close);
end
items = local_add(items, "Supplementary Fig. 8", "supplementaryFigure8", "", ...
    supplementaryFigure8(R, Folder=figuresDir), opts.Close);
items = local_add(items, "Supplementary Fig. 9", "supplementaryFigure9", "", ...
    supplementaryFigure9(R, Folder=figuresDir), opts.Close);

% Rev2 display items of one run (tracker row 34), when the comparison step
% wrote the Rev2 tables (cfg.reporting = "absoluteFirst"); the DomiRank
% table needs its diagnostics (tracker row 31), the decomposition figure
% the accessibility measure (tracker row 28)
if isfield(R, "compare") && isfield(R.compare, "reporting") && isfield(R.compare, "quadrants")
    items = local_add(items, "Quadrant count table", "tableQuadrantCounts", "", ...
        tableQuadrantCounts(R, Folder=tablesDir), opts.Close);
    items = local_add(items, "System-level table", "tableSystemLevel", "efficiency", ...
        tableSystemLevel(R, Folder=tablesDir), opts.Close);
    items = local_add(items, "Weighted aggregates", "tableWeightedMeans", "efficiency", ...
        tableWeightedMeans(R, Folder=tablesDir), opts.Close);
    if isfield(R.metrics, "domirankDiagnostics")
        items = local_add(items, "DomiRank settings table", "tableDomirank", "", ...
            tableDomirank(R, Folder=tablesDir), opts.Close);
    end
    items = local_add(items, "Overlap against k/N", "figureOverlapChance", "", ...
        figureOverlapChance(R, Folder=figuresDir), opts.Close);
    if isfield(R.compare, "decomposition")
        items = local_add(items, "Decomposition figure", "figureDecomposition", "accessibility", ...
            figureDecomposition(R, Folder=figuresDir), opts.Close);
    end
end

% Inspection figures of one run (tracker row 34, D40), which close
% themselves under Close
if opts.Inspection
    ins = inspectionFigures(R, Folder=fullfile(figuresDir, "inspection"), Close=opts.Close);
    items = local_add(items, "Inspection figures", "inspectionFigures", "", ...
        struct("files", vertcat(ins.files)), opts.Close);
end

% Diagnostics of the first measure (diagnosticFigures.m), which close
% themselves under Close
if opts.Diagnostics
    d = diagnosticFigures(R, Measure=first, Alluvial=opts.Alluvial, ...
        Folder=fullfile(figuresDir, "diagnostics"), Close=opts.Close);
    items = local_add(items, "Diagnostics", "diagnosticFigures", first, ...
        struct("files", vertcat(d.files)), opts.Close);
end
% The items as a table, one row each
items = struct2table(items, AsArray=true);
end


function items = local_add(items, item, source, measure, out, closeTF)
%LOCAL_ADD  Record one output, and close its figures if asked.
%   items is the struct array of outputs so far; item, source and measure
%   name the output, its function and its measure ("" for none); out is
%   the function's result, whose files are recorded and whose figures
%   (out.figure, where present) are closed when closeTF is true. Returns
%   items with one element added.
items(end + 1) = struct("item", item, "source", source, "measure", measure, "files", out.files);
if closeTF && isfield(out, "figure")
    close(out.figure(isgraphics(out.figure)))
end
end
