function items = makeConfigurationOutputs(runs, opts)
%MAKECONFIGURATIONOUTPUTS  The display items that compare configurations (comments 3-4).
%
%   items = MAKECONFIGURATIONOUTPUTS(runs, Folder=folder) draws the display
%   items of comments 3 and 4 (tracker row 34) from a set of saved runs
%   that differ in transfer penalty, connected ridership rule or removal
%   mode, one of them the baseline, into <folder>/tables and
%   <folder>/figures. runs is a run set (runSet.m), or what runSet.m takes
%   (run folders, run ids or run states), which then goes through runSet.m
%   and its baseline rule: tau 0, summed ridership, whole-station removal,
%   the gravity model power 1.5, the preset's DomiRank adjacency and every
%   metric of the set (tracker row 40, D50); to name another baseline, pass
%   runSet(..., Baseline=b). The items, in the order written (item:
%   function, files):
%     Configuration comparison: compareConfigurations.m (lists of 10),
%       tables/Configurations_runs.csv, _rankings.csv and _scores.csv
%     Table parallel to Supplementary Table 4: tableSensitivity.m, for
%       Metric and Measure, with tau in minutes from the baseline run's
%       links: tables/TableSensitivity.csv, _display.csv and .tex
%     Comment 3-4 figure: figureTransferRemoval.m, for Measure:
%       figures/FigTransferRemoval.fig and .png
%   Only the runs comparable with the baseline (runSet.m: the same gravity
%   model, the preset's DomiRank adjacency and every metric of the set)
%   enter the items, which compare tau, ridership rule and removal mode.
%   The others, such as the weighted-DomiRank run and the RWBC-only
%   gravity runs of the rev2 set, are left out with the warning
%   makeConfigurationOutputs:runsLeftOut (tracker row 40), so the whole
%   rev2 set can be passed.
%
%   items = MAKECONFIGURATIONOUTPUTS(___, Name=Value) also sets
%     Metric       metric of the table (default "RWBC")
%     Measure      performance measure of the table and of the figure's
%                  panels c and d (default "efficiency")
%     Inspection   also draw the multi-run inspection figures of comments 3
%                  and 4 (inspectionFigures.m, Scope "multi") into
%                  figures/inspection, item "Inspection figures" (default
%                  false; tracker row 34, D40)
%     Close        close each figure once saved (default true)
%   The folder is required: the items belong to no single run.
%
% OUTPUT
%   items  table, one row per item: item (the name above), source (the
%          function), measure ("" for the comparison and the inspection
%          figures) and files (the paths written)
%
% See also RUNSET, COMPARECONFIGURATIONS, TABLESENSITIVITY,
%          FIGURETRANSFERREMOVAL, MAKEOUTPUTS, INSPECTIONFIGURES.

arguments
    runs
    opts.Folder (1,1) string
    opts.Metric (1,1) string = "RWBC"
    opts.Measure (1,1) string = "efficiency"
    opts.Inspection (1,1) logical = false
    opts.Close (1,1) logical = true
end

% The run set with its baseline (runSet.m), unless given as one
if ~isstruct(runs) || ~isfield(runs, "isBaseline")
    runs = runSet(runs);
end
% Only the runs comparable with the baseline (runSet.m, tracker row 40);
% the others are named in a warning and left out
if isfield(runs, "comparable") && ~all([runs.comparable])
    warning("makeConfigurationOutputs:runsLeftOut", ...
        "Left out, as they differ from the baseline in more than tau, ridership and removal: %s.", ...
        strjoin([runs(~[runs.comparable]).id], ", "));
    runs = runs([runs.comparable]);
end
% The folders of the items; saveFigureFiles.m creates figures/
tablesDir = fullfile(opts.Folder, "tables");
figuresDir = fullfile(opts.Folder, "figures");
if ~isfolder(tablesDir), mkdir(tablesDir); end
% Each run against the baseline (compareConfigurations.m), written as CSV
C = compareConfigurations(runs);
f = fullfile(tablesDir, "Configurations_" + ["runs"; "rankings"; "scores"] + ".csv");
writetable(C.runs, f(1));
writetable(C.rankings, f(2));
writetable(C.scores, f(3));
% The baseline's run state, whose links give the table's minutes per cost
% unit
base = runs([runs.isBaseline]).R;
% The items, one element each, starting with the comparison
items = struct("item", {}, "source", {}, "measure", {}, "files", {});
items(end + 1) = struct("item", "Configuration comparison", "source", "compareConfigurations", ...
    "measure", "", "files", f);
% The table parallel to Supplementary Table 4, and the comment 3-4 figure,
% closed under Close
t = tableSensitivity(C, base, Metric=opts.Metric, Measure=opts.Measure, Folder=tablesDir);
items(end + 1) = struct("item", "Table parallel to Supplementary Table 4", "source", "tableSensitivity", ...
    "measure", opts.Measure, "files", t.files);
g = figureTransferRemoval(C, Measure=opts.Measure, Folder=figuresDir);
items(end + 1) = struct("item", "Comment 3-4 figure", "source", "figureTransferRemoval", ...
    "measure", opts.Measure, "files", g.files);
if opts.Close, close(g.figure); end
% The multi-run inspection figures of comments 3 and 4 (tracker row 34,
% D40), which close themselves under Close
if opts.Inspection
    ins = inspectionFigures(runs, Comparison=C, Scope="multi", Folder=fullfile(figuresDir, "inspection"), Close=opts.Close);
    items(end + 1) = struct("item", "Inspection figures", "source", "inspectionFigures", ...
        "measure", "", "files", vertcat(ins.files));
end
% The items as a table, one row each
items = struct2table(items, AsArray=true);
end
