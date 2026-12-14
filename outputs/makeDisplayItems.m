function items = makeDisplayItems(setFolder, opts)
%MAKEDISPLAYITEMS  Every figure and table of the Rev2 manuscript and Supplement, from the saved analysis runs.
%
%   items = MAKEDISPLAYITEMS(setFolder) draws the display items of the
%   Rev2 manuscript and Supplement in the numbering of decision D58 (as
%   confirmed in D62), from the runs the experiment runner saved in
%   setFolder (default results/rev2 of the repository; tracker rows 44-50),
%   into the folder Folder (default results/rev2_display), in three
%   subfolders: main/, supplement/ and data/. Each item's files take the
%   stem of necNames().items: figures as .fig, 300-dpi .png
%   (saveFigureFiles.m) and vector .pdf, tables as .csv, _display.csv and
%   .tex (writeTableFiles.m). The items and the runs they read:
%     baseline        Table 1, Fig. 3a, Fig. 3b's alluvial panels and
%                     station list (figure3b.m), Fig. 4 (4a, 4b and their
%                     composite, compositeFigure.m, D64), Fig. 5 (the
%                     decomposition, manuscript display), Fig. 6 (figure5.m),
%                     Supplementary Figs. 1-3, 8, 9 (9a, 9b and their
%                     composite) and 11, Supplementary Tables 2, 7, 8 and 10
%     gravity         the baseline and the 22 gravity runs: Table 2 and
%                     Supplementary Table 9 with D28's sign test as amended
%                     (signRobustQuadrants.m), Supplementary Tables 3-4 and
%                     Figs. 5-7, and Supplementary Data 3 (proposed: the
%                     system-level table of every measure, phase and metric,
%                     writeWorkbook.m with the sign test)
%     configurations  the baseline and the comment 3-4 runs (tau 1-8, the
%                     complete-overlap rule alone and with tau 8,
%                     layer-only removal at tau 0 and 2): Fig. 7 and
%                     Supplementary Table 6
%   The items drawn outside MATLAB (Figs. 1, 2 and 8, Supplementary Figs. 4
%   and 10, the artwork of Fig. 3b) and those typed in the manuscript
%   (Supplementary Tables 1 and 5) are listed in the index with no files.
%   Every function call is that of the function named in the index; no
%   panel is edited after it is drawn (tracker row 55).
%
%   items = MAKEDISPLAYITEMS(___, Name=Value) sets
%     Folder  output folder (default <repository>/results/rev2_display)
%     Copy    also copy the whole output folder to this folder, e.g. the
%             author's figure folder (default "", no copy)
%     Close   close each figure once saved (default true)
%     Print   draw the figures at print size in the print style of
%             decision D65 (default true): Nature's widths (183 mm; 42 mm
%             for each panel of Fig. 3b; Fig. 3a at Rev1's printed size,
%             a 24.8-by-55.8-mm plot box, D66), words in Arial and math
%             in LaTeX (necTypeset.m), PNGs and PDFs at the figures' own
%             size; false draws the screen figures of tracker row 55.
%             With Print, every figure is checked for elements
%             that meet (necOverlaps.m), and the findings are written to
%             <Folder>/overlaps.csv (figure, kind, a, b, overlap; no rows
%             when nothing meets).
%
% OUTPUT
%   items  necNames().items with three more columns: files (the paths
%          written, relative to Folder, separated by ";"), runs (the run ids
%          read) and note; also written as <Folder>/items.csv
%
% See also NECNAMES, MAKEOUTPUTS, MAKECONFIGURATIONOUTPUTS,
%          MAKEANALYSISOUTPUTS, COMPOSITEFIGURE, SIGNROBUSTQUADRANTS.

arguments
    setFolder (1,1) string = ""
    opts.Folder (1,1) string = ""
    opts.Copy (1,1) string = ""
    opts.Close (1,1) logical = true
    opts.Print (1,1) logical = true
end
root = necPaths(Add=false);
if setFolder == ""
    setFolder = fullfile(root, "results", "rev2");
end
if opts.Folder == ""
    opts.Folder = fullfile(root, "results", "rev2_display");
end
F = struct("main", fullfile(opts.Folder, "main"), "supplement", fullfile(opts.Folder, "supplement"), ...
    "data", fullfile(opts.Folder, "data"));
for f = string(fieldnames(F)).'
    if ~isfolder(F.(f)), mkdir(F.(f)); end
end
% The overlap findings of the figures (necOverlaps.m), gathered as each
% figure is saved (local_pdfs)
setappdata(groot, "necDisplayOverlaps", table());
nm = necNames();
items = nm.items;
items.files = strings(height(items), 1);
items.runs = strings(height(items), 1);
items.note = strings(height(items), 1);
stem = @(no) items.stem(items.number == no);

% --- The runs ------------------------------------------------------------
d = dir(setFolder);
ids = string({d([d.isdir]).name});
% (a run the runner superseded keeps its folder, as <id>__superseded_<time>)
ids = ids(~startsWith(ids, ".") & ids ~= "_work" & ~contains(ids, "__superseded"));
runDir = @(x) fullfile(setFolder, x);
[Rb, mb] = loadRun(runDir("baseline"));
Rb.manifest = mb;
grav = ids(startsWith(ids, "grav_"));
Sg = runSet(runDir(["baseline", grav]));
Cg = compareConfigurations(Sg);
gravIds = [Sg(~[Sg.isBaseline]).id];
other = gravIds(gravIds ~= "grav_power_1.50");
Q = signRobustQuadrants(Rb, {Sg(ismember([Sg.id], other)).R});
confIds = ["baseline", "tau1", "tau2", "tau4", "tau8", "largest_tau0", "joint_tau8_largest", ...
    "layer_tau0", "layer_tau2"];
Sc = runSet(runDir(confIds));
Cc = compareConfigurations(Sc);
src = struct("baseline", "baseline", "gravity", strjoin(["baseline", grav], ", "), ...
    "configurations", strjoin(confIds, ", "), "none", "");

% --- Main text -----------------------------------------------------------
m = F.main;
t = table1(Rb, Folder=m);
items = local_set(items, "Table 1", local_rename(t.files, "Table1", stem("Table 1")), src, opts.Folder);
o = figure3a(Rb, Folder=m, Name=stem("Fig. 3a"), Print=opts.Print);
items = local_fig(items, "Fig. 3a", o, m, stem("Fig. 3a"), src, opts);
o = figure3b(Rb, Folder=m, Name=stem("Fig. 3b"), Print=opts.Print);
files = [o.files; local_pdfs(o.figure, m, local_stems(o.files))];
local_close(o.figure, opts.Close);
items = local_set(items, "Fig. 3b", files, src, opts.Folder, "The alluvial panels and the station list " + ...
    "(class and colour, coordinates) for re-laying the artwork; the circle maps and the annotations of " + ...
    "panel a are the author's (D64).");
o = tableQuadrantCounts(Rb, SignRobust=Q, Folder=m, Name=stem("Table 2"));
items = local_set(items, "Table 2", o.files, src, opts.Folder, "Exact counts, then the counts under " + ...
    "D28's sign test (" + numel(Q.runs) + " gravity runs, " + numel(Q.metrics) + " of the 6 metrics tested) and the " + ...
    "cases it sets to no change. The manuscript types " + ...
    "this table with registry macros.");
% Fig. 4: panels a and b, then the composite (D64)
a = figure4a(Rb, Measure="efficiency", Print=opts.Print);
b = figure4b(Rb, Measure="efficiency", Print=opts.Print);
files = [saveFigureFiles(a.figure, m, "Fig4a_curveDifferences"); local_pdfs(a.figure, m, "Fig4a_curveDifferences"); ...
    saveFigureFiles(b.figure, m, "Fig4b_curves"); local_pdfs(b.figure, m, "Fig4b_curves")];
c = compositeFigure([a.figure, b.figure], Layout="rows", Folder=m, Name=stem("Fig. 4"));
files = [files; c.files; local_pdfs(c.figure, m, stem("Fig. 4"))];
local_close([a.figure, b.figure, c.figure], opts.Close);
items = local_set(items, "Fig. 4", files, src, opts.Folder, "Composite of 4a and 4b built in code " + ...
    "(compositeFigure.m); network efficiency.");
o = figureDecomposition(Rb, Display="manuscript", Folder=m, Name=stem("Fig. 5"), Print=opts.Print);
items = local_fig(items, "Fig. 5", o, m, stem("Fig. 5"), src, opts);
o = figure5(Rb, Measure="efficiency", Folder=m, Name=stem("Fig. 6"), Print=opts.Print);
items = local_fig(items, "Fig. 6", o, m, stem("Fig. 6"), src, opts);
o = figureTransferRemoval(Cc, Measure="efficiency", Folder=m, Name=stem("Fig. 7"), ...
    Print=opts.Print);
items = local_fig(items, "Fig. 7", o, m, stem("Fig. 7"), src, opts, "Network efficiency; Spearman with " + ...
    "the baseline in a, the runs' own isolated-connected overlap in b (D19).");

% --- Supplement ----------------------------------------------------------
s = F.supplement;
o = supplementaryFigure1(Rb, Folder=s, Name=stem("Supplementary Fig. 1"), Print=opts.Print);
items = local_fig(items, "Supplementary Fig. 1", o, s, stem("Supplementary Fig. 1"), src, opts);
o = supplementaryTable2(Rb, Folder=s, Name=stem("Supplementary Table 2"));
items = local_set(items, "Supplementary Table 2", o.files, src, opts.Folder, "With the Chance and kappa columns.");
o = displacementAllMetrics(Rb, Measure="efficiency", Folder=s, Name=stem("Supplementary Fig. 2"), ...
    Print=opts.Print);
items = local_fig(items, "Supplementary Fig. 2", o, s, stem("Supplementary Fig. 2"), src, opts);
o = displacementAllMetrics(Rb, Measure="gcc", Folder=s, Name=stem("Supplementary Fig. 3"), ...
    Print=opts.Print);
items = local_fig(items, "Supplementary Fig. 3", o, s, stem("Supplementary Fig. 3"), src, opts);
t3 = supplementaryTable3(Sg, Folder=s, Name=stem("Supplementary Table 3"));
items = local_set(items, "Supplementary Table 3", t3.files, src, opts.Folder, "Within and cross shares " + ...
    "by the shared-system rule (D21).");
o = supplementaryFigure5(t3.table, Folder=s, Name=stem("Supplementary Fig. 5"), Print=opts.Print);
items = local_fig(items, "Supplementary Fig. 5", o, s, stem("Supplementary Fig. 5"), src, opts);
o = supplementaryFigure6(Cg, Folder=s, Name=stem("Supplementary Fig. 6"), Print=opts.Print);
items = local_fig(items, "Supplementary Fig. 6", o, s, stem("Supplementary Fig. 6"), src, opts, ...
    "Four panels: within-run and run-to-baseline r_s and top-10 overlap; Rev1's caption also names " + ...
    "Kendall correlations and displacement, which neither figure draws.");
o = supplementaryFigure7(runDir(["baseline", grav]), Measure="efficiency", Folder=s, ...
    Name=stem("Supplementary Fig. 7"), Print=opts.Print);
items = local_fig(items, "Supplementary Fig. 7", o, s, stem("Supplementary Fig. 7"), src, opts, ...
    "Mean corridor scores against theta (a, b) and the curves' range over the 22 models (c, d); each " + ...
    "panel labelled by what it plots (Rev1's labels were swapped).");
o = supplementaryTable4(Cg, Measure="efficiency", Folder=s, Name=stem("Supplementary Table 4"));
items = local_set(items, "Supplementary Table 4", o.files, src, opts.Folder);
o = supplementaryFigure8(Rb, Folder=s, Name=stem("Supplementary Fig. 8"), Print=opts.Print);
items = local_fig(items, "Supplementary Fig. 8", o, s, stem("Supplementary Fig. 8"), src, opts);
o = supplementaryFigure9(Rb, Folder=s, Name="SuppFig9", Print=opts.Print);
c = compositeFigure(o.figure, Layout="rows", Folder=s, Name=stem("Supplementary Fig. 9"));
files = [o.files; local_pdfs(o.figure, s, local_stems(o.files)); ...
    c.files; local_pdfs(c.figure, s, stem("Supplementary Fig. 9"))];
local_close([o.figure, c.figure], opts.Close);
items = local_set(items, "Supplementary Fig. 9", files, src, opts.Folder, "Composite of 9a and 9b built " + ...
    "in code; the caption's statistics in SuppFig9_ridershipStats.csv.");
o = tableSensitivity(Cc, Rb, Metric="RWBC", Measure="efficiency", Folder=s, ...
    Name=stem("Supplementary Table 6"));
items = local_set(items, "Supplementary Table 6", o.files, src, opts.Folder, "RWBC and network efficiency; " + ...
    "columns equal in every row are left out (" + strjoin(o.dropped, ", ") + ").");
o = figureOverlapChance(Rb, Folder=s, Name=stem("Supplementary Fig. 11"), Print=opts.Print);
items = local_fig(items, "Supplementary Fig. 11", o, s, stem("Supplementary Fig. 11"), src, opts);
o = tableWeightedMeans(Rb, Measure="efficiency", Folder=s);
files = [local_rename(o.files(contains(o.files, "TableWeightedScores")), "TableWeightedScores", ...
    stem("Supplementary Table 7")); local_rename(o.files(contains(o.files, "TableWeightedTopk")), ...
    "TableWeightedTopk", stem("Supplementary Table 8"))];
items = local_set(items, "Supplementary Table 7", files(contains(files, stem("Supplementary Table 7"))), src, opts.Folder);
items = local_set(items, "Supplementary Table 8", files(contains(files, stem("Supplementary Table 8"))), src, opts.Folder);
o = tableSystemLevel(Rb, Measure="efficiency", Metric="RWBC", SignRobust=Q, Folder=s, ...
    Name=stem("Supplementary Table 9"));
items = local_set(items, "Supplementary Table 9", o.files, src, opts.Folder, "Sign-robust column: D28's " + ...
    "sign test as amended.");
o = tableDomirank(Rb, Folder=s, Name=stem("Supplementary Table 10"));
items = local_set(items, "Supplementary Table 10", o.files, src, opts.Folder);

% --- Data ----------------------------------------------------------------
files = writeWorkbook(Rb, F.data, SignRobust=Q);
files = files(endsWith(files, ["NEC_system_table.csv", "NEC_comparison_summary.xlsx"]));
files(1) = local_rename(files(1), "NEC_system_table", stem("Supplementary Data 3"));
items = local_set(items, "Supplementary Data 3", files, src, opts.Folder, "Proposed in the preliminary " + ...
    "draft; NEC_comparison_summary.xlsx holds the counts and cases of the sign test. The folder also " + ...
    "holds the baseline's other workbooks (writeWorkbook.m).");

% --- Items drawn outside MATLAB or typed in the manuscript ---------------
for no = items.number(ismember(items.drawnBy, ["static artwork", "text"])).'
    items.note(items.number == no) = "Not drawn by code: " + items.drawnBy(items.number == no) + ".";
end
writetable(items, fullfile(opts.Folder, "items.csv"));
% The overlap findings of the print figures
ov = getappdata(groot, "necDisplayOverlaps");
rmappdata(groot, "necDisplayOverlaps");
if opts.Print
    if isempty(ov)
        ov = table(strings(0, 1), strings(0, 1), strings(0, 1), strings(0, 1), zeros(0, 1), ...
            VariableNames=["figure", "kind", "a", "b", "overlap"]);
    end
    writetable(ov, fullfile(opts.Folder, "overlaps.csv"));
end
if opts.Copy ~= ""
    copyfile(opts.Folder, opts.Copy);
end
end


function items = local_fig(items, no, o, folder, stemName, src, opts, note)
%LOCAL_FIG  Record a figure item: its saved files and a vector PDF, then
%   close it if asked.
if nargin < 8
    note = "";
end
files = [o.files; local_pdfs(o.figure, folder, stemName)];
local_close(o.figure, opts.Close);
items = local_set(items, no, files, src, opts.Folder, note);
end


function items = local_set(items, no, files, src, root, note)
%LOCAL_SET  The files of an item, relative to the output folder, its runs
%   and its note.
if nargin < 6
    note = "";
end
r = items.number == no;
rel = erase(string(files(:)).', string(root) + filesep);
items.files(r) = strjoin(rel, ";");
items.runs(r) = src.(items.source(r));
items.note(r) = note;
end


function names = local_stems(files)
%LOCAL_STEMS  The names, without folder or extension, of the .fig files
%   among files, in order: one per figure saved by saveFigureFiles.m.
[~, names] = fileparts(files(endsWith(files, ".fig")));
names = string(names);
end


function files = local_pdfs(figs, folder, names)
%LOCAL_PDFS  Each figure as a vector PDF, <folder>/<name>.pdf: at the
%   figure's own size for a figure drawn at print size (D65), whose
%   overlap findings (necOverlaps.m) are added to those of the run.
files = strings(numel(figs), 1);
for i = 1:numel(figs)
    files(i) = fullfile(folder, names(i) + ".pdf");
    if isappdata(figs(i), "necPrint")
        exportgraphics(figs(i), files(i), ContentType="vector", BackgroundColor="white", Padding="figure");
        T = necOverlaps(figs(i), Print=false);
        if ~isempty(T) && isappdata(groot, "necDisplayOverlaps")
            T = addvars(T, repmat(names(i), height(T), 1), Before=1, NewVariableNames="figure");
            setappdata(groot, "necDisplayOverlaps", [getappdata(groot, "necDisplayOverlaps"); T]);
        end
    else
        exportgraphics(figs(i), files(i), ContentType="vector", BackgroundColor="white");
    end
end
end


function files = local_rename(files, oldStem, newStem)
%LOCAL_RENAME  Rename files whose names begin with oldStem to begin with
%   newStem instead (the fixed names of table1.m, tableWeightedMeans.m and
%   writeWorkbook.m); returns the new paths.
files = string(files(:));
for i = 1:numel(files)
    [p, n, e] = fileparts(files(i));
    if startsWith(n, oldStem)
        new = fullfile(p, newStem + extractAfter(n, strlength(oldStem)) + e);
        movefile(files(i), new, "f");
        files(i) = new;
    end
end
end


function local_close(figs, doClose)
%LOCAL_CLOSE  Close figures once saved, unless asked to keep them.
if doClose
    close(figs(isgraphics(figs)));
end
end
