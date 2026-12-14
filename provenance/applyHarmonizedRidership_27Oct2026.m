function [G, changeLog, info] = applyHarmonizedRidership_27Oct2026(oldFile, harmDir, opts)
%APPLYHARMONIZEDRIDERSHIP_27OCT2026  Write harmonized ridership into the graph.
%
%   [G, changeLog, info] = APPLYHARMONIZEDRIDERSHIP_27OCT2026(oldFile, harmDir)
%   loads G, changeLog and info from oldFile (the Rev2 graph
%   BosWash_graph_24Oct2026.mat of fixBosWashGraph_24Oct2026), replaces the
%   15 ridership columns G.Nodes.rshp_<sys> and the station total
%   G.Nodes.rshp with the harmonized values in harmDir, checks the result,
%   and returns the new graph. Nothing else in G (nodes, edges, weights,
%   layers, other attributes) changes. A value that differs from the old one
%   only by floating-point rounding (at most 1e-9 relative) keeps the old
%   value, so every changed value has a row in the change list. This
%   function wrote the graph file BosWash_graph_27Oct2026.mat in data.
%
%   [...] = APPLYHARMONIZEDRIDERSHIP_27OCT2026(..., SaveTo=file) also saves
%   G, changeLog and info to file (a new file; see Overwrite).
%
%   Method (appendix_ridership_harmonization_27Oct2026): for every allocation
%   group g (an operator, or an operator mode), the station value at node i is
%       r(i,g) = T(g) * b(i,g) / sum_j b(j,g),
%   with T(g) a 2019 control total that counts each passenger once per
%   operator boarded (variant L of the 24 Oct 2026 ridership audit) and b(i,g)
%   the repaired within-group share basis. rshp_<k> is the sum of the groups
%   mapped to column k, and rshp the sum of the 15 columns. The values are
%   computed by the Python scripts h10_harmonize.py (harmonization folder in
%   NEC paper drafting) and are identical to
%   ridership_harmonized_27Oct2026.xlsx.
%
% INPUT
%   oldFile    path of BosWash_graph_24Oct2026.mat (variables G, changeLog,
%              info); recorded as info.source
%   harmDir    folder of the harmonization tables (in data,
%              ridership_harmonization_27Oct2026); recorded as
%              info.harmonization.files:
%                harmonized_rshp_27Oct2026_for_matlab.csv  row, index, Name,
%                    rshp_<sys> (15), rshp: one row per graph node, in G order
%                harmonization_changes_27Oct2026.csv  one row per changed
%                    value, in the column layout of changeLog (read as text)
%                control_totals.csv  T(g), sum b and T/sum b per group
%                share_basis_long.csv, repairs_log.csv,
%                memberships_without_value.csv  (stored in info)
%
% NAME-VALUE OPTIONS (default in brackets)
%   SaveTo     [""] if not empty, save G, changeLog and info to this file
%   Overwrite  [false] allow SaveTo to replace an existing file. SaveTo may
%              never be oldFile (the same text, ignoring case) or a file
%              named BosWash_graph_21Jun2026.mat or BosWash_graph_24Oct2026.mat.
%
% OUTPUT
%   G          graph with the harmonized G.Nodes.rshp_<sys> and G.Nodes.rshp
%   changeLog  the 24 Oct 2026 changeLog followed by one row per changed
%              ridership value (step "RH-<repair id>", "RH-scale" for a value
%              changed only by its group's scaling, "RH-total" for rshp)
%   info       struct: source (oldFile), harmonization (date, method text,
%              files (harmDir), the tables controlTotals, shareBasis, repairs
%              and membershipsWithoutValue, and checks), prior (the info
%              struct of oldFile)
%   info.harmonization.checks holds the post-conditions, which must all
%   hold: rshp is the sum of the 15 columns and finite and nonnegative;
%   every column total equals the control totals of its groups
%   (columnTotals); values appear only in the layers of their station
%   (valuesOutsideLayers = 0); no other node variable and no edge changed;
%   and the changed values are as many as the rows of the change list
%   (changedValues = changeRows). It also records the corridor totals before
%   and after and the number of values reset to their 24 Oct value
%   (valuesResetToRev2). A graph without layer lists fails the checks
%   (valuesOutsideLayers is NaN).
%
% ERRORS (identifiers applyHarmonizedRidership:<id>)
%   vars                        G lacks rshp or an rshp_<sys> column
%   rows, order, names, index   the CSV does not list the nodes of G in G
%                               order
%   neg                         a negative ridership value in the CSV
%   checks                      a post-condition fails
%   protected, exists           SaveTo is refused
%
% EXAMPLE
%   The call that wrote BosWash_graph_27Oct2026.mat, from the repository
%   root; on Windows fullfile gives the relative paths that info records.
%   The file exists, so a rerun needs another SaveTo or Overwrite=true.
%       necPaths(Provenance=true);
%       [G, changeLog, info] = applyHarmonizedRidership_27Oct2026( ...
%           fullfile("data", "BosWash_graph_24Oct2026.mat"), ...
%           fullfile("data", "ridership_harmonization_27Oct2026"), ...
%           SaveTo=fullfile("data", "BosWash_graph_27Oct2026.mat"));
%       net = loadNetwork(fullfile("data", "BosWash_graph_27Oct2026.mat"));
%       G = net.Ghav;          % what initBosWashGraph returned before row 18
%
% See also FIXBOSWASHGRAPH_24OCT2026, APPLYHARMONIZEDRIDERSHIP_04NOV2026,
%          LOADNETWORK, GRAVITYMDL.

arguments
    oldFile {mustBeTextScalar}
    harmDir {mustBeTextScalar}
    opts.SaveTo {mustBeTextScalar} = ""
    opts.Overwrite (1, 1) logical = false
end
oldFile = string(oldFile); harmDir = string(harmDir); saveTo = string(opts.SaveTo);

% --- 1. Inputs -------------------------------------------------------------
S = load(oldFile, "G", "changeLog", "info");
G0 = S.G;
n = numnodes(G0);
sysNames = ["NJT", "MARC", "LIRR", "MBTACom", "VRE", "CTRail", "MNR", "Baltimore", ...
    "NYC", "PATH", "T", "SEPTAReg", "SEPTAMetro", "WMATA", "Amtrak"];
rshpVars = "rshp_" + sysNames;
assert(all(ismember([rshpVars, "rshp"], string(G0.Nodes.Properties.VariableNames))), ...
    "applyHarmonizedRidership:vars", "G.Nodes lacks rshp or an rshp_<sys> column.");

rd = @(f) readtable(fullfile(harmDir, f), "TextType", "string", ...
    "VariableNamingRule", "preserve", "Delimiter", ",");
H   = rd("harmonized_rshp_27Oct2026_for_matlab.csv");
% the change list is read as text throughout (values are formatted with 10
% significant digits)
o = detectImportOptions(fullfile(harmDir, "harmonization_changes_27Oct2026.csv"), ...
    "TextType", "string", "VariableNamingRule", "preserve", "Delimiter", ",");
o = setvartype(o, o.VariableNames, "string");
CHG = readtable(fullfile(harmDir, "harmonization_changes_27Oct2026.csv"), o);
CT  = rd("control_totals.csv");
SB  = rd("share_basis_long.csv");
REP = rd("repairs_log.csv");
MV  = rd("memberships_without_value.csv");

% --- 2. The table must describe exactly the nodes of G, in G order ---------
assert(height(H) == n, "applyHarmonizedRidership:rows", ...
    "The CSV has %d rows; G has %d nodes.", height(H), n);
assert(isequal(H.row, (1:n)'), "applyHarmonizedRidership:order", "CSV rows are not in node order.");
assert(all(H.Name == string(G0.Nodes.Name)), "applyHarmonizedRidership:names", ...
    "Node names differ between the CSV and G (first at node %d).", find(H.Name ~= string(G0.Nodes.Name), 1));
assert(isequal(H.index, G0.Nodes.index), "applyHarmonizedRidership:index", "G.Nodes.index differs from the CSV.");

% --- 3. Replace the ridership columns -------------------------------------
G = G0;
for v = rshpVars
    x = H.(v);
    assert(isnumeric(x) && all(isnan(x) | x >= 0), "applyHarmonizedRidership:neg", "%s has negative values.", v);
    G.Nodes.(v) = double(x);                 % NaN = station not served by the system (or no value)
end
G.Nodes.rshp = double(H.rshp);
% A value that differs from its 24 Oct 2026 value only by floating-point
% rounding (at most 1e-9 relative, the change-list tolerance) keeps the
% 24 Oct value bit for bit, so every value that differs from the old graph
% has a row in the change list.
snapTol = 1e-9;
nSnapped = 0;
for v = [rshpVars, "rshp"]
    a = G0.Nodes.(v); b = G.Nodes.(v);
    s = ~isnan(a) & ~isnan(b) & a ~= b & abs(a - b) <= snapTol * max(1, abs(a));
    b(s) = a(s);
    G.Nodes.(v) = b;
    nSnapped = nSnapped + nnz(s);
end

% --- 4. Checks --------------------------------------------------------------
tol = 1e-9;
colSum = sum(G.Nodes{:, rshpVars}, 2, "omitnan");
chk.rshpIsColumnSum = max(abs(G.Nodes.rshp - colSum)) <= tol * max(G.Nodes.rshp);
chk.rshpFiniteNonneg = all(isfinite(G.Nodes.rshp) & G.Nodes.rshp >= 0);
% every column total equals the sum of the control totals of its groups
chk.columnTotals = table(rshpVars', zeros(numel(rshpVars), 1), zeros(numel(rshpVars), 1), ...
    'VariableNames', ["column", "harmonized", "controlTotal"]);
for k = 1:numel(rshpVars)
    chk.columnTotals.harmonized(k) = sum(G.Nodes.(rshpVars(k)), "omitnan");
    chk.columnTotals.controlTotal(k) = sum(CT.T(("rshp_" + CT.column) == rshpVars(k)));
end
chk.columnTotalsMatch = all(abs(chk.columnTotals.harmonized - chk.columnTotals.controlTotal) ...
    <= tol * max(1, chk.columnTotals.controlTotal));
chk.corridorTotal = sum(G.Nodes.rshp);
chk.corridorTotalRev2 = sum(G0.Nodes.rshp);
% a value appears only where the station belongs to the system's layer
% (graphs with layer lists; NaN otherwise, which fails the final assert)
if ismember("layers", string(G.Nodes.Properties.VariableNames))
    layerNames = ["Commuter|NJT", "Commuter|MARC", "Commuter|LIRR", "Commuter|MBTA", "Commuter|VRE", ...
        "Commuter|CT Line", "Commuter|MetroNorth", "Urban|Baltimore", "Urban|NYC", "Urban|PATH", "Urban|MBTA", ...
        "Commuter|Philadelphia", "Urban|Philadelphia", "Urban|WMATA", "National|Amtrak"];   % same order as rshpVars
    bad = 0;
    for i = 1:n
        lay = string(G.Nodes.layers{i});
        [tf, loc] = ismember(lay, layerNames);
        cols = rshpVars(loc(tf));
        hasVal = rshpVars(~isnan(G.Nodes{i, rshpVars}));
        bad = bad + sum(~ismember(hasVal, cols));
    end
    chk.valuesOutsideLayers = bad;
else
    chk.valuesOutsideLayers = NaN;
end
% nothing but the ridership columns changed
otherVars = setdiff(string(G0.Nodes.Properties.VariableNames), [rshpVars, "rshp"], "stable");
chk.otherNodeVarsUnchanged = isequaln(G.Nodes(:, otherVars), G0.Nodes(:, otherVars));
chk.edgesUnchanged = isequaln(G.Edges, G0.Edges);
chk.changeRows = height(CHG);
chk.valuesResetToRev2 = nSnapped;
% as many changed values as rows in the change list
nChanged = 0;
for v = [rshpVars, "rshp"]
    a = G0.Nodes.(v); b = G.Nodes.(v);
    nChanged = nChanged + nnz(~((isnan(a) & isnan(b)) | a == b));
end
chk.changedValues = nChanged;
assert(chk.rshpIsColumnSum && chk.rshpFiniteNonneg && chk.columnTotalsMatch && ...
    chk.otherNodeVarsUnchanged && chk.edgesUnchanged && chk.valuesOutsideLayers == 0 && ...
    chk.changedValues == chk.changeRows, ...
    "applyHarmonizedRidership:checks", "A post-condition failed; see the checks struct.");

% --- 5. Change log ------------------------------------------------------------
newRows = CHG(:, ["step", "category", "action", "target", "variable", "oldValue", "newValue", "note"]);
for v = ["oldValue", "newValue"]               % string, as in the existing log
    newRows.(v) = string(newRows.(v));
end
changeLog = [S.changeLog; newRows];

% --- 6. Info ----------------------------------------------------------------
info = struct();
info.source = oldFile;
info.harmonization = struct( ...
    "date", "2026-10-27", ...
    "method", "Control-total allocation r(i,g) = T(g) b(i,g)/sum_j b(j,g); T(g) counts each passenger once per operator boarded (FTA NTD CY2019 unlinked trips, operator entry totals for NYC Subway, PATH, WMATA and SEPTA L/B/NHSL, half of origin-or-destination sums for LIRR and Amtrak); b(i,g) repaired 2019-referenced station counts. See appendix_ridership_harmonization_27Oct2026.", ...
    "files", harmDir, ...
    "controlTotals", CT, ...
    "shareBasis", SB, ...
    "repairs", REP, ...
    "membershipsWithoutValue", MV, ...
    "checks", chk);
info.prior = S.info;

% --- 7. Save ------------------------------------------------------------------
if strlength(saveTo) > 0
    [~, f, e] = fileparts(saveTo);
    protected = ["BosWash_graph_21Jun2026.mat", "BosWash_graph_24Oct2026.mat"];
    if any(strcmpi(f + e, protected)) || strcmpi(saveTo, oldFile)
        error("applyHarmonizedRidership:protected", "SaveTo must not be %s.", f + e);
    end
    if isfile(saveTo) && ~opts.Overwrite
        error("applyHarmonizedRidership:exists", "%s exists; pass Overwrite=true to replace it.", saveTo);
    end
    save(saveTo, "G", "changeLog", "info");
end
end
