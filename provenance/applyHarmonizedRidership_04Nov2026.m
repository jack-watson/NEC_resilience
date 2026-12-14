function [G, changeLog, info] = applyHarmonizedRidership_04Nov2026(oldFile, harmDir, opts)
%APPLYHARMONIZEDRIDERSHIP_04NOV2026  Write ridership version 04Nov2026 into G.
%
%   [G, changeLog, info] = APPLYHARMONIZEDRIDERSHIP_04NOV2026(oldFile, harmDir)
%   loads G, changeLog and info from oldFile (the graph of the first
%   harmonization, BosWash_graph_27Oct2026.mat), replaces the 15 ridership
%   columns G.Nodes.rshp_<sys> and the station total G.Nodes.rshp with the
%   values of harmonization version 04Nov2026 in harmDir, checks the
%   result, and returns the new graph. Nothing else in G (nodes, edges,
%   weights, layers, other attributes) changes. A value that differs from
%   the old one only by floating-point rounding (at most 1e-9 relative)
%   keeps the old value, so every changed value has a row in the change
%   list. This function wrote the graph file BosWash_graph_04Nov2026.mat in
%   data (tracker row 15).
%
%   Version 04Nov2026 differs from version 27Oct2026 in two decisions of the
%   Rev2 revision ledger, and nowhere else:
%     D24  The Hartford Line part (731,239 CY2019 riders) of the nine Hartford
%          Line station values is split by CTDOT rider-survey shares (New
%          Haven 41.0 %, Hartford 25.5 %, Springfield 10.1 %; the other 23.4 %
%          among the six other stations by Amtrak boardings + alightings)
%          instead of Amtrak shares. The CT Rail total is unchanged.
%     D25  The six Green Line Extension stations (opened 2022) take Fall 2024
%          MBTA counts, added on top of the MBTA subway's 2019 NTD total at
%          the group's 2019 factor T/sum(b): the other MBTA subway stations
%          keep their values, and the MBTA subway total rises by the
%          extension's value.
%
%   [...] = APPLYHARMONIZEDRIDERSHIP_04NOV2026(..., SaveTo=file) also saves
%   G, changeLog and info to file (a new file; see Overwrite).
%
%   Method (appendix_ridership_harmonization_04Nov2026): for every allocation
%   group g (an operator, or an operator mode), the station value at node i is
%       r(i,g) = T(g) * b(i,g) / sum_j b(j,g),
%   with T(g) a 2019 control total that counts each passenger once per
%   operator boarded (variant L of the 24 Oct 2026 ridership audit) and b(i,g)
%   the repaired within-group share basis. rshp_<k> is the sum of the groups
%   mapped to column k, and rshp the sum of the 15 columns. The values are
%   computed by the Python scripts h10_harmonize.py (harmonization folder in
%   NEC paper drafting, NEC_HARM_VERSION=04Nov2026) and are identical to
%   ridership_harmonized_04Nov2026.xlsx.
%
% INPUT
%   oldFile    path of BosWash_graph_27Oct2026.mat (variables G, changeLog,
%              info; its info.harmonization.date must be "2026-10-27");
%              recorded as info.source
%   harmDir    folder of the harmonization tables of version 04Nov2026 (in
%              data, ridership_harmonization_04Nov2026); recorded as
%              info.harmonization.files:
%                harmonized_rshp_04Nov2026_for_matlab.csv  row, index, Name,
%                    rshp_<sys> (15), rshp: one row per graph node, in G order
%                harmonization_changes_04Nov2026.csv  one row per value changed
%                    since BosWash_graph_27Oct2026.mat, in the column layout
%                    of changeLog (read as text)
%                control_totals.csv  T(g), sum b and T/sum b per group, with
%                    the columns rule, T_NTD, sum_b_NTD and sum_b_ext of D25
%                share_basis_long.csv, repairs_log.csv,
%                memberships_without_value.csv  (stored in info)
%
% NAME-VALUE OPTIONS (default in brackets)
%   SaveTo     [""] if not empty, save G, changeLog and info to this file
%   Overwrite  [false] allow SaveTo to replace an existing file. SaveTo may
%              never be oldFile (the same text, ignoring case) or a file
%              with the name of oldFile, BosWash_graph_21Jun2026.mat,
%              BosWash_graph_24Oct2026.mat or BosWash_graph_27Oct2026.mat.
%
% OUTPUT
%   G          graph with the harmonized G.Nodes.rshp_<sys> and G.Nodes.rshp
%   changeLog  the changeLog of oldFile followed by one row per changed
%              ridership value (step "RH2-CT1" or "RH2-MS3" for a column
%              value, "RH2-total" for rshp)
%   info       struct: source (oldFile), harmonization (date, version,
%              decisions, method text, files (harmDir), the tables
%              controlTotals, shareBasis, repairs and membershipsWithoutValue,
%              and checks), prior (the info struct of oldFile)
%   info.harmonization.checks holds the post-conditions, which must all
%   hold: rshp is the sum of the 15 columns and finite and nonnegative;
%   every column total equals the control totals of its groups
%   (columnTotals, with the prior totals); the CT Rail total is unchanged
%   (D24) and the MBTA subway total is raised by the extension (D25); only
%   the D24 and D25 cells and their station totals changed, and the six
%   extension stations had no rshp_T before; values appear only in the
%   layers of their station (valuesOutsideLayers = 0); no other node
%   variable and no edge changed; and the change list names exactly the
%   changed (node, variable) pairs (changedValues, changeRows,
%   changeListMatches). It also records the corridor totals before and
%   after and the number of values reset to their prior value
%   (valuesResetToPrior). A graph without layer lists fails the checks
%   (valuesOutsideLayers is NaN).
%
% ERRORS (identifiers applyHarmonizedRidership:<id>)
%   vars                        G lacks rshp or an rshp_<sys> column
%   prior                       oldFile is not the graph of 27 Oct 2026
%   rows, order, names, index   the CSV does not list the nodes of G in G
%                               order
%   neg                         a negative ridership value in the CSV
%   nodes                       a D24 or D25 station is not in G
%   checks                      a post-condition fails
%   protected, exists           SaveTo is refused
%
% EXAMPLE
%   The call that wrote BosWash_graph_04Nov2026.mat, from the repository
%   root; on Windows fullfile gives the relative paths that info records.
%   The file exists, so a rerun needs another SaveTo or Overwrite=true.
%       necPaths(Provenance=true);
%       [G, changeLog, info] = applyHarmonizedRidership_04Nov2026( ...
%           fullfile("data", "BosWash_graph_27Oct2026.mat"), ...
%           fullfile("data", "ridership_harmonization_04Nov2026"), ...
%           SaveTo=fullfile("data", "BosWash_graph_04Nov2026.mat"));
%       net = loadNetwork(fullfile("data", "BosWash_graph_04Nov2026.mat"));
%       G = net.Ghav;          % what initBosWashGraph returned before row 18
%
% See also APPLYHARMONIZEDRIDERSHIP_27OCT2026, FIXBOSWASHGRAPH_24OCT2026,
%          LOADNETWORK, BUILDPEG.

arguments
    oldFile {mustBeTextScalar}
    harmDir {mustBeTextScalar}
    opts.SaveTo {mustBeTextScalar} = ""
    opts.Overwrite (1, 1) logical = false
end
oldFile = string(oldFile); harmDir = string(harmDir); saveTo = string(opts.SaveTo);
version = "04Nov2026";              % harmonization version: file names, info

% --- 1. Inputs -------------------------------------------------------------
S = load(oldFile, "G", "changeLog", "info");
G0 = S.G;
n = numnodes(G0);
sysNames = ["NJT", "MARC", "LIRR", "MBTACom", "VRE", "CTRail", "MNR", "Baltimore", ...
    "NYC", "PATH", "T", "SEPTAReg", "SEPTAMetro", "WMATA", "Amtrak"];
rshpVars = "rshp_" + sysNames;
assert(all(ismember([rshpVars, "rshp"], string(G0.Nodes.Properties.VariableNames))), ...
    "applyHarmonizedRidership:vars", "G.Nodes lacks rshp or an rshp_<sys> column.");
assert(isfield(S.info, "harmonization") && S.info.harmonization.date == "2026-10-27", ...
    "applyHarmonizedRidership:prior", "oldFile must be the graph of the 27 Oct 2026 harmonization.");

rd = @(f) readtable(fullfile(harmDir, f), "TextType", "string", ...
    "VariableNamingRule", "preserve", "Delimiter", ",");
H   = rd("harmonized_rshp_" + version + "_for_matlab.csv");
% the change list is read as text throughout (values are formatted with 10
% significant digits)
chgFile = fullfile(harmDir, "harmonization_changes_" + version + ".csv");
o = detectImportOptions(chgFile, "TextType", "string", "VariableNamingRule", "preserve", "Delimiter", ",");
o = setvartype(o, o.VariableNames, "string");
CHG = readtable(chgFile, o);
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
% A value that differs from its value in oldFile only by floating-point
% rounding (at most 1e-9 relative, the change-list tolerance) keeps the old
% value bit for bit, so every value that differs from the old graph has a
% row in the change list.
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
chk.columnTotals = table(rshpVars', zeros(numel(rshpVars), 1), zeros(numel(rshpVars), 1), zeros(numel(rshpVars), 1), ...
    'VariableNames', ["column", "harmonized", "controlTotal", "prior"]);
for k = 1:numel(rshpVars)
    chk.columnTotals.harmonized(k) = sum(G.Nodes.(rshpVars(k)), "omitnan");
    chk.columnTotals.controlTotal(k) = sum(CT.T(("rshp_" + CT.column) == rshpVars(k)));
    chk.columnTotals.prior(k) = sum(G0.Nodes.(rshpVars(k)), "omitnan");
end
chk.columnTotalsMatch = all(abs(chk.columnTotals.harmonized - chk.columnTotals.controlTotal) ...
    <= tol * max(1, chk.columnTotals.controlTotal));
chk.corridorTotal = sum(G.Nodes.rshp);
chk.corridorTotalPrior = sum(G0.Nodes.rshp);
% D24: the CT Rail total is unchanged; D25: the MBTA subway total is the NTD
% total raised by the extension, T_NTD * (sum b_2019 + sum b_GLX) / sum b_2019
iT = find(CT.group == "T"); iC = find(CT.group == "CTRail");
chk.ctRailTotalUnchanged = abs(chk.columnTotals.harmonized(rshpVars == "rshp_CTRail") - ...
    chk.columnTotals.prior(rshpVars == "rshp_CTRail")) <= tol * CT.T(iC);
chk.mbtaSubwayTotalRaised = CT.rule(iT) == "NTD_plus_ext" && ...
    abs(CT.T(iT) - CT.T_NTD(iT) * (CT.sum_b_NTD(iT) + CT.sum_b_ext(iT)) / CT.sum_b_NTD(iT)) <= tol * CT.T(iT) && ...
    abs(chk.columnTotals.harmonized(rshpVars == "rshp_T") - chk.columnTotals.prior(rshpVars == "rshp_T") ...
        - CT.T_NTD(iT) / CT.sum_b_NTD(iT) * CT.sum_b_ext(iT)) <= tol * CT.T(iT);
% only the D24 cells (rshp_CTRail at the Hartford Line stations), the D25
% cells (rshp_T at the Green Line Extension stations) and their station
% totals change; every other value, the other MBTA subway stations
% included, is that of oldFile bit for bit
hartford = ["Springfield", "Windsor Locks", "Windsor", "Hartford", "Berlin", "Meriden", ...
    "Wallingford", "New Haven-State St", "New Haven"];
glx = ["Union Square_ 250", "East Somerville_ 251", "Gilman Square_ 252", "Magoun Square_ 253", ...
    "Ball Square_ 254", "Medford/Tufts_ 255"];
names = string(G.Nodes.Name);
assert(all(ismember([hartford, glx], names)), "applyHarmonizedRidership:nodes", "A D24 or D25 node is missing.");
expected = false(n, numel(rshpVars) + 1);
expected(ismember(names, hartford), find(rshpVars == "rshp_CTRail")) = true;   %#ok<FNDSB> (15 of 16 columns)
expected(ismember(names, glx), find(rshpVars == "rshp_T")) = true;             %#ok<FNDSB>
expected(:, end) = any(expected(:, 1:end - 1), 2);
changed = false(n, numel(rshpVars) + 1);
vv = [rshpVars, "rshp"];
for k = 1:numel(vv)
    a = G0.Nodes.(vv(k)); b = G.Nodes.(vv(k));
    changed(:, k) = ~((isnan(a) & isnan(b)) | a == b);
end
chk.onlyD24D25CellsChanged = isequal(changed, expected);
chk.glxValuesWereMissing = all(isnan(G0.Nodes.rshp_T(ismember(names, glx)))) && ...
    all(G.Nodes.rshp_T(ismember(names, glx)) > 0);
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
chk.valuesResetToPrior = nSnapped;
chk.changedValues = nnz(changed);
% the change list names exactly the changed (node, variable) pairs
[ii, kk] = find(changed);
pairs = sort(names(ii) + "|" + vv(kk)');
chk.changeListMatches = all(startsWith(CHG.step, "RH2-")) && isequal(sort(CHG.target + "|" + CHG.variable), pairs);
assert(chk.rshpIsColumnSum && chk.rshpFiniteNonneg && chk.columnTotalsMatch && ...
    chk.ctRailTotalUnchanged && chk.mbtaSubwayTotalRaised && chk.onlyD24D25CellsChanged && ...
    chk.glxValuesWereMissing && chk.otherNodeVarsUnchanged && chk.edgesUnchanged && ...
    chk.valuesOutsideLayers == 0 && chk.changedValues == chk.changeRows && chk.changeListMatches, ...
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
    "date", "2026-11-04", ...
    "version", version, ...
    "decisions", ["D24: Hartford Line split by CTDOT rider-survey shares (New Haven 41.0%, Hartford 25.5%, Springfield 10.1%; the other 23.4% by Amtrak boardings + alightings); CT Rail total unchanged", ...
                  "D25: Fall 2024 MBTA counts for the six Green Line Extension stations, added on top of the MBTA subway's 2019 NTD total at the 2019 factor T/sum b"], ...
    "method", "Control-total allocation r(i,g) = T(g) b(i,g)/sum_j b(j,g); T(g) counts each passenger once per operator boarded (FTA NTD CY2019 unlinked trips, operator entry totals for NYC Subway, PATH, WMATA and SEPTA L/B/NHSL, half of origin-or-destination sums for LIRR and Amtrak); b(i,g) repaired 2019-referenced station counts; the MBTA subway total is raised by the Green Line Extension (Fall 2024 counts). See appendix_ridership_harmonization_04Nov2026.", ...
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
    [~, f0, e0] = fileparts(oldFile);
    protected = ["BosWash_graph_21Jun2026.mat", "BosWash_graph_24Oct2026.mat", "BosWash_graph_27Oct2026.mat", f0 + e0];
    if any(strcmpi(f + e, protected)) || strcmpi(saveTo, oldFile)
        error("applyHarmonizedRidership:protected", "SaveTo must not be %s.", f + e);
    end
    if isfile(saveTo) && ~opts.Overwrite
        error("applyHarmonizedRidership:exists", "%s exists; pass Overwrite=true to replace it.", saveTo);
    end
    save(saveTo, "G", "changeLog", "info");
end
end
