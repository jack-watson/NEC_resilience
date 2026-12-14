function names = necNames()
%NECNAMES  Labels of the NEC rail layers, station metrics and display items.
%
%   names = NECNAMES() returns a struct of tables and labels:
%
%   layers   15 rows in the canonical layer order, the order in which
%            splitByLayers.m (and splitByScaleSys.m for the Rev1 graph)
%            returns the layer subgraphs:
%              key        layer key "<scale>|<system>" as in G.Nodes.layers
%              scale      scale label in G (Commuter, National, Urban)
%              system     system label in G
%              short      code; the ridership column is "rshp_" + short
%              name       display name (sysNames in bosWashMain.m)
%              rshpVar    ridership column of the layer in G.Nodes
%              scaleLabel scale as the manuscript names it (Regional,
%                         Intercity, Urban)
%              tableName  name in the manuscript's tables (Table 1;
%                         tracker row 22)
%   metrics  6 rows in the order of E_lbls_all and of the third dimension
%            of FRmatAll in bosWashMain.m:
%              name       field of R.metrics (stationMetrics.m)
%              rev1Field  field of params and pS in bosWashMain.m
%              label      label of the Rev1 workbook and figures
%              short      suffix of the Rev1 variables (E_arr_dc, ...)
%              abbrev     label of the top-k tables and of the manuscript
%                         text ("RWBC"; topkDiagnostics.m, tracker row 21)
%
%   order    display orders of the layers, as indices into layers:
%              table1     Table 1: Amtrak, the urban, then the regional layers
%              rev1       bosWashMain.m's eOrd: Amtrak, the regional, then
%                         the urban layers (Sections 8 and 11)
%
%   The layer table has the layers, codes, names and ridership columns of
%   buildPEG.m's default LayerInfo, in the same order.
%
%   Labels of the Rev2 display items (tracker row 34), as decision round 2
%   settled them (D55-D58, confirmed in D62; tracker rows 53-54); the Rev2
%   output functions take every label from here.
%   display  struct of LaTeX symbols and words: rhoR, Df (symbols), rhoRName,
%            DfName (words; D_f is the criticality-screening score, D56),
%            lens symbols C and I, scope symbols G and S, tau and tauUnit,
%            the configuration words baseline and minutes, the notation
%            of D57 (K list size, spearman r_s, kendall tau_K, thetaDR
%            DomiRank's threshold, degree deg(i), pathCount g_st) and
%            notRobust, the label of the cases D28's sign test (as
%            amended) sets to no change; and the labels of performance
%            q(t) as the text writes it (audit D2): q, qG (the corridor's
%            curve, Supplementary Fig. 7), qCurves (the four curves of
%            Fig. 4b: corridor and focal system, connected and isolated
%            orders), qDiff (the differences of Fig. 4a: focal system,
%            then corridor), time (Fig. 4a's time axis),
%            percentileRange (its colour bars) and rankings (the legend
%            title that names the ranking, RWBC)
%   measures 3 rows, the performance measures of the stress tests
%            (performanceMeasures.m): name, label, short
%   groups   3 rows, the user groups of the accessibility decomposition
%            (accessibilityDecomposition.m): name, label, symbol (own trips
%            W_k, cross trips X_k, other trips Y_k; P_k and O_k in the plan,
%            renamed by D86)
%   quadrants  5 rows, the outcomes of quadrantCounts.m: name (its count
%            columns), label; withinBand counts the cases with no change
%            (exact zeros, and under D28 as amended the signs that are not
%            robust), labelled "No change"
%   items    one row per display item of the Rev2 manuscript and
%            Supplement, in the numbering of D58 (tracker rows 53-55):
%              number   as printed ("Fig. 3a", "Supplementary Table 9")
%              part     "main", "supplement" or "data"
%              kind     "figure", "table" or "data"
%              stem     file name stem of the item in makeDisplayItems.m
%              title    short title
%              drawnBy  the function that draws it, "static artwork"
%                       (drawn outside MATLAB, D64) or "text" (typed in
%                       the manuscript)
%              source   the runs it reads: baseline, gravity (the
%                       baseline and the 22 gravity runs), configurations
%                       (the comment 3-4 runs) or none
%              rev1     the Rev1 item it replaces, "" for a new item
%   removal  2 rows, cfg.removal: name, label
%   ridership  2 rows, cfg.ridership.connected: name, label
%   speeds   3 rows by scale (scaleLabel): mode, mph and source, the
%            average operating speeds of ledger decision D4 that convert
%            the transfer penalty tau from cost units to minutes
%            (tableSensitivity.m); its Speeds option takes other speeds, one
%            per scale
%
% See also NECCONFIG, LOADNETWORK, STATIONMETRICS, NECSTYLE.

% --- Layers, in the canonical order of splitByLayers.m ---------------------
scale  = ["Commuter"; "Commuter"; "Commuter"; "Commuter"; "Commuter"; ...
          "Commuter"; "Commuter"; "Commuter"; "National"; "Urban"; ...
          "Urban"; "Urban"; "Urban"; "Urban"; "Urban"];
system = ["CT Line"; "LIRR"; "MARC"; "MBTA"; "MetroNorth"; ...
          "NJT"; "Philadelphia"; "VRE"; "Amtrak"; "Baltimore"; ...
          "MBTA"; "NYC"; "PATH"; "Philadelphia"; "WMATA"];
short  = ["CTRail"; "LIRR"; "MARC"; "MBTACom"; "MNR"; ...
          "NJT"; "SEPTAReg"; "VRE"; "Amtrak"; "Baltimore"; ...
          "T"; "NYC"; "PATH"; "SEPTAMetro"; "WMATA"];
name   = ["CT Rail"; "LIRR"; "MARC"; "MBTA Commuter"; "Metro-North"; ...
          "NJ Transit"; "SEPTA Regional"; "VRE"; "Amtrak"; "MTA (Baltimore)"; ...
          "MBTA Subway"; "NYC Subway"; "PATH"; "SEPTA Metro"; "Washington Metro"];
% Key, ridership column, the manuscript's scale label and table name
key = scale + "|" + system;
rshpVar = "rshp_" + short;
scaleLabel = replace(replace(scale, "Commuter", "Regional"), "National", "Intercity");
tableName = ["CT Rail"; "Long Island Rail Road"; "MARC"; "MBTA Commuter Rail"; ...
    "Metro-North Railroad"; "NJ Transit"; "SEPTA Regional Rail"; "Virginia Railway Express"; ...
    "Amtrak"; "Baltimore SL/LRL"; "MBTA Subway"; "NYC Subway"; "PATH"; "SEPTA Metro"; ...
    "Washington Metro"];
names.layers = table(key, scale, system, short, name, rshpVar, scaleLabel, tableName);
% Display orders, as indices into names.layers
names.order = struct("table1", [9 11 12 13 14 10 15 4 1 5 2 6 7 3 8], ...
    "rev1", [9 1:8 10:15]);

% --- Station metrics, in the order of Rev1's E_lbls_all ------------------
name      = ["degree"; "closeness"; "efficiencyDelta"; "betweenness"; "rwbc"; "domirank"];
rev1Field = ["degree"; "closeness"; "efficiencyDelta"; "betweenness"; "rwBetweenness"; "domirank"];
label     = ["Degree"; "Closeness"; "Efficiency"; "Betweenness"; "Betweenness (weighted)"; "DomiRank"];
short     = ["dc"; "cc"; "ed"; "bc"; "rwbc"; "dmrk"];
abbrev    = ["Degree"; "Closeness"; "Efficiency"; "Betweenness"; "RWBC"; "DomiRank"];
names.metrics = table(name, rev1Field, label, short, abbrev);

% --- Rev2 display items (tracker row 34; round 2, D55-D58 and D62) --------
% Symbols and words of the scores, lenses, scopes and tau, and the
% notation of D57
names.display = struct("rhoR", "$\rho_r$", "Df", "$D_f$", ...
    "rhoRName", "recovery score", "DfName", "criticality-screening score", ...
    "C", "C", "I", "I", "G", "G", "S", "S^k", ...
    "tau", "$\tau$", "tauUnit", "hops", "baseline", "baseline", "minutes", "min", ...
    "K", "$K$", "spearman", "$r_s$", "kendall", "$\tau_K$", "thetaDR", "$\theta_{\mathrm{DR}}$", ...
    "degree", "$\mathrm{deg}(i)$", "pathCount", "$g_{st}$", "notRobust", "Not sign-robust");
% Performance q(t) on the curves of Fig. 4 and Supplementary Fig. 7, as
% the text writes it (audit D2): the corridor G^k and the focal system S^k
% under the connected (C) and the isolated (I) order; the time axis of
% Fig. 4a and its colour bars, each band of the fan keyed by the central
% percentile range it spans; and the ranking the curves follow
names.display.q = "$q(t)$";
names.display.qG = "$q_{G^k}(t)$";
names.display.qCurves = ["$q_{G^k_C}(t)$", "$q_{G^k_I}(t)$", "$q_{S^k_C}(t)$", "$q_{S^k_I}(t)$"];
names.display.qDiff = ["$q_{S^k_C}(t) - q_{S^k_I}(t)$", "$q_{G^k_C}(t) - q_{G^k_I}(t)$"];
names.display.time = "Normalized time";
names.display.percentileRange = "Central percentile range (\%)";
names.display.rankings = names.metrics.abbrev(names.metrics.name == "rwbc") + " rankings";
% Performance measures, accessibility groups, quadrant outcomes, removal
% modes and ridership rules
names.measures = table(["efficiency"; "gcc"; "accessibility"], ...
    ["Efficiency"; "Giant component"; "Accessibility"], ["E"; "GCC"; "A"], ...
    VariableNames=["name", "label", "short"]);
names.groups = table(["own"; "cross"; "other"], ["Own trips"; "Cross trips"; "Other trips"], ...
    ["W_k"; "X_k"; "Y_k"], VariableNames=["name", "label", "symbol"]);
names.quadrants = table(["bothImprove"; "corridorGainLocalLoss"; "localGainCorridorLoss"; ...
    "bothDecline"; "withinBand"], ["Both improve"; "Corridor gain, local loss"; ...
    "Local gain, corridor loss"; "Both decline"; "No change"], VariableNames=["name", "label"]);
names.removal = table(["station"; "layer"], ["Whole station"; "Layer only"], ...
    VariableNames=["name", "label"]);
names.ridership = table(["sum"; "largest"], ["Summed"; "Complete overlap"], ...
    VariableNames=["name", "label"]);
% Ledger D4: national 2023 averages including stops (APTA 2025 Fact Book,
% pp. 4-5) and the midpoint of Amtrak's NEC 68-82 mph (CRS 2009, Table 3)
names.speeds = table(["Urban"; "Regional"; "Intercity"], ...
    ["Heavy rail"; "Commuter rail"; "Amtrak NEC"], [17.9; 30.0; 75.0], ...
    ["APTA 2025, pp. 4-5"; "APTA 2025, pp. 4-5"; "CRS 2009, Table 3 (68-82 mph)"], ...
    VariableNames=["scaleLabel", "mode", "mph", "source"]);

% --- Display items of the Rev2 manuscript and Supplement (D58, D62, D64) ---
% number, part, kind, stem, title, drawnBy, source, rev1
it = [ ...
    "Fig. 1", "main", "figure", "Fig1_networks", "Rail transit networks of the Northeast Corridor", "static artwork", "none", "Fig. 1"
    "Table 1", "main", "table", "Table1_networkStatistics", "Rail transit network summary statistics", "table1", "baseline", "Table 1"
    "Fig. 2", "main", "figure", "Fig2_lenses", "Isolated and connected station importance", "static artwork", "none", "Fig. 2"
    "Fig. 3a", "main", "figure", "Fig3a_rankShift", "Top-ten rank displacement between the lenses", "figure3a", "baseline", "Fig. 3a"
    "Fig. 3b", "main", "figure", "Fig3b_alluvial", "Station-rank changes in three systems (alluvial panels and station lists; artwork by the author)", "figure3b", "baseline", "Fig. 3b"
    "Table 2", "main", "table", "Table2_quadrantCounts", "Corridor and local outcomes counted by sign", "tableQuadrantCounts", "gravity", ""
    "Fig. 4", "main", "figure", "Fig4_resilienceCurves", "Failure and recovery trajectories (4a and 4b)", "figure4a, figure4b, compositeFigure", "baseline", "Fig. 4"
    "Fig. 5", "main", "figure", "Fig5_accessibilityDecomposition", "Corridor accessibility gained or lost, by user group", "figureDecomposition", "baseline", ""
    "Fig. 6", "main", "figure", "Fig6_displacement", "Local-megaregional tradeoffs", "figure5", "baseline", "Fig. 5"
    "Fig. 7", "main", "figure", "Fig7_transferRemoval", "Transfer penalties, interchange ridership and the failure mode", "figureTransferRemoval", "configurations", ""
    "Fig. 8", "main", "figure", "Fig8_coordination", "From isolated prioritization to megaregional coordination", "static artwork", "none", "Fig. 6"
    "Supplementary Table 1", "supplement", "table", "SuppTable1_notation", "Notation", "text", "none", "Supplementary Table 1"
    "Supplementary Fig. 1", "supplement", "figure", "SuppFig1_rankShiftBySystem", "Top-ten rank displacement by system", "supplementaryFigure1", "baseline", "Supplementary Fig. 1"
    "Supplementary Table 2", "supplement", "table", "SuppTable2_rwbcAgreement", "Baseline RWBC agreement between the lenses", "supplementaryTable2", "baseline", "Supplementary Table 2"
    "Supplementary Fig. 2", "supplement", "figure", "SuppFig2_displacementAll_efficiency", "Six metrics, network efficiency", "displacementAllMetrics", "baseline", "Supplementary Fig. 2"
    "Supplementary Fig. 3", "supplement", "figure", "SuppFig3_displacementAll_gcc", "Six metrics, giant component", "displacementAllMetrics", "baseline", "Supplementary Fig. 3"
    "Supplementary Fig. 4", "supplement", "figure", "SuppFig4_railSegments", "Rail-segment measurement workflow", "static artwork", "none", "Supplementary Fig. 4"
    "Supplementary Table 3", "supplement", "table", "SuppTable3_gravityFirstStage", "Gravity-model sensitivity summary", "supplementaryTable3", "gravity", "Supplementary Table 3"
    "Supplementary Fig. 5", "supplement", "figure", "SuppFig5_gravityFirstStage", "First-stage gravity-model sensitivity", "supplementaryFigure5", "gravity", "Supplementary Fig. 5"
    "Supplementary Fig. 6", "supplement", "figure", "SuppFig6_gravityRankings", "Downstream ranking sensitivity", "supplementaryFigure6", "gravity", "Supplementary Fig. 6"
    "Supplementary Fig. 7", "supplement", "figure", "SuppFig7_gravityResilience", "Sensitivity of failure and recovery curves", "supplementaryFigure7", "gravity", "Supplementary Fig. 7"
    "Supplementary Table 4", "supplement", "table", "SuppTable4_gravityDownstream", "Downstream sensitivity summary", "supplementaryTable4", "gravity", "Supplementary Table 4"
    "Supplementary Fig. 8", "supplement", "figure", "SuppFig8_stationDonut", "Stations by system and scale", "supplementaryFigure8", "baseline", "Supplementary Fig. 8"
    "Supplementary Fig. 9", "supplement", "figure", "SuppFig9_ridership", "Station ridership distributions (9a and 9b)", "supplementaryFigure9, compositeFigure", "baseline", "Supplementary Fig. 9"
    "Supplementary Fig. 10", "supplement", "figure", "SuppFig10_interchanges", "Consolidation of interchanges into single nodes", "static artwork", "none", "Supplementary Fig. 10"
    "Supplementary Table 5", "supplement", "table", "SuppTable5_ridershipGroups", "Ridership allocation groups and 2019 control totals", "text", "none", "Supplementary Table 5"
    "Supplementary Table 6", "supplement", "table", "SuppTable6_transferRemoval", "Transfer penalties, interchange ridership and the failure mode", "tableSensitivity", "configurations", ""
    "Supplementary Fig. 11", "supplement", "figure", "SuppFig11_overlapChance", "Top-K agreement against chance", "figureOverlapChance", "baseline", ""
    "Supplementary Table 7", "supplement", "table", "SuppTable7_weightedScores", "Resilience scores under three weightings", "tableWeightedMeans", "baseline", ""
    "Supplementary Table 8", "supplement", "table", "SuppTable8_weightedTopk", "RWBC agreement under three weightings", "tableWeightedMeans", "baseline", ""
    "Supplementary Table 9", "supplement", "table", "SuppTable9_systemLevel", "System-level corridor and local scores", "tableSystemLevel", "gravity", ""
    "Supplementary Table 10", "supplement", "table", "SuppTable10_domirank", "DomiRank settings and diagnostics", "tableDomirank", "baseline", ""
    "Supplementary Data 3", "data", "data", "SupplementaryData3_systemLevel", "System-level outcomes of every measure, phase and metric (proposed)", "writeWorkbook", "gravity", ""];
names.items = array2table(it, VariableNames=["number", "part", "kind", "stem", "title", ...
    "drawnBy", "source", "rev1"]);
end
