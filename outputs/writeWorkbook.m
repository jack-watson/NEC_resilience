function files = writeWorkbook(R, folder, opts)
%WRITEWORKBOOK  Results workbooks: resilience scores by measure, and the top-k tables.
%
%   files = WRITEWORKBOOK(R, folder) writes, for each performance measure m
%   of the run (R.compare.measures), <folder>/NEC_resilience_summary_<m>.xlsx
%   with the ten sheets of Rev1's workbook (bosWashMain.m Section 10),
%   from compareLenses.m (R.compare.<m>):
%     Mean_all       avgRes: mean RWBC scores by lens, scope and phase
%     Best_metrics   Tb: the best metric of each layer
%     rhor_GC, rhor_SC, Df_GC, Df_SC, rhor_GI, rhor_SI, Df_GI, Df_SI
%                    rho_r and D_f by layer and metric for G and S, connected
%                    (C) and isolated (I) order
%   and one sheet Rev1 did not write:
%     Scale_means    pctChgScaleMean: the means by scale of the percentage
%                    changes from the isolated to the connected order, the
%                    values the text quotes
%   It also writes <folder>/NEC_topk_summary.xlsx with the top-k tables of
%   R.compare.topk (tracker row 21): Topk_lists (T), Topk_full (F), the
%   reported statistics by scale (Topk_lists_scale, Topk_full_scale), the
%   rank shift at positions 1-10 by scale (Rank_shift_top10) and the data
%   dictionary (Topk_columns). Sheets are overwritten, not appended to.
%
%   When the comparison step wrote the Rev2 tables (cfg.reporting =
%   "absoluteFirst"; tracker rows 28-30) or the run measured
%   accessibility, it also writes <folder>/NEC_comparison_summary.xlsx,
%   each sheet when its table exists:
%     Reporting        the reporting rule of D27 (R.compare.reporting)
%     Weights          the stations and ridership of each system (with
%                      Reporting)
%     Quadrant_counts  the sign counts of comment 6 at epsilon = 0
%     Quadrant_cases   the system-level table at epsilon = 0
%     Band_counts, Band_cases   the same at a band cfg.epsilonValue, if
%                      one is set (D28 as first decided)
%     SignRobust_counts, SignRobust_cases   with the option SignRobust,
%                      the counts and cases under D28's sign test as
%                      amended (signRobustQuadrants.m; tracker row 54)
%     Accessibility    the common-unit decomposition (R.compare.decomposition)
%     DomiRank         the DomiRank settings and diagnostics of the corridor
%                      and the 15 layers (R.metrics.domirankDiagnostics; D22,
%                      tracker row 31)
%   and two machine-readable files: with the quadrant counts, the
%   system-level table, <folder>/NEC_system_table.csv, every measure,
%   phase, layer and metric, with the quadrant at the band in quadrantBand
%   when it is set and, with SignRobust, robustG, robustS,
%   quadrantSignRobust (the quadrant under the sign test) and signTested
%   (whether the gravity runs hold the row's metric, so that the test
%   applies to it; the proposed Supplementary Data 3); with the DomiRank diagnostics, the DomiRank table,
%   <folder>/NEC_domirank_settings.csv. A run with neither the Rev2 tables
%   nor accessibility gets neither the workbook nor the two files.
%
%   The folder is created if needed. files lists the paths written, as a
%   string column: the resilience workbooks, the top-k workbook, then
%   NEC_system_table.csv, NEC_domirank_settings.csv and the comparison
%   workbook where written.
%
%   R is the run state after the comparison step (NEC_main.m, loadRun.m)
%   of a run of the six metrics: a run of some metrics only (D43) has no
%   R.compare.<m>, and makeOutputs.m refuses it.
%
%   Run A's workbook (network efficiency) and run B's (giant component) of
%   the Rev1 reference are reproduced cell for cell by the rev1 preset
%   (decision D32, tier 1).
%
%   files = WRITEWORKBOOK(R, folder, SignRobust=Q) adds D28's sign test
%   (D28 as amended on 9 Nov 2026): Q is the output of
%   signRobustQuadrants.m for R and the gravity runs.
%
% See also COMPARELENSES, TABLE1, SUPPLEMENTARYTABLE2, MAKEOUTPUTS,
%          SIGNROBUSTQUADRANTS.

arguments
    R (1,1) struct
    folder (1,1) string
    opts.SignRobust = []
end

% The folder, and a writer that replaces a sheet's contents
if ~isfolder(folder)
    mkdir(folder);
end
w = @(T, f, sheet) writetable(T, f, Sheet=sheet, WriteMode="overwritesheet");
files = strings(0, 1);
% Rev1's workbook for each measure (ten sheets), and the scale means
for m = string(R.compare.measures)
    c = R.compare.(m);
    f = fullfile(folder, "NEC_resilience_summary_" + m + ".xlsx");
    w(c.avgRes, f, 'Mean_all')
    w(c.Tb, f, 'Best_metrics')
    w(c.T_rGpGrec, f, 'rhor_GC')
    w(c.T_rLpGrec, f, 'rhor_SC')
    w(c.T_rGpGfail, f, 'Df_GC')
    w(c.T_rLpGfail, f, 'Df_SC')
    w(c.T_rGpLrec, f, 'rhor_GI')
    w(c.T_rLpLrec, f, 'rhor_SI')
    w(c.T_rGpLfail, f, 'Df_GI')
    w(c.T_rLpLfail, f, 'Df_SI')
    % Scale means, their row names as the first column (Change)
    sm = c.pctChgScaleMean;
    sm = addvars(sm, string(sm.Properties.RowNames), Before=1, NewVariableNames="Change");
    sm.Properties.RowNames = {};
    w(sm, f, 'Scale_means')
    files(end + 1, 1) = f; %#ok<AGROW>
end

% The top-k workbook (tracker row 21): the reported statistics by scale
% and the rank shifts at positions 1-10
TK = R.compare.topk;
f = fullfile(folder, "NEC_topk_summary.xlsx");
w(TK.T, f, 'Topk_lists')
w(TK.F, f, 'Topk_full')
w(TK.byScale.T(ismember(TK.byScale.T.variable, TK.reported.T), :), f, 'Topk_lists_scale')
w(TK.byScale.F(ismember(TK.byScale.F.variable, TK.reported.F), :), f, 'Topk_full_scale')
w(TK.byScale.P, f, 'Rank_shift_top10')
w(TK.info.columns, f, 'Topk_columns')
files(end + 1, 1) = f;

% Rev2 comparison tables (rows 28-30), each sheet when its table exists
C = R.compare;
hasRev2 = isfield(C, "reporting") || isfield(C, "quadrants") || isfield(C, "decomposition");
if hasRev2
    f = fullfile(folder, "NEC_comparison_summary.xlsx");
    % The reporting table (tracker row 30) and its weights
    if isfield(C, "reporting")
        w(C.reporting, f, 'Reporting')
        w(C.reporting.Properties.UserData.weights, f, 'Weights')
    end
    % The quadrant counts and cases at epsilon = 0 and, once set, at the
    % band; the cases, with the band's quadrant, also as CSV
    if isfield(C, "quadrants")
        w(C.quadrants.exact.counts, f, 'Quadrant_counts')
        w(C.quadrants.exact.cases, f, 'Quadrant_cases')
        cases = C.quadrants.exact.cases;
        if ~isempty(C.quadrants.band)
            w(C.quadrants.band.counts, f, 'Band_counts')
            w(C.quadrants.band.cases, f, 'Band_cases')
            cases.quadrantBand = C.quadrants.band.cases.quadrant;
        end
        % D28's sign test (as amended), matched by measure, phase, system
        % and metric; the metrics it does not test keep their exact signs
        if ~isempty(opts.SignRobust)
            Q = opts.SignRobust;
            w(Q.counts, f, 'SignRobust_counts')
            w(Q.cases, f, 'SignRobust_cases')
            keys = ["measure", "phase", "system", "metric"];
            [tf, loc] = ismember(cases(:, keys), Q.cases(:, keys));
            [cases.robustG, cases.robustS] = deal(true(height(cases), 1));
            cases.quadrantSignRobust = cases.quadrant;
            cases.robustG(tf) = Q.cases.robustG(loc(tf));
            cases.robustS(tf) = Q.cases.robustS(loc(tf));
            cases.quadrantSignRobust(tf) = Q.cases.quadrant(loc(tf));
            % The metrics the test covers: those of the gravity runs (all
            % six since D78; RWBC alone before it, D43)
            nm = necNames();
            ab = arrayfun(@(x) nm.metrics.abbrev(nm.metrics.name == x), string(Q.metrics));
            cases.signTested = ismember(cases.metric, ab);
        end
        fc = fullfile(folder, "NEC_system_table.csv");
        writetable(cases, fc);
        files(end + 1, 1) = fc;
    end
    % The accessibility decomposition (tracker row 28)
    if isfield(C, "decomposition")
        w(C.decomposition, f, 'Accessibility')
    end
    % The DomiRank diagnostics (tracker row 31), also as CSV
    if isfield(R, "metrics") && isfield(R.metrics, "domirankDiagnostics")
        w(R.metrics.domirankDiagnostics, f, 'DomiRank')
        fd = fullfile(folder, "NEC_domirank_settings.csv");
        writetable(R.metrics.domirankDiagnostics, fd);
        files(end + 1, 1) = fd;
    end
    files(end + 1, 1) = f;
end
end
