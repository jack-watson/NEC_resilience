function out = tableSystemLevel(R, opts)
%TABLESYSTEMLEVEL  System-level corridor and local scores by lens, for print (comment 6).
%
%   out = TABLESYSTEMLEVEL(R) is the print version of the system-level
%   table of comment 6 (Rev2 Revision Plan; quadrantCounts.m, tracker row
%   29). For one performance measure (default "efficiency") and metric
%   (default "RWBC", the paper's running example), one row per phase and
%   system, the recovery rows first, systems in the order of Table 1
%   (necNames().order.table1):
%     System, Score        name in the manuscript's tables; rho_r in the
%                          recovery rows, D_f in the failure rows
%     G_I, G_C, dG, relG   corridor score under the isolated and connected
%                          orders, their difference and its percent change
%     S_I, S_C, dS, relS   the same on the system's own network S^k
%     Quadrant             the sign comparison at epsilon = 0, or at the
%                          band if one is set (cfg.epsilonValue)
%     Sign-robust          with the option SignRobust: "Yes" where both
%                          signs hold in every gravity model (D28 as
%                          amended on 9 Nov 2026, signRobustQuadrants.m),
%                          else "No" with the scope whose sign does not
%                          hold (corridor, local or both), for which D28
%                          counts the case as no change; Supplementary
%                          Table 9 (D58, tracker row 54)
%   The table with every measure, phase, system and metric is
%   NEC_system_table.csv (writeWorkbook.m), its machine-readable companion.
%
%   out = TABLESYSTEMLEVEL(R, Name=Value) sets
%     Measure   performance measure, a name of necNames().measures
%               (default "efficiency")
%     Metric    metric label, necNames().metrics.abbrev (default "RWBC")
%     SignRobust  the output of signRobustQuadrants.m for R and the
%               gravity runs (default [], no Sign-robust column); a metric
%               the gravity runs did not rerun gets "n/a"
%     Folder    write <Folder>/<Name>.csv, _display.csv and .tex
%               (writeTableFiles.m), with a \midrule between the phases
%     Name      file name stem (default "TableSystemLevel")
%
%   Errors: tableSystemLevel:missing (a run without R.compare.quadrants,
%   which cfg.reporting = "absoluteFirst" writes), tableSystemLevel:empty
%   (no cases of the measure and metric) and tableSystemLevel:systems (a
%   system missing from a phase).
%
% OUTPUT  out, a struct:
%   table    the rows shown, with every column of the cases of
%            R.compare.quadrants.exact.cases; once the band is set, the
%            quadrant column is the band's, while corridor and local stay
%            the outcomes at epsilon = 0; with SignRobust also robustG,
%            robustS and quadrantRobust (the quadrant under the sign
%            test)
%   display  the printed table: scores and differences to three decimals,
%            differences signed, percent changes to one decimal; a
%            nonzero difference or change that would print as zero gets
%            the decimals of its first significant digit (-0.000176 as
%            -0.0002), and an exact zero prints unsigned
%   files    the three paths written (empty without Folder)
%
% See also QUADRANTCOUNTS, TABLEQUADRANTCOUNTS, WRITEWORKBOOK, NECNAMES.

arguments
    R (1,1) struct
    opts.Measure (1,1) string = "efficiency"
    opts.Metric (1,1) string = "RWBC"
    opts.SignRobust = []
    opts.Folder (1,1) string = ""
    opts.Name (1,1) string = "TableSystemLevel"
end

% The system-level table of the comparison step (the cases of
% quadrantCounts.m), written under cfg.reporting = "absoluteFirst"
if ~isfield(R.compare, "quadrants")
    error("tableSystemLevel:missing", "The run has no system-level table (tracker row 29).");
end
% The cases at epsilon = 0; once the band is set (tracker row 45), the
% quadrant column is the band's
nm = necNames();
Q = R.compare.quadrants;
cases = Q.exact.cases;
basis = "exact signs";
if ~isempty(Q.band)
    cases.quadrant = Q.band.cases.quadrant;
    basis = "band epsilon = " + strjoin(string(Q.epsilon), ", ");
end
% The measure's and the metric's cases
cases = cases(cases.measure == opts.Measure & cases.metric == opts.Metric, :);
if isempty(cases)
    error("tableSystemLevel:empty", "No cases for measure %s and metric %s.", opts.Measure, opts.Metric);
end
% Recovery rows, then failure rows, each in Table 1's system order
order = nm.layers.name(nm.order.table1);
T = table();
for ph = ["recovery", "failure"]
    c = cases(cases.phase == ph, :);
    [tf, loc] = ismember(order, c.system);
    if ~all(tf)
        error("tableSystemLevel:systems", "Missing systems in the %s cases.", ph);
    end
    T = [T; c(loc, :)]; %#ok<AGROW>
end
% D28's sign test (as amended): whether each sign holds in every gravity
% model, from the cases of signRobustQuadrants.m
if ~isempty(opts.SignRobust)
    Sc = opts.SignRobust.cases;
    keys = ["measure", "phase", "system", "metric"];
    [tf, loc] = ismember(T(:, keys), Sc(:, keys));
    [T.robustG, T.robustS] = deal(true(height(T), 1));
    T.quadrantRobust = T.quadrant;
    T.robustG(tf) = Sc.robustG(loc(tf));
    T.robustS(tf) = Sc.robustS(loc(tf));
    T.quadrantRobust(tf) = Sc.quadrant(loc(tf));
    tested = ismember(opts.Metric, arrayfun(@(x) nm.metrics.abbrev(nm.metrics.name == x), ...
        string(opts.SignRobust.metrics)));
    basis = basis + sprintf("; sign test of D28 (as amended) against %d gravity runs", ...
        numel(opts.SignRobust.runs));
end
% As printed: scores and signed differences to three decimals, percent
% changes to one (local_signed: no nonzero value printed as zero), the
% quadrant capitalized, with quadrantCounts.m's "within band" (an exact
% zero) printed as no change (necNames)
tableName = nm.layers.tableName(nm.order.table1);
D = table([tableName; tableName], local_phase(T.phase, nm), compose("%.3f", T.G_I), compose("%.3f", T.G_C), ...
    local_signed(T.dG, 3), local_signed(T.relG, 1), compose("%.3f", T.S_I), compose("%.3f", T.S_C), ...
    local_signed(T.dS, 3), local_signed(T.relS, 1), ...
    local_cap(replace(T.quadrant, "within band", lower(nm.quadrants.label(end)))), ...
    VariableNames=["System", "Score", "G_I", "G_C", "dG", "relG (%)", "S_I", "S_C", "dS", ...
    "relS (%)", "Quadrant"]);
if ~isempty(opts.SignRobust)
    D.("Sign-robust") = local_robust(T.robustG, T.robustS, tested);
end
% The comment line of the files names the quadrants' basis; \midrule
% goes before the first failure row
note = sprintf("System-level table (tableSystemLevel.m): %s, %s; quadrants at %s", ...
    nm.measures.label(nm.measures.name == opts.Measure), opts.Metric, basis);
out = struct("table", T, "display", D, ...
    "files", writeTableFiles(T, D, opts.Folder, opts.Name, note, Breaks=height(order) + 1));
end


function s = local_signed(x, d)
%LOCAL_SIGNED  Signed values to d decimals, as text. A nonzero value that
%   would print as zero gets the decimals that show its first significant
%   digit (-0.000176 to three decimals prints -0.0002), and an exact zero
%   prints unsigned (0.000). x is a numeric column; s a string column.
s = compose("%+." + d + "f", x);
for i = find(x ~= 0 & round(abs(x) * 10^d) == 0).'
    k = d + 1;
    while round(abs(x(i)) * 10^k) == 0 && k < 12
        k = k + 1;
    end
    s(i) = compose("%+." + k + "f", x(i));
end
s(x == 0) = compose("%." + d + "f", 0);
end


function s = local_phase(ph, nm)
%LOCAL_PHASE  Score symbol of each phase: rho_r for recovery, D_f for
%   failure (necNames().display). ph is a string array of phases and nm
%   the struct of necNames; s is a string array of the size of ph.
s = strings(size(ph));
s(ph == "recovery") = string(nm.display.rhoR);
s(ph == "failure") = string(nm.display.Df);
end


function s = local_robust(rG, rS, tested)
%LOCAL_ROBUST  The Sign-robust column: "Yes", or "No" with the scope
%   whose sign does not hold in every gravity model (corridor, local or
%   both); "n/a" for a metric the gravity runs did not rerun (tested
%   false). rG and rS are logical columns.
if ~tested
    s = repmat("n/a", numel(rG), 1);
    return
end
s = repmat("Yes", numel(rG), 1);
s(~rG & rS) = "No (corridor)";
s(rG & ~rS) = "No (local)";
s(~rG & ~rS) = "No (both)";
end


function s = local_cap(s)
%LOCAL_CAP  Text with its first letter in upper case.
%   s is a string array of nonempty texts, returned with each first
%   letter capitalized.
s = upper(extractBefore(s, 2)) + extractAfter(s, 1);
end
