function out = supplementaryTable2(R, opts)
%SUPPLEMENTARYTABLE2  Supplementary Table 2: lens agreement of the RWBC rankings by layer.
%
%   out = SUPPLEMENTARYTABLE2(R) gives, for each layer in the order of
%   necNames().layers, the agreement of the isolated and connected RWBC
%   rankings, from the top-k tables of compareLenses.m (R.compare.topk;
%   topkDiagnostics.m):
%     System, Nodes       name in the manuscript's tables, stations N
%     Spearman, Kendall   rank correlations of the full rankings
%     Top10Overlap        percentage of the isolated top 10 that is in the
%                         connected top 10
%     Chance, Kappa       with Chance (the default under random
%                         tie-breaking, the rev2 preset): the overlap two
%                         random rankings would give, K/N in percent, and
%                         the chance-corrected overlap kappa (comment 5;
%                         tracker row 54)
%     MeanTop10Shift      mean absolute rank shift of the two top-10 lists,
%                         (absShiftI2C + absShiftC2I)/2 * N
%     MeanAllRankShift    mean absolute rank shift of all stations,
%                         absShiftAll * N
%   The correlations and the overlap are the statistics the run reports
%   (R.compare.topk.reported): positional under ranking.ties = "index"
%   (Rev1's table), tie-aware under "random" (D19). The absolute shifts
%   are positional in both.
%
%   out = SUPPLEMENTARYTABLE2(R, Name=Value) sets
%     Metric  metric label, necNames().metrics.abbrev (default "RWBC")
%     K       list size of the overlap and the top-k shift, one of the
%             run's cfg.topk.k (default 10); the column names keep "Top10"
%     Chance  add the columns Chance and Kappa after Top10Overlap
%             (default: true when the run breaks ties at random, the rev2
%             preset, so that the rev1 preset prints Rev1's table)
%     Folder  write <Folder>/<Name>.csv (full precision),
%             <Name>_display.csv and <Name>.tex (a comment line, then the
%             rows of the tabular); default "", write nothing
%     Name    file name stem (default "TableS2")
%
%   A metric or list size without one row per layer in the top-k tables
%   is the error supplementaryTable2:rows.
%
% INPUT
%   R    run state after the comparison step (NEC_main.m, loadRun.m), with
%        R.compare.topk
%
% OUTPUT  out, a struct:
%   table    the columns above at full precision; its Description names
%            the metric, k and the reported statistics
%   display  the values as printed: correlations to three decimals, whole
%            percentages, shifts to two decimals
%   files    the three paths written (empty without Folder)
%
% See also COMPARELENSES, TOPKDIAGNOSTICS, TABLE1.

arguments
    R (1,1) struct
    opts.Metric (1,1) string = "RWBC"
    opts.K (1,1) double {mustBeInteger, mustBePositive} = 10
    opts.Chance (1,1) logical = isfield(R, "cfg") && isfield(R.cfg, "ranking") && ...
        isfield(R.cfg.ranking, "ties") && R.cfg.ranking.ties == "random"
    opts.Folder (1,1) string = ""
    opts.Name (1,1) string = "TableS2"
end

% The metric's fixed lists of size k (T) and full rankings (F), one row
% per layer in system order
nm = necNames();
tk = R.compare.topk;
T = tk.T(tk.T.metric == opts.Metric & tk.T.listType == "fixed" & tk.T.k == opts.K, :);
F = tk.F(tk.F.metric == opts.Metric, :);
T = sortrows(T, "systemIndex");
F = sortrows(F, "systemIndex");
K = height(nm.layers);
if height(T) ~= K || height(F) ~= K
    error("supplementaryTable2:rows", "Expected %d layers for %s at k = %d; found %d and %d rows.", ...
        K, opts.Metric, opts.K, height(T), height(F));
end
% The statistics the run reports (D19); the absolute shifts in stations
repT = tk.reported.T;
repF = tk.reported.F;
S2 = table(nm.layers.tableName, F.N, F.(repF(1)), F.(repF(2)), 100*T.(repT(1)), ...
    (T.absShiftI2C + T.absShiftC2I)/2 .* T.N, F.absShiftAll .* F.N, ...
    VariableNames=["System", "Nodes", "Spearman", "Kendall", "Top10Overlap", ...
    "MeanTop10Shift", "MeanAllRankShift"]);
S2.Properties.Description = sprintf("%s, k = %d; correlations %s and %s, overlap %s", ...
    opts.Metric, opts.K, repF(1), repF(2), repT(1));
% The chance overlap K/N and kappa, the column reported beside the overlap
% (repT(2): kappaTie under random tie-breaking, D19)
if opts.Chance
    S2 = addvars(S2, 100 * T.overlapChance, T.(repT(2)), After="Top10Overlap", ...
        NewVariableNames=["Chance", "Kappa"]);
    S2.Properties.Description = S2.Properties.Description + ", kappa " + repT(2);
end

% As printed: correlations and kappa to three decimals, the overlap in
% whole percent, the chance overlap to one decimal, shifts to two
D = table(S2.System, string(S2.Nodes), compose("%.3f", S2.Spearman), compose("%.3f", S2.Kendall), ...
    compose("%.0f", S2.Top10Overlap), VariableNames=S2.Properties.VariableNames(1:5));
if opts.Chance
    D.Chance = compose("%.1f", S2.Chance);
    D.Kappa = compose("%.3f", S2.Kappa);
end
D.MeanTop10Shift = compose("%.2f", S2.MeanTop10Shift);
D.MeanAllRankShift = compose("%.2f", S2.MeanAllRankShift);

% The files: full precision, as printed, and the rows of the tabular
out = struct("table", S2, "display", D, "files", strings(0, 1));
if opts.Folder ~= ""
    if ~isfolder(opts.Folder), mkdir(opts.Folder); end
    f = fullfile(opts.Folder, opts.Name + [".csv"; "_display.csv"; ".tex"]);
    writetable(S2, f(1));
    writetable(D, f(2));
    rows = join(D{:, :}, " & ", 2) + "\\";
    writelines(["% Supplementary Table 2 rows (supplementaryTable2.m): " + string(S2.Properties.Description); rows], f(3));
    out.files = f;
end
end
