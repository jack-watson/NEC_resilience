function out = tableWeightedMeans(R, opts)
%TABLEWEIGHTEDMEANS  Unweighted, node-weighted and ridership-weighted aggregates.
%
%   out = TABLEWEIGHTEDMEANS(R) gives comment 5's weighted aggregates (Rev2
%   Revision Plan, comment 5, item 4) in two tables, both over the 15
%   systems:
%     out.scores  the resilience scores (reportingStats.m, tracker row 30;
%                 R.compare.reporting), for one performance measure (default
%                 "efficiency") and the metric (default "RWBC") and the six
%                 metrics pooled ("All"): for each phase and scope, the
%                 isolated and connected means and their difference,
%                 unweighted, weighted by stations (N_k) and weighted by
%                 ridership (R_k), with the median and range of the
%                 per-case percent changes; the metric's rows first, then
%                 the pooled ones, recovery before failure and corridor
%                 before local
%     out.topk    the run's reported top-k statistics (R.compare.topk.byScale,
%                 aggregateBySystem.m; tie-aware under D19): overlap and
%                 kappa of the lists of K = 10 stations and of p = 10% of a
%                 system's stations, the Jaccard index of the lists of
%                 K = 10 (topkDiagnostics.m, which has no tie-aware form
%                 of it), Spearman correlation and chance-corrected
%                 rank-biased overlap at persistence phi = 0.9 and 0.98
%                 (the notation of Supplementary Table 1), for
%                 each metric in the order of necNames().metrics: the
%                 unweighted, node-weighted and ridership-weighted means,
%                 the median and the range, each row named in statistic
%   out.scoresDisplay and out.topkDisplay hold the printed rows (the metric
%   alone for top-k): each pair of means as "I -> C (C - I)" to three
%   decimals and the percent changes to one; in out.topkDisplay
%   (Supplementary Table 8) each statistic is named in the notation of
%   Supplementary Table 1 as LaTeX math (K, p, kappa, r_s, phi; audit D2),
%   overlaps in percent to one decimal and the other statistics to three;
%   its eight rows are those of the printed table (the Jaccard index and
%   the persistence 0.98 since 14 Dec 2026, code task 16).
%   out.scoresFull and out.topkFull keep every scale group, metric and
%   statistic (R.compare.reporting, and the T and F of
%   R.compare.topk.byScale).
%
%   out = TABLEWEIGHTEDMEANS(R, Measure=m, Metric=h, Folder=folder) also
%   writes <folder>/TableWeightedScores.* and TableWeightedTopk.* (.csv,
%   _display.csv and .tex; writeTableFiles.m), and out.files holds the six
%   paths (empty without Folder). m is a name of necNames().measures, h a
%   label of necNames().metrics.abbrev.
%
%   A run without R.compare.reporting (not under cfg.reporting =
%   "absoluteFirst") is the error tableWeightedMeans:missing.
%
% See also REPORTINGSTATS, AGGREGATEBYSYSTEM, TOPKDIAGNOSTICS, NECNAMES.

arguments
    R (1,1) struct
    opts.Measure (1,1) string = "efficiency"
    opts.Metric (1,1) string = "RWBC"
    opts.Folder (1,1) string = ""
end

% The reporting table of the comparison step (tracker row 30), written
% under cfg.reporting = "absoluteFirst"
if ~isfield(R.compare, "reporting")
    error("tableWeightedMeans:missing", "The run has no reporting table (cfg.reporting = ""absoluteFirst""; tracker row 30).");
end
nm = necNames();

% --- Resilience scores ---------------------------------------------------------
% The measure's rows over all systems, for the metric and the pooled
% metrics ("All"): recovery before failure, corridor before local
Rp = R.compare.reporting;
S = Rp(Rp.measure == opts.Measure & Rp.scaleGroup == "All" & ismember(Rp.metric, [opts.Metric, "All"]), :);
S = sortrows(S, ["metric", "phase", "scope"], ["descend", "descend", "ascend"]);
if opts.Metric < "All"     % keep the metric's rows before the pooled ones
    S = [S(S.metric == opts.Metric, :); S(S.metric == "All", :)];
end
% As printed: "I -> C (C - I)" for each weighting, and the percent
% changes; "Six metrics" names the pooled rows
arrow = @(i, c, d) compose("%.3f %s %.3f (%+.3f)", i, char(8594), c, d);
sym = strings(height(S), 1);
sym(S.phase == "recovery") = string(nm.display.rhoR);
sym(S.phase == "failure") = string(nm.display.Df);
met = S.metric;
met(met == "All") = "Six metrics";
SD = table(met, sym, local_cap(S.scope), arrow(S.I, S.C, S.diff), arrow(S.I_node, S.C_node, S.diff_node), ...
    arrow(S.I_ridership, S.C_ridership, S.diff_ridership), compose("%+.1f", S.median), ...
    compose("%+.1f to %+.1f", S.min, S.max), VariableNames=["Metric", "Score", "Scope", ...
    "Unweighted", "Node-weighted", "Ridership-weighted", "Median change (%)", "Range (%)"]);

% --- Top-k statistics --------------------------------------------------------
% The reported statistics (D19) over all systems: overlap and kappa of
% the lists of k = 10 and p = 10%, the Jaccard index of the lists of
% k = 10, and the full rankings' Spearman correlation and
% chance-corrected RBO at persistence 0.9 and 0.98
rep = R.compare.topk.reported;
BT = R.compare.topk.byScale.T;
BF = R.compare.topk.byScale.F;
isList = @(t, type, p) t.listType == type & abs(t.listParam - p) < 1e-12;
selT = BT.scaleGroup == "All" & ((ismember(BT.variable, rep.T(1:2)) & ...
    (isList(BT, "fixed", 10) | isList(BT, "proportional", 0.10))) | ...
    (BT.variable == "jaccard" & isList(BT, "fixed", 10)));
selF = BF.scaleGroup == "All" & ismember(BF.variable, [rep.F(1), "rboCC_p90", "rboCC_p98"]);
% Both tables' rows in one table; the full rankings get list type "full"
cols = ["metric", "variable", "meanUnweighted", "meanNodeWeighted", "meanRidershipWeighted", ...
    "median", "min", "max"];
At = BT(selT, [cols(1), "listType", "listParam", cols(2:end)]);
Af = BF(selF, cols);
Af = addvars(Af, repmat("full", height(Af), 1), nan(height(Af), 1), After="metric", ...
    NewVariableNames=["listType", "listParam"]);
A = [At; Af];
% Each statistic named, in the order of necNames().metrics and of the
% printed table
A.statistic = arrayfun(@local_statLabel, A.variable, A.listType, A.listParam);
order = ["Overlap, K = 10", "kappa, K = 10", "Jaccard, K = 10", "Overlap, p = 10%", ...
    "kappa, p = 10%", "Spearman", "RBO (chance-corrected), phi = 0.9", ...
    "RBO (chance-corrected), phi = 0.98"];
[~, pos] = ismember(A.statistic, order);
[~, mpos] = ismember(A.metric, nm.metrics.abbrev);
A = sortrows(addvars(A, mpos, pos, NewVariableNames=["metricOrder", "statOrder"]), ["metricOrder", "statOrder"]);
A = removevars(A, ["metricOrder", "statOrder"]);
% As printed (Supplementary Table 8): the metric's eight statistics, named
% in the notation of Supplementary Table 1, overlaps in percent to one
% decimal and the other statistics to three
P = A(A.metric == opts.Metric, :);
isOverlap = startsWith(P.statistic, "Overlap");
num = @(x) local_printValue(x, isOverlap);
TD = table(arrayfun(@local_printLabel, P.statistic), num(P.meanUnweighted), num(P.meanNodeWeighted), ...
    num(P.meanRidershipWeighted), num(P.median), num(P.min) + " to " + num(P.max), ...
    VariableNames=["Statistic", "Unweighted", "Node-weighted", "Ridership-weighted", "Median", "Range"]);

% The files of both tables, each with its comment line
mlab = nm.measures.label(nm.measures.name == opts.Measure);
files = [writeTableFiles(S, SD, opts.Folder, "TableWeightedScores", ...
        sprintf("Weighted means of the scores (tableWeightedMeans.m): %s; %s and the six metrics pooled; 15 systems", mlab, opts.Metric)); ...
    writeTableFiles(A, TD, opts.Folder, "TableWeightedTopk", ...
        sprintf("Weighted means of the top-k statistics (tableWeightedMeans.m): %s; 15 systems; %s", opts.Metric, strjoin([rep.T(1:2), rep.F(1)], ", ")))];
out = struct("scores", S, "scoresDisplay", SD, "topk", A, "topkDisplay", TD, ...
    "scoresFull", Rp, "topkFull", struct("T", BT, "F", BF), "files", files);
end


function s = local_statLabel(v, type, p)
%LOCAL_STATLABEL  Name of a top-k statistic: the variable v (with or
%   without its suffix Tie) and, for overlap, kappa and Jaccard, its list,
%   "K = 10" or "p = 10%", in the letters of Supplementary Table 1 (K the
%   size of a list, p the share of a system's stations in a proportional
%   list, phi the persistence of RBO). type is the list type ("fixed",
%   "proportional" or "full") and p its size or share; s is a string.
base = extractBefore(v + "Tie", "Tie");     % overlapTie -> overlap
switch base
    case "overlap", s = "Overlap";
    case "kappa", s = "kappa";
    case "jaccard", s = "Jaccard";
    case "spearman", s = "Spearman";
    case "rboCC_p90", s = "RBO (chance-corrected), phi = 0.9";
    case "rboCC_p98", s = "RBO (chance-corrected), phi = 0.98";
    otherwise, s = v;
end
if ismember(base, ["overlap", "kappa", "jaccard"])
    if type == "fixed"
        s = s + sprintf(", K = %g", p);
    else
        s = s + sprintf(", p = %g%%", 100 * p);
    end
end
end


function s = local_printLabel(s)
%LOCAL_PRINTLABEL  Printed name of a top-k statistic, as in Supplementary
%   Table 8: the name s of local_statLabel with its symbols as LaTeX math,
%   "Overlap (%), $K=10$", "$\kappa$, $p=10\%$", "Jaccard index, $K=10$",
%   "Spearman $r_s$" or "RBO, chance-corrected, $\varphi=0.9$". s is a
%   string scalar.
s = replace(s, ["Overlap, ", "kappa, ", "Jaccard, ", "Spearman", "RBO (chance-corrected), "], ...
    ["Overlap (%), ", "$\kappa$, ", "Jaccard index, ", "Spearman $r_s$", "RBO, chance-corrected, "]);
s = regexprep(s, "K = (\d+)", "\$K=$1\$");
s = regexprep(s, "p = (\d+)%", "\$p=$1\\%\$");
s = regexprep(s, "phi = ([\d.]+)", "\$\\varphi=$1\$");
end


function s = local_printValue(x, inPercent)
%LOCAL_PRINTVALUE  Printed values of a column of top-k statistics: those
%   of the rows marked in inPercent (the overlaps) in percent to one
%   decimal, the others to three. x and inPercent are column vectors of
%   one length; s is a string column.
s = compose("%.3f", x);
s(inPercent) = compose("%.1f", 100 * x(inPercent));
end


function s = local_cap(s)
%LOCAL_CAP  Text with its first letter in upper case.
%   s is a string array of nonempty texts, returned with each first
%   letter capitalized.
s = upper(extractBefore(s, 2)) + extractAfter(s, 1);
end
