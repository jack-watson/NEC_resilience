function out = tableQuadrantCounts(R, opts)
%TABLEQUADRANTCOUNTS  Sign counts of the corridor and local changes by measure and phase.
%
%   out = TABLEQUADRANTCOUNTS(R) gives the count table of comment 6 (Rev2
%   Revision Plan; quadrantCounts.m, tracker row 29) from
%   R.compare.quadrants: for the six metrics pooled over the 15 systems (90
%   cases per row), one row per performance measure and phase, the cases
%   in which
%     both improve, the corridor gains with a local loss, the layer gains
%     with a corridor loss, both decline, or there is no change
%   where a case is one system and metric, its corridor change
%   dG = score(G_C) - score(G_I) and its local change dS = score(S_C) -
%   score(S_I), each on its own network (rho_r in recovery, D_f in failure;
%   a higher value is the better ranking in both). The counts are at
%   epsilon = 0 (exact signs) and, with a band epsilon set
%   (cfg.epsilonValue), at the band too (columns *_band).
%
%   Under decision D28 as amended on 9 Nov 2026 the main text prints, in
%   the band's place, the counts of D28's sign test (signRobustQuadrants.m,
%   tracker rows 45 and 54): a difference of a metric that the gravity runs
%   hold (all six since D78; RWBC alone before it, D43) counts as a gain or
%   a loss only if its sign holds in all 22 gravity models, and otherwise
%   as no change. Main-text Table 2
%   (D58) is this table with the option SignRobust.
%
%   out = TABLEQUADRANTCOUNTS(R, Name=Value) sets
%     SignRobust  the output of signRobustQuadrants.m for R and the gravity
%                 runs: adds the counts under the sign test (columns
%                 *_robust and notRobust, the cases the test set to no
%                 change) and prints them after the exact counts (default
%                 [], none)
%     Folder      write <Folder>/<Name>.csv, _display.csv and .tex
%                 (writeTableFiles.m), with the basis of the counts in the
%                 comment line
%     Name        file name stem (default "TableQuadrantCounts")
%
%   A run without R.compare.quadrants (not under cfg.reporting =
%   "absoluteFirst") is the error tableQuadrantCounts:missing; a SignRobust
%   struct without counts for a printed row is tableQuadrantCounts:robust.
%
% OUTPUT  out, a struct:
%   table    R.compare.quadrants.exact.counts, every measure, phase, metric
%            and scale group, with the band's counts as columns *_band once
%            the band is set, and with SignRobust the counts under the sign
%            test as columns *_robust and notRobust
%   display  the printed rows: Measure, Phase and Cases, then each outcome
%            as "n (p%)" of the row's cases; then the band's or, with
%            SignRobust, the counts under the sign test and the cases it set
%            to no change ("Not sign-robust")
%   epsilon  the band, R.compare.quadrants.epsilon (cfg.epsilonValue)
%   files    the three paths written (empty without Folder)
%
% See also QUADRANTCOUNTS, SIGNROBUSTQUADRANTS, COMPARELENSES,
%          TABLESYSTEMLEVEL, NECNAMES, MAKEDISPLAYITEMS.

arguments
    R (1,1) struct
    opts.SignRobust = []
    opts.Folder (1,1) string = ""
    opts.Name (1,1) string = "TableQuadrantCounts"
end

% The quadrant counts of the comparison step, written under
% cfg.reporting = "absoluteFirst"
if ~isfield(R.compare, "quadrants")
    error("tableQuadrantCounts:missing", "The run has no quadrant counts (cfg.reporting = ""absoluteFirst""; tracker row 29).");
end
% The counts at epsilon = 0, with the band's as columns *_band once the
% band is set
nm = necNames();
Q = R.compare.quadrants;
T = Q.exact.counts;
cols = nm.quadrants.name.';
hasBand = ~isempty(Q.band);
if hasBand
    Bc = Q.band.counts;
    for c = cols
        T.(c + "_band") = Bc.(c);
    end
end
% The counts under D28's sign test, matched by measure, phase, metric
% and scale group
hasRobust = ~isempty(opts.SignRobust);
if hasRobust
    Sc = opts.SignRobust.counts;
    keys = ["measure", "phase", "metric", "scaleGroup"];
    [tf, loc] = ismember(T(:, keys), Sc(:, keys), "rows");
    for c = [cols, "notRobust"]
        v = nan(height(T), 1);
        v(tf) = Sc.(c)(loc(tf));
        T.(local_robustName(c)) = v;
    end
end
% The printed rows: the metrics pooled ("All") over all systems, each
% count as "n (p%)" of the row's cases; the band's or the sign test's
% counts follow
P = T(T.metric == "All" & T.scaleGroup == "All", :);
lab = arrayfun(@(m) nm.measures.label(nm.measures.name == m), P.measure);
D = table(lab, local_cap(P.phase), string(P.nCases), VariableNames=["Measure", "Phase", "Cases"]);
pct = @(n) compose("%d (%.0f%%)", n, 100 * n ./ P.nCases);
for j = 1:numel(cols)
    D.(nm.quadrants.label(j)) = pct(P.(cols(j)));
end
if hasBand
    for j = 1:numel(cols)
        D.(nm.quadrants.label(j) + ", band") = pct(P.(cols(j) + "_band"));
    end
end
if hasRobust
    if any(isnan(P.notRobust))
        error("tableQuadrantCounts:robust", "The sign test has no counts for every printed row.");
    end
    for j = 1:numel(cols)
        D.(nm.quadrants.label(j) + ", sign-robust") = pct(P.(cols(j) + "_robust"));
    end
    D.(nm.display.notRobust) = pct(P.notRobust);
end
% The comment line of the files: exact signs, the band once set, and the
% sign test
e = Q.epsilon;
note = sprintf("Quadrant counts (tableQuadrantCounts.m): six metrics, 15 systems; exact signs%s%s", ...
    local_band(hasBand, e), local_robust(opts.SignRobust));
out = struct("table", T, "display", D, "epsilon", e, ...
    "files", writeTableFiles(T, D, opts.Folder, opts.Name, note));
end


function s = local_cap(s)
%LOCAL_CAP  Text with its first letter in upper case.
%   s is a string array of nonempty texts, returned with each first
%   letter capitalized.
s = upper(extractBefore(s, 2)) + extractAfter(s, 1);
end


function s = local_band(hasBand, e)
%LOCAL_BAND  The note's words on the band: its epsilon, or none (D28 as
%   amended sets no band). hasBand is true once a band is set and e is its
%   value (one, or corridor and local); s follows "exact signs" in the
%   note.
if hasBand
    s = " and band epsilon = " + strjoin(string(e), ", ");
else
    s = "; no band (D28 as amended)";
end
end


function s = local_robust(Q)
%LOCAL_ROBUST  The note's words on D28's sign test: the gravity runs and
%   metrics it uses, or nothing without it. Q is the output of
%   signRobustQuadrants.m or [].
if isempty(Q)
    s = "";
else
    s = sprintf("; sign test of D28 (as amended) on %s against %d gravity runs", ...
        strjoin(string(Q.metrics), ", "), numel(Q.runs));
end
end


function n = local_robustName(c)
%LOCAL_ROBUSTNAME  Column of the counts under the sign test: <outcome>_robust,
%   and notRobust as it is.
if c == "notRobust"
    n = c;
else
    n = c + "_robust";
end
end
