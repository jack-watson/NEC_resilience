function reg = writeRegistry(group, sources, opts)
%WRITEREGISTRY  Numbers registry: the quantities the text quotes, computed from saved runs, as CSV and LaTeX macros.
%
%   reg = WRITEREGISTRY(group, sources) evaluates every quantity of one
%   group of the numbers registry (config/registry.csv; tracker row 36,
%   decisions D46 and D47) on the saved runs that sources names, and checks
%   each against the value the text printed. The registry lists, for each
%   number the manuscript quotes, the expression that computes it from a
%   run or a set of runs, the format the text prints it in and the printed
%   value. Each row gets a status:
%     match      the formatted value equals the printed value
%     misprint   a known misprint (check "misprint"): the printed value
%                differs from the computed one, for the reason in the note
%     mismatch   the formatted value differs from the printed value where
%                the row expects them to agree (check "exact")
%     unchecked  nothing to compare (check "none", or no printed value)
%
%   group    the registry group: "rev1", the analysis numbers of the Rev1
%            main text (row 36, D46), or "rev2", the quantities the Rev2
%            main text, response letter and Supplement prose quote (row 52,
%            D61), which row 56 freezes. Group rev2 reads the sources rev2
%            (the baseline run), rev2conf (the baseline and the comment 3-4
%            configurations), rev2grav (the baseline and the 22 gravity
%            runs), rev2dr (the baseline and weighted DomiRank), rev2attr
%            (graph versions) and rev1 (the saved Rev1 run): see
%            registrySourcesRev2.m
%   sources  struct with one field per source that the group's rows name,
%            e.g. struct("rev1", runDir, "rev1gravity", setDir). A field
%            holds either
%              a run          a run folder or run id (loadRun.m), or a run
%                             state R in memory
%              a set of runs  a folder whose subfolders are saved runs
%                             (results/<set>, as NEC_runExperiments.m
%                             saves them; its _work and superseded folders
%                             are skipped), a string array of run folders,
%                             a run set in memory (runSet.m), or
%                             struct("S", runs, "C", C), a run set with its
%                             comparison compareConfigurations(runs) made
%              graph versions struct("versions", runs): runs of one
%                             configuration on successive versions of the
%                             graph, in order (run folders or ids, or run
%                             states), compared by compareGraphVersions.m
%                             (tracker row 44); the field A, if present,
%                             holds that comparison already made
%            A name that is not a folder is looked up in the repository's
%            results folder.
%
%   Each expression is MATLAB code that gives a real, finite scalar from
%     R   the run; for a set of runs, the set's baseline run by runSet.m's
%         rule (tau 0, summed ridership, whole-station removal, power 1.5,
%         the preset's DomiRank adjacency and every metric of the set; D50)
%     S   the run set (runSet.m): one element per run, in runSet's order,
%         with R, id, tau, ridership, removal, gravity, domirank, metrics,
%         permutations, label and isBaseline; [] for a single run. A set
%         read from disk keeps of each R only cfg, manifest and the fields
%         compareConfigurations.m reads (net, metrics, compare, scores, od,
%         rep and timings)
%     C   compareConfigurations(S); for graph versions, compareGraphVersions
%         of the runs (versions, topk, scores, steps, rankings), with R the
%         last version and S []; [] for a single run
%     h   helper functions:
%           h.score(R, measure, phase, cell, metric)  15-system mean of a
%               score of resilienceScores.m: measure "efficiency" or "gcc";
%               phase "recovery" (rho_r) or "failure" (D_f); cell "G_I",
%               "G_C", "S_I" or "S_C"; metric a name or label of
%               necNames().metrics, e.g. "rwbc" or "RWBC"
%           h.change(R, measure, phase, scope, metric)  100*(C/I - 1) of
%               the 15-system means of scope "G" or "S", the relative change
%               from the isolated to the connected order
%           h.changes(R, measure, metric)  the four changes: G recovery,
%               G failure, S recovery, S failure
%           h.topk(R, table, column, metric)  mean over the systems of a
%               column of R.compare.topk.T (the fixed lists of the first
%               size in cfg.topk.k; h.topk(R, "T", column, metric, k) for
%               another list size) or of R.compare.topk.F (the full
%               rankings)
%           h.stationsAllScales(R)  stations in layers of every scale
%           h.theta(S)  each run's gravity parameter, cfg.gravity.alpha, as
%               a column in the order of S, that of C.runs
%           h.runRank(C, column, metric)  each run's mean over the systems
%               of a column of C.rankings, in the order of C.runs
%           h.runScore(C, measure, phase, column, metric)  the same for a
%               column of C.scores
%           h.pick(x, mask)  x(mask)
%         Helpers of the Rev2 quantities (tracker row 52). A metric is a
%         name or label of necNames().metrics or "All" (the six pooled); a
%         scale is "All", "Urban", "Regional" or "Intercity":
%           h.rep(R, measure, phase, scope, metric, scale, stat)  one
%               statistic of the reporting rule of D27 (reportingStats.m,
%               R.compare.reporting, computed when the run lacks it): scope
%               "corridor" or "local" ("G", "S"); stat a column such as I,
%               C, diff, ratioOfMeans, median, min, max, meanOfRatios,
%               nCases or a _node or _ridership variant
%           h.quad(R, measure, phase, metric, scale, column)  a count of
%               the quadrant table at exact signs (quadrantCounts.m):
%               bothImprove, corridorGainLocalLoss, localGainCorridorLoss,
%               bothDecline, withinBand, nCases or a cell such as gain_loss
%           h.robust(S, measure, phase, metric, scale, column)  the same
%               count under D28 as amended, sign robustness
%               (signRobustQuadrants.m on the set's baseline and its runs of
%               another gravity model), or notRobust
%           h.dec(R, metric, phase, column, system)  the accessibility
%               decomposition (R.compare.decomposition): a column such as
%               dA_own, dA_cross, dA_other, dA_total or dA_local (changes
%               as fractions of A_G(0)), one value per system for the
%               metric ("All": every metric) and phase, or one system's
%           h.topkRep(R, table, stat, metric, list)  h.topk of the
%               statistic the run reports (R.compare.topk.reported: the
%               tie-aware column under random tie-breaking, D19)
%           h.topkSys(R, table, stat, metric, list)  the same, one value
%               per system in the table's order; stat may also be a key
%               column such as N, ridership or overlapChance
%           h.topkAgg(R, table, stat, metric, agg, list)  an aggregate of
%               it over the systems with a finite value: agg "mean",
%               "node" (weights N_k), "ridership" (weights R_k), "median",
%               "min" or "max". list: a fixed list size k (default the
%               first of cfg.topk.k), or a share p < 1 for the proportional
%               lists; ignored for table "F"
%           h.runVal(C, id, column)  a column of C.runs for one run id
%           h.rankCases(C, id, metric, column)  a column of C.rankings for
%               one run and metric, one value per system
%           h.scoreCases(C, id, measure, phase, metric, column)  a column
%               of C.scores for one run, measure, phase and metric ("All":
%               every metric of the run), one value per case
%           h.attrVersion(C, id, column), h.attrTopk(C, id, metric,
%               column), h.attrScore(C, id, measure, phase, metric,
%               column), h.attrRank(C, step, lens, metric, column)  values
%               of a graph-version comparison (compareGraphVersions.m):
%               its tables versions, topk, scores and rankings; attrRank
%               takes "All" for the lens or the metric and then gives a
%               column of values
%           h.minutes(C, R, scale, stat)  minutes per cost unit of tau
%               (tableSensitivity.m, D38): "min" or "max" over the scale's
%               systems
%           h.bound(R, field)  a field of the complete-overlap bound's
%               information (ridershipVectors.m, rule "largest", D17):
%               nMultiSystem, nChanged, totalSum, total, removed or
%               removedShare
%           h.gateways(S, n, what)  the n interchanges the connected RWBC
%               lens promotes most in the baseline (inspectGatewayRanks.m,
%               comment 3): what "connected", their connected ranks in
%               their own systems under the baseline and every other
%               whole-station run (a matrix, baseline first), "baseline"
%               the baseline's column alone, "isolated" their isolated
%               ranks, or "n" their systems' sizes
%           h.metricRho(S, id, metric)  Spearman correlation over the
%               corridor's stations of one run's connected station-metric
%               values with the baseline's (tracker row 46)
%           h.components(R, scale)  connected components of the union of
%               the layers' own graphs S{k} without the layers of one scale
%               (e.g. "Intercity": the corridor without Amtrak's layer;
%               "" for none)
%
%   Formats: "%.Nf" (sprintf), "%+.Nf" (sprintf, a positive value with
%   its plus sign, for differences the text prints signed; tracker row 56),
%   "int" (an integer), "int," (an integer with
%   commas between thousands, 1,659), "word" and "Word" (an integer of 0 to
%   999 in words, lower case or capitalized: "fifteen", "Ninety-one").
%
%   reg = WRITEREGISTRY(___, Name=Value) sets
%     Folder      write <Folder>/<Name>.csv, the table reg with each value
%                 at full precision, and <Folder>/<Name>.tex, one
%                 \newcommand per quantity, \nec followed by its name, with
%                 the formatted value, a negative one with a minus sign
%                 (\ensuremath{-}, in text and in math) where the CSV has a
%                 hyphen (tracker row 56) (default "": write nothing)
%     Name        file name stem (default "registry_<group>")
%     Registry    registry file (default config/registry.csv)
%     Amendments  amendment log (default config/registryAmendments.csv)
%     Frozen      date of the freeze (tracker row 56), "yyyy-MM-dd": a row
%                 added after it needs an amendment of action "add" for its
%                 group and name, dated on or after the row (default "", no
%                 freeze)
%     Strict      [true] error on a mismatch; false returns it in reg
%
%   Errors: writeRegistry:mismatch (a value differs from the printed one,
%   under Strict); writeRegistry:expression (an expression fails, a
%   helper's error included, whose message it keeps) and
%   writeRegistry:value (an expression gives no real, finite scalar);
%   writeRegistry:format (an unknown format, or a value it cannot print);
%   writeRegistry:source (a source missing from sources, or a folder
%   without saved runs); writeRegistry:group (no rows of the group, or a
%   bad group or source name); for the files writeRegistry:noFile,
%   :columns, :name, :check, :date, :duplicate and :amendment (a bad
%   amendment, or a row added after the freeze without one). The errors
%   of loadRun.m, runSet.m and compareConfigurations.m pass through.
%
% REGISTRY FILE  config/registry.csv, one row per quantity, every column
%   text (fields with commas in double quotes):
%     group       registry group, e.g. "rev1"
%     name        the macro's name after \nec: CamelCase, letters only
%                 (LaTeX allows no digits in macro names; D47), unique
%                 within its group
%     section     where the text quotes it, e.g. "Results 2.2"
%     quantity    what it is
%     source      the field of sources it is computed from
%     expression  the expression (above), with text in single quotes
%     format      the format (above)
%     printed     the value as printed, e.g. "1,659", "-3.3", "Ninety-one"
%     check       "exact", "misprint" (a known misprint, explained in the
%                 note) or "none"
%     added       date the row entered the registry, "yyyy-MM-dd"
%     note        how the value relates to the text, and for a misprint,
%                 what was printed and why
% AMENDMENT LOG  config/registryAmendments.csv: date, group, name, action
%   ("add", "change" or "remove"), reason and by, one row per change to the
%   registry after the freeze; a number first needed while writing enters
%   the registry this way (tracker, the table's preamble).
%
% OUTPUT  reg, a table with one row per quantity of the group, in the
%   registry's order: name, macro, section, quantity, source, value (full
%   precision), text (the formatted value), printed, check, status, note;
%   reg.Properties.UserData holds the group, the registry file, the
%   sources' run ids and commits, the counts of each status and the time
%   of the evaluation (created).
%
% See also LOADRUN, RUNSET, COMPARECONFIGURATIONS, COMPARELENSES,
%          RESILIENCESCORES.

arguments
    group (1,1) string
    sources (1,1) struct
    opts.Folder (1,1) string = ""
    opts.Name (1,1) string = ""
    opts.Registry (1,1) string = ""
    opts.Amendments (1,1) string = ""
    opts.Frozen (1,1) string = ""
    opts.Strict (1,1) logical = true
end

% Files: the registry and the amendment log, every column as text
root = necPaths(Add=false);
if opts.Registry == ""
    opts.Registry = fullfile(root, "config", "registry.csv");
end
if opts.Amendments == ""
    opts.Amendments = fullfile(root, "config", "registryAmendments.csv");
end
if opts.Name == ""
    opts.Name = "registry_" + group;
end
cols = ["group", "name", "section", "quantity", "source", "expression", "format", ...
    "printed", "check", "added", "note"];
T = local_read(opts.Registry, cols);
A = local_read(opts.Amendments, ["date", "group", "name", "action", "reason", "by"]);
local_validate(T, A, opts);

% The group's rows and the sources they name
T = T(T.group == group, :);
if height(T) == 0
    error("writeRegistry:group", "The registry %s has no rows of group %s.", opts.Registry, group);
end
need = unique(T.source, "stable");
missing = setdiff(need, string(fieldnames(sources)));
if ~isempty(missing)
    error("writeRegistry:source", "Group %s needs the sources %s.", group, strjoin(missing, ", "));
end
ctx = struct();
for s = need.'
    ctx.(s) = local_source(sources.(s), root);
end

% Each quantity: evaluated, formatted and checked against the printed value
% (the Rev2 helpers of tracker row 52 keep what they compute once per call
% in cache, a handle object that this call alone holds)
cache = containers.Map();
h = struct("score", @local_score, "change", @local_change, "changes", @local_changes, ...
    "topk", @local_topk, "stationsAllScales", @local_stationsAllScales, ...
    "theta", @local_theta, "runRank", @local_runRank, "runScore", @local_runScore, ...
    "pick", @(x, mask) x(mask), ...
    "rep", @local_rep, "quad", @local_quad, ...
    "robust", @(S, varargin) local_robust(cache, S, varargin{:}), ...
    "dec", @local_dec, "topkRep", @local_topkRep, "topkSys", @local_topkSys, ...
    "topkAgg", @local_topkAgg, "runVal", @local_runVal, "rankCases", @local_rankCases, ...
    "scoreCases", @local_scoreCases, "attrVersion", @local_attrVersion, ...
    "attrTopk", @local_attrTopk, "attrScore", @local_attrScore, "attrRank", @local_attrRank, ...
    "minutes", @(C, R, varargin) local_minutes(cache, C, R, varargin{:}), ...
    "bound", @local_bound, ...
    "gateways", @(S, varargin) local_gateways(cache, S, varargin{:}), ...
    "metricRho", @local_metricRho, "components", @local_components);
n = height(T);
value = nan(n, 1);
text = strings(n, 1);
status = strings(n, 1);
for i = 1:n
    c = ctx.(T.source(i));
    f = str2func("@(R, S, C, h) " + T.expression(i));
    try
        v = f(c.R, c.S, c.C, h);
    catch err
        error("writeRegistry:expression", "%s (%s): %s", T.name(i), T.expression(i), err.message);
    end
    if ~(isnumeric(v) || islogical(v)) || ~isscalar(v) || ~isreal(v) || ~isfinite(v)
        error("writeRegistry:value", "%s (%s) does not give a real, finite scalar.", ...
            T.name(i), T.expression(i));
    end
    value(i) = double(v);
    text(i) = local_format(value(i), T.format(i), T.name(i));
    if T.check(i) == "none" || T.printed(i) == ""
        status(i) = "unchecked";
    elseif text(i) == T.printed(i)
        status(i) = "match";
        if T.check(i) == "misprint"
            warning("writeRegistry:misprintMatches", ...
                "%s is flagged as a misprint, but its value %s equals the printed value.", ...
                T.name(i), text(i));
        end
    elseif T.check(i) == "misprint"
        status(i) = "misprint";
    else
        status(i) = "mismatch";
    end
end

% The table, with the group, the registry, the sources and the status
% counts in UserData
reg = table(T.name, "\nec" + T.name, T.section, T.quantity, T.source, value, text, ...
    T.printed, T.check, status, T.note, VariableNames=["name", "macro", "section", ...
    "quantity", "source", "value", "text", "printed", "check", "status", "note"]);
kinds = ["match", "misprint", "mismatch", "unchecked"];
counts = arrayfun(@(k) nnz(status == k), kinds);
srcInfo = strings(numel(need), 1);
for j = 1:numel(need)
    srcInfo(j) = need(j) + " = " + ctx.(need(j)).info;
end
reg.Properties.UserData = struct("group", group, "registry", opts.Registry, ...
    "sources", srcInfo, "counts", cell2struct(num2cell(counts(:)), cellstr(kinds), 1), ...
    "created", string(datetime("now", Format="yyyy-MM-dd HH:mm")));

% A mismatch is an error under Strict
bad = reg(reg.status == "mismatch", :);
if height(bad) > 0 && opts.Strict
    error("writeRegistry:mismatch", "%d of %d quantities differ from the printed values: %s.", ...
        height(bad), n, strjoin(bad.name + " (" + bad.text + ", printed " + bad.printed + ")", "; "));
end

% Files: the values at full precision, and the macros
if opts.Folder ~= ""
    if ~isfolder(opts.Folder), mkdir(opts.Folder); end
    out = reg;
    out.value = compose("%.17g", reg.value);
    writetable(out, fullfile(opts.Folder, opts.Name + ".csv"));
    writelines(local_macros(reg, root), fullfile(opts.Folder, opts.Name + ".tex"));
end
end


function T = local_read(file, cols)
%LOCAL_READ  A registry CSV as a table of strings with the columns cols.
%   Every column is read as text, quoted fields may hold commas, missing
%   cells become "" and blanks around a cell are trimmed.
if ~isfile(file)
    error("writeRegistry:noFile", "File not found: %s", file);
end
lines = readlines(file, "EmptyLineRule", "skip");
if isempty(lines)
    error("writeRegistry:columns", "%s is empty; it needs the columns %s.", file, strjoin(cols, ", "));
end
head = strtrim(split(strtrim(lines(1)), ",")).';
if ~isequal(head, cols)
    error("writeRegistry:columns", "%s needs the columns %s, in this order.", file, strjoin(cols, ", "));
end
io = delimitedTextImportOptions("NumVariables", numel(cols), "VariableNames", cols, ...
    "VariableTypes", repmat("string", 1, numel(cols)), "Delimiter", ",", "DataLines", [2 Inf], ...
    "EmptyLineRule", "skip", "ExtraColumnsRule", "error");
T = readtable(file, io);
for c = cols
    v = T.(c);
    v(ismissing(v)) = "";
    T.(c) = strtrim(v);
end
end


function local_validate(T, A, opts)
%LOCAL_VALIDATE  Names, formats, checks and dates of the registry and the amendment log.
%   T is the registry and A the amendment log (local_read); opts gives the
%   files' names and the freeze. Each registry row is checked first (name,
%   group and source, format, check, printed value, note, expression and
%   date); a failed check is an error that names the file and the row.
for i = 1:height(T)
    where = sprintf("%s, row %d (%s)", opts.Registry, i + 1, T.name(i));
    if isempty(regexp(T.name(i), '^[A-Z][A-Za-z]*$', 'once'))
        error("writeRegistry:name", "%s: a name is CamelCase letters only (D47).", where);
    end
    if isempty(regexp(T.group(i), '^[A-Za-z0-9]+$', 'once')) || ...
            isempty(regexp(T.source(i), '^[A-Za-z][A-Za-z0-9_]*$', 'once'))
        error("writeRegistry:group", "%s: the group and the source need letters and digits.", where);
    end
    if ~ismember(T.format(i), ["int", "int,", "word", "Word"]) && ...
            isempty(regexp(T.format(i), '^%\+?\.\d+f$', 'once'))
        error("writeRegistry:format", "%s: unknown format %s.", where, T.format(i));
    end
    if ~ismember(T.check(i), ["exact", "misprint", "none"])
        error("writeRegistry:check", "%s: the check is exact, misprint or none.", where);
    end
    if T.check(i) ~= "none" && T.printed(i) == ""
        error("writeRegistry:check", "%s: a checked row needs the printed value.", where);
    end
    if T.check(i) == "misprint" && T.note(i) == ""
        error("writeRegistry:check", "%s: a misprint needs a note.", where);
    end
    if T.expression(i) == ""
        error("writeRegistry:expression", "%s: no expression.", where);
    end
    local_date(T.added(i), where);
end
% Names are unique within their group
[~, first] = unique(T.group + "|" + T.name, "stable");
dup = setdiff(1:height(T), first);
if ~isempty(dup)
    error("writeRegistry:duplicate", "%s: %s appears twice in group %s.", opts.Registry, ...
        T.name(dup(1)), T.group(dup(1)));
end
% Each amendment: its date, action and reason
for i = 1:height(A)
    where = sprintf("%s, row %d", opts.Amendments, i + 1);
    local_date(A.date(i), where);
    if ~ismember(A.action(i), ["add", "change", "remove"]) || A.reason(i) == ""
        error("writeRegistry:amendment", "%s: the action is add, change or remove, with a reason.", where);
    end
end
% After the freeze, every row added needs its amendment
if opts.Frozen ~= ""
    frozen = local_date(opts.Frozen, "Frozen");
    for i = 1:height(T)
        added = local_date(T.added(i), "");
        if added > frozen
            ok = A.group == T.group(i) & A.name == T.name(i) & A.action == "add" & ...
                arrayfun(@(d) local_date(d, "") >= added, A.date);
            if ~any(ok)
                error("writeRegistry:amendment", ...
                    "%s (group %s) was added on %s, after the freeze of %s, without an amendment.", ...
                    T.name(i), T.group(i), T.added(i), opts.Frozen);
            end
        end
    end
end
end


function d = local_date(s, where)
%LOCAL_DATE  A date "yyyy-MM-dd" as a datetime; an error names where.
d = NaT;
if ~isempty(regexp(s, '^\d{4}-\d{2}-\d{2}$', 'once'))
    d = datetime(s, InputFormat="yyyy-MM-dd");
end
if isnat(d)
    error("writeRegistry:date", "%s: the date %s is not yyyy-MM-dd.", where, s);
end
end


function c = local_source(src, root)
%LOCAL_SOURCE  A source as a run or a set of runs, with its comparison.
%   src is a field of sources and root the repository root, whose results
%   folder holds the runs named without a folder.
%   c.R is the run (for a set, its baseline run), c.S the run set and c.C
%   compareConfigurations(c.S) ([] for a single run); for graph versions,
%   c.C is compareGraphVersions of the runs, c.R the last version and c.S
%   []. c.info names the runs and their commits.
c = struct("R", [], "S", [], "C", [], "info", "");
if isstruct(src) && isscalar(src) && isfield(src, "versions")
    % Graph versions (tracker row 44): runs of one configuration on
    % successive graphs, which runSet.m does not take together
    v = src.versions;
    if isstring(v) || ischar(v)
        v = cellstr(local_resolve(string(v), root));
    elseif isstruct(v)
        v = num2cell(v);
    end
    if isfield(src, "A") && ~isempty(src.A)
        c.C = src.A;
    else
        c.C = compareGraphVersions(v);
    end
    last = v{end};
    if ~isstruct(last)
        [last, m] = loadRun(last);
        last.manifest = m;
    end
    c.R = last;
    c.info = sprintf("%d graph versions (%s), last %s", numel(v), ...
        strjoin(string(c.C.versions.id).', ", "), local_runInfo(last));
    return
elseif isstruct(src) && isscalar(src) && isfield(src, "S") && isfield(src, "C")
    % A run set with its comparison already made
    S = src.S;
    c.S = S;
    c.C = src.C;
    c.R = S([S.isBaseline]).R;
    commits = unique(arrayfun(@(r) local_commit(r.R), S));
    c.info = sprintf("%d runs, baseline %s (commit %s)", numel(S), S([S.isBaseline]).id, ...
        strjoin(commits, ", "));
    return
elseif isstruct(src) && isfield(src, "isBaseline")
    S = src;                                   % a run set in memory
elseif isstruct(src)
    c.R = src;                                 % a run state in memory
    c.info = local_runInfo(src);
    return
else
    src = string(src);
    if isscalar(src) && ~isfolder(src) && isfolder(fullfile(root, "results", src))
        src = fullfile(root, "results", src);
    end
    if isscalar(src) && (~isfolder(src) || isfile(fullfile(src, "run.mat")))
        [R, m] = loadRun(src);                 % a run folder or run id
        R.manifest = m;
        c.R = R;
        c.info = local_runInfo(R);
        return
    end
    if isscalar(src)                           % a folder of saved runs
        d = dir(src);
        d = d([d.isdir] & ~startsWith({d.name}, [".", "_"]) & ~contains({d.name}, "__superseded"));
        dirs = fullfile(src, string({d.name}));
        dirs = dirs(arrayfun(@(x) isfile(fullfile(x, "run.mat")), dirs));
        if isempty(dirs)
            error("writeRegistry:source", "No saved runs in %s.", src);
        end
    else
        dirs = local_resolve(src, root);
    end
    % Only the fields compareConfigurations.m reads, to save memory
    S = runSet(dirs, Keep=["net", "metrics", "compare", "scores", "od", "rep", "timings"]);
end
c.S = S;
c.C = compareConfigurations(S);
c.R = S([S.isBaseline]).R;
commits = unique(arrayfun(@(r) local_commit(r.R), S));
c.info = sprintf("%d runs, baseline %s (commit %s)", numel(S), S([S.isBaseline]).id, ...
    strjoin(commits, ", "));
end


function s = local_runInfo(R)
%LOCAL_RUNINFO  "run <id> (commit <hash>)" of a run state.
id = "unsaved";
if isfield(R, "manifest") && isfield(R.manifest, "runId")
    id = string(R.manifest.runId);
end
s = sprintf("run %s (commit %s)", id, local_commit(R));
end


function s = local_commit(R)
%LOCAL_COMMIT  Short commit of the code that made a saved run; "unknown" otherwise.
s = "unknown";
if isfield(R, "manifest") && isfield(R.manifest, "git") && isfield(R.manifest.git, "commit")
    c = string(R.manifest.git.commit);
    if strlength(c) >= 7
        s = extractBefore(c, 8);
    end
end
end


function s = local_format(v, fmt, name)
%LOCAL_FORMAT  A value as the text prints it, in one of the registry's formats.
if ismember(fmt, ["int", "int,", "word", "Word"]) && v ~= round(v)
    error("writeRegistry:format", "%s: format %s needs an integer, not %g.", name, fmt, v);
end
switch fmt
    case "int"
        s = string(sprintf("%d", v));
    case "int,"
        s = string(sprintf("%d", abs(v)));
        k = strlength(s);
        while k > 3                               % commas between thousands
            s = extractBefore(s, k - 2) + "," + extractAfter(s, k - 3);
            k = k - 3;
        end
        if v < 0, s = "-" + s; end
    case {"word", "Word"}
        s = local_words(v, name);
        if fmt == "Word"
            s = upper(extractBefore(s, 2)) + extractAfter(s, 1);
        end
    otherwise
        s = string(sprintf(fmt, v));
end
end


function s = local_words(v, name)
%LOCAL_WORDS  An integer of 0 to 999 in English words, e.g. "ninety-one".
if v < 0 || v > 999
    error("writeRegistry:format", "%s: words are for integers of 0 to 999, not %g.", name, v);
end
small = ["zero", "one", "two", "three", "four", "five", "six", "seven", "eight", "nine", ...
    "ten", "eleven", "twelve", "thirteen", "fourteen", "fifteen", "sixteen", "seventeen", ...
    "eighteen", "nineteen"];
tens = ["", "", "twenty", "thirty", "forty", "fifty", "sixty", "seventy", "eighty", "ninety"];
hundreds = floor(v / 100);
rest = mod(v, 100);
parts = strings(1, 0);
if hundreds > 0
    parts(end + 1) = small(hundreds + 1) + " hundred";
end
if rest > 0 || hundreds == 0
    if rest < 20
        parts(end + 1) = small(rest + 1);
    elseif mod(rest, 10) == 0
        parts(end + 1) = tens(floor(rest / 10) + 1);
    else
        parts(end + 1) = tens(floor(rest / 10) + 1) + "-" + small(mod(rest, 10) + 1);
    end
end
s = strjoin(parts, " ");
end


function lines = local_macros(reg, root)
%LOCAL_MACROS  The LaTeX macro file: a header, then one \newcommand per quantity.
%   reg is the table of writeRegistry, with its UserData, and root the
%   repository root, whose last commit the header names; lines is a
%   string column.
u = reg.Properties.UserData;
% The repository's last commit; "unknown" without git or a repository
commit = "unknown";
try
    repo = gitrepo(root);
    commit = extractBefore(string(repo.LastCommit.ID), 8);
catch
end
% The header lines, then one \newcommand per quantity; a row that is not
% a match also gives its status and its printed value, if any
k = u.counts;
lines = [ ...
    sprintf("%% NEC numbers registry, group %s: %d quantities (writeRegistry.m, %s)", ...
        u.group, height(reg), u.created); ...
    sprintf("%% Registry %s; code at commit %s", local_relative(u.registry, root), commit); ...
    "% Sources: " + u.sources; ...
    sprintf("%% Status: %d match, %d misprint (flagged), %d mismatch, %d unchecked", ...
        k.match, k.misprint, k.mismatch, k.unchecked); ...
    "% Misprints take the computed value; the comment gives what the text printed."];
for i = 1:height(reg)
    % A negative value with a minus sign, not a hyphen (tracker row 56)
    body = reg.text(i);
    if startsWith(body, "-")
        body = "\ensuremath{-}" + extractAfter(body, 1);
    end
    line = sprintf("\\newcommand{%s}{%s}%% %s", reg.macro(i), body, reg.quantity(i));
    if reg.status(i) ~= "match" && reg.printed(i) ~= ""
        line = line + sprintf(" [%s; printed %s]", reg.status(i), reg.printed(i));
    end
    lines(end + 1, 1) = line; %#ok<AGROW>
end
end


function p = local_relative(p, root)
%LOCAL_RELATIVE  A path below the repository root as a relative path with "/".
%   p is a file path and root the repository root; a path outside root is
%   returned as it is, so the macro file's header names no folder of the
%   computer that wrote it.
p = string(p);
r = string(root);
if startsWith(p, r + filesep) || startsWith(p, r + "/")
    p = replace(extractAfter(p, strlength(r) + 1), filesep, "/");
end
end


function j = local_metricIndex(have, metric)
%LOCAL_METRICINDEX  Place of a metric (name or label of necNames) among names have.
M = necNames().metrics;
k = find(M.name == string(metric) | M.abbrev == string(metric), 1);
if isempty(k)
    error("writeRegistry:metric", "Unknown metric %s.", metric);
end
j = find(string(have) == M.name(k), 1);
if isempty(j)
    error("writeRegistry:metric", "The run has no metric %s.", M.name(k));
end
end


function lab = local_metricLabel(metric)
%LOCAL_METRICLABEL  Label (necNames().metrics.abbrev) of a metric name or label.
M = necNames().metrics;
k = find(M.name == string(metric) | M.abbrev == string(metric), 1);
if isempty(k)
    error("writeRegistry:metric", "Unknown metric %s.", metric);
end
lab = M.abbrev(k);
end


function v = local_score(R, measure, phase, cell, metric)
%LOCAL_SCORE  15-system mean of one score of a run (h.score).
%   R.scores.(measure).FR is layers x [G_C G_I S_C S_I] x metrics x
%   [recovery failure] (resilienceScores.m), rho_r in recovery and D_f in
%   failure.
col = find(["G_C", "G_I", "S_C", "S_I"] == string(cell), 1);
p = find(["recovery", "failure"] == string(phase), 1);
if isempty(col) || isempty(p)
    error("writeRegistry:score", "Unknown cell %s or phase %s.", cell, phase);
end
j = local_metricIndex(R.scores.metrics, metric);
v = mean(R.scores.(measure).FR(:, col, j, p));
end


function v = local_change(R, measure, phase, scope, metric)
%LOCAL_CHANGE  Relative change from the isolated to the connected order, in percent (h.change).
%   100*(C/I - 1) of the 15-system means, the ratio of the means that the
%   Rev1 text quotes.
scope = string(scope);
v = 100 * (local_score(R, measure, phase, scope + "_C", metric) / ...
    local_score(R, measure, phase, scope + "_I", metric) - 1);
end


function v = local_changes(R, measure, metric)
%LOCAL_CHANGES  The four changes of h.change: G recovery, G failure, S recovery, S failure.
v = [local_change(R, measure, "recovery", "G", metric), ...
    local_change(R, measure, "failure", "G", metric), ...
    local_change(R, measure, "recovery", "S", metric), ...
    local_change(R, measure, "failure", "S", metric)];
end


function v = local_topk(R, tbl, column, metric, k)
%LOCAL_TOPK  Mean over the systems of a column of the top-k tables (h.topk).
%   tbl "T": the fixed lists of k stations (default the first of
%   cfg.topk.k); "F": the full rankings.
X = R.compare.topk.(tbl);
rows = X.metric == local_metricLabel(metric);
if string(tbl) == "T"
    if nargin < 5
        k = R.cfg.topk.k(1);
    end
    rows = rows & X.listType == "fixed" & X.k == k;
end
x = X.(column)(rows);
if numel(x) ~= height(R.net.layers)
    error("writeRegistry:topk", "Expected one row per system in topk.%s for %s; found %d.", ...
        tbl, metric, numel(x));
end
v = mean(x);
end


function v = local_stationsAllScales(R)
%LOCAL_STATIONSALLSCALES  Stations in at least one layer of every scale.
L = R.net.layers;
scales = unique(L.scaleLabel);
in = false(size(R.net.member, 1), numel(scales));
for s = 1:numel(scales)
    in(:, s) = any(R.net.member(:, L.scaleLabel == scales(s)), 2);
end
v = nnz(all(in, 2));
end


function v = local_theta(S)
%LOCAL_THETA  Gravity parameter (cfg.gravity.alpha) of each run of a set, as a column.
v = arrayfun(@(r) r.R.cfg.gravity.alpha, S(:));
end


function v = local_runRank(C, column, metric)
%LOCAL_RUNRANK  Each run's mean over the systems of a column of C.rankings, in run order.
X = C.rankings(C.rankings.metric == local_metricLabel(metric), :);
v = local_perRun(X, column, C.runs.id, "rankings");
end


function v = local_runScore(C, measure, phase, column, metric)
%LOCAL_RUNSCORE  Each run's mean over the systems of a column of C.scores, in run order.
X = C.scores(C.scores.measure == string(measure) & C.scores.phase == string(phase) & ...
    C.scores.metric == local_metricLabel(metric), :);
v = local_perRun(X, column, C.runs.id, "scores");
end


function v = local_perRun(X, column, ids, what)
%LOCAL_PERRUN  Mean of X.(column) for each run id in ids; a run without rows is an error.
v = nan(numel(ids), 1);
for r = 1:numel(ids)
    x = X.(column)(X.id == ids(r));
    if isempty(x)
        error("writeRegistry:runs", "Run %s has no rows in C.%s for this selection.", ids(r), what);
    end
    v(r) = mean(x);
end
end


% -------------------------------------------------------------------------
% Helpers of the Rev2 quantities (tracker row 52)
% -------------------------------------------------------------------------

function dirs = local_resolve(dirs, root)
%LOCAL_RESOLVE  Run names as folders: a name that is not a folder is looked up in the results folder.
dirs = string(dirs);
for i = 1:numel(dirs)
    if ~isfolder(dirs(i)) && isfolder(fullfile(root, "results", dirs(i)))
        dirs(i) = fullfile(root, "results", dirs(i));
    end
end
end


function m = local_metricOrAll(metric)
%LOCAL_METRICORALL  "All", or the label (necNames().metrics.abbrev) of a metric name or label.
if string(metric) == "All"
    m = "All";
else
    m = local_metricLabel(metric);
end
end


function v = local_one(T, rows, column, what)
%LOCAL_ONE  T.(column) at the one row of the logical index rows; another count is an error.
if nnz(rows) ~= 1
    error("writeRegistry:rows", "Expected one row of %s; found %d.", what, nnz(rows));
end
v = T.(column)(rows);
end


function v = local_rep(R, measure, phase, scope, metric, scale, stat)
%LOCAL_REP  One statistic of the reporting rule of D27 (h.rep).
%   R.compare.reporting (reportingStats.m), or reportingStats(R.scores,
%   R.net) for a run that lacks it (the rev1 preset). scope "corridor" or
%   "local" ("G" or "S"), metric a name or label or "All", scale "All",
%   "Urban", "Regional" or "Intercity", stat a column of the table.
if isfield(R, "compare") && isfield(R.compare, "reporting") && istable(R.compare.reporting)
    T = R.compare.reporting;
else
    T = reportingStats(R.scores, R.net);
end
scope = string(scope);
if scope == "G", scope = "corridor"; elseif scope == "S", scope = "local"; end
m = local_metricOrAll(metric);
rows = T.measure == string(measure) & T.phase == string(phase) & T.scope == scope & ...
    T.metric == m & T.scaleGroup == string(scale);
v = local_one(T, rows, stat, sprintf("the reporting table for %s, %s, %s, %s, %s", ...
    measure, phase, scope, m, scale));
end


function v = local_quad(R, measure, phase, metric, scale, column)
%LOCAL_QUAD  A count of the quadrant table at exact signs (h.quad).
%   R.compare.quadrants.exact.counts (quadrantCounts.m, epsilon 0), or
%   quadrantCounts(R.scores, R.net.layers, 0) for a run that lacks it.
if isfield(R, "compare") && isfield(R.compare, "quadrants") && isfield(R.compare.quadrants, "exact")
    Q = R.compare.quadrants.exact.counts;
else
    Q = quadrantCounts(R.scores, R.net.layers, 0);
    Q = Q.counts;
end
v = local_countRow(Q, measure, phase, metric, scale, column);
end


function v = local_countRow(Q, measure, phase, metric, scale, column)
%LOCAL_COUNTROW  One count of a quadrant count table (quadrantCounts.m's form).
m = local_metricOrAll(metric);
rows = Q.measure == string(measure) & Q.phase == string(phase) & Q.metric == m & ...
    Q.scaleGroup == string(scale);
v = local_one(Q, rows, column, sprintf("the quadrant counts for %s, %s, %s, %s", ...
    measure, phase, m, scale));
end


function v = local_robust(cache, S, measure, phase, metric, scale, column)
%LOCAL_ROBUST  A count of the quadrant table under D28 as amended (h.robust).
%   signRobustQuadrants.m on the set's baseline and the runs of S whose
%   gravity model differs from the baseline's (in the rev2 set, the 21 runs
%   besides grav_power_1.50, the baseline's own model; tracker row 45);
%   computed once per set and kept in cache.
if isempty(S) || ~isstruct(S) || ~isfield(S, "isBaseline")
    error("writeRegistry:robust", "h.robust needs a run set with gravity runs.");
end
b = find([S.isBaseline], 1);
g = string({S.gravity});
use = ~[S.isBaseline] & g ~= g(b);
key = "robust|" + strjoin(sort(string({S.id})), ",");
if ~isKey(cache, key)
    if ~any(use)
        error("writeRegistry:robust", "The set has no run of another gravity model than its baseline.");
    end
    cache(key) = signRobustQuadrants(S(b).R, {S(use).R});
end
Q = cache(key);
v = local_countRow(Q.counts, measure, phase, metric, scale, column);
end


function v = local_dec(R, metric, phase, column, system)
%LOCAL_DEC  The accessibility decomposition by user group (h.dec).
%   R.compare.decomposition (accessibilityDecomposition.m): the column for
%   one metric ("All": every metric) and phase, one value per system in the
%   table's order, or the value of one system (a name of R.net.layers.name).
D = R.compare.decomposition;
m = local_metricOrAll(metric);
rows = D.phase == string(phase);
if m ~= "All"
    rows = rows & D.metric == m;
end
if nargin >= 5
    v = local_one(D, rows & D.system == string(system), column, ...
        sprintf("the decomposition for %s, %s, %s", m, phase, system));
else
    v = D.(column)(rows);
    if isempty(v)
        error("writeRegistry:rows", "No rows of the decomposition for %s, %s.", m, phase);
    end
end
end


function col = local_reportedColumn(R, tbl, stat)
%LOCAL_REPORTEDCOLUMN  The column of the top-k table that the run reports for stat.
%   R.compare.topk.reported names the tie-aware columns under random
%   tie-breaking (D19): stat itself or stat + "Tie"; stat when none does.
col = string(stat);
if isfield(R.compare.topk, "reported") && isfield(R.compare.topk.reported, tbl)
    rep = string(R.compare.topk.reported.(tbl));
    c = rep(rep == col | rep == col + "Tie");
    if ~isempty(c)
        col = c(1);
    end
end
end


function rows = local_topkRows(R, tbl, metric, list)
%LOCAL_TOPKROWS  Rows of a top-k table for one metric: table "F", or the lists of table "T".
%   list: a fixed list size k (default the first of cfg.topk.k), or a share
%   p < 1 for the proportional lists; one row per system is required.
X = R.compare.topk.(tbl);
rows = X.metric == local_metricLabel(metric);
if string(tbl) == "T"
    if nargin < 4 || isempty(list)
        list = R.cfg.topk.k(1);
    end
    if list < 1
        rows = rows & X.listType == "proportional" & abs(X.listParam - list) < 1e-9;
    else
        rows = rows & X.listType == "fixed" & X.k == list;
    end
end
end


function v = local_topkSys(R, tbl, stat, metric, list)
%LOCAL_TOPKSYS  A reported top-k statistic, one value per system (h.topkSys).
%   A list with k >= N has no row for that system (topkDiagnostics.m), so a
%   fixed list may give fewer than 15 values.
if nargin < 5, list = []; end
X = R.compare.topk.(tbl);
rows = local_topkRows(R, tbl, metric, list);
v = X.(local_reportedColumn(R, tbl, stat))(rows);
end


function v = local_topkRep(R, tbl, stat, metric, list)
%LOCAL_TOPKREP  Mean over the systems of a reported top-k statistic (h.topkRep).
if nargin < 5, list = []; end
x = local_topkSys(R, tbl, stat, metric, list);
if string(tbl) == "T" && isempty(list) && numel(x) ~= height(R.net.layers)
    error("writeRegistry:topk", "Expected one row per system for %s; found %d.", metric, numel(x));
end
v = mean(x);
end


function v = local_topkAgg(R, tbl, stat, metric, agg, list)
%LOCAL_TOPKAGG  An aggregate over the systems of a reported top-k statistic (h.topkAgg).
%   Over the systems with a finite value: "mean", "node" (weights N_k),
%   "ridership" (weights R_k, the table's ridership column), "median",
%   "min" or "max", as aggregateBySystem.m computes them.
if nargin < 6, list = []; end
x = local_topkSys(R, tbl, stat, metric, list);
N = local_topkSys(R, tbl, "N", metric, list);
W = local_topkSys(R, tbl, "ridership", metric, list);
ok = isfinite(x);
switch string(agg)
    case "mean",      v = mean(x(ok));
    case "node",      ok = ok & isfinite(N) & N > 0;  v = sum(N(ok) .* x(ok)) / sum(N(ok));
    case "ridership", ok = ok & isfinite(W) & W > 0;  v = sum(W(ok) .* x(ok)) / sum(W(ok));
    case "median",    v = median(x(ok));
    case "min",       v = min(x(ok));
    case "max",       v = max(x(ok));
    otherwise
        error("writeRegistry:topk", "Unknown aggregate %s.", agg);
end
end


function v = local_runVal(C, id, column)
%LOCAL_RUNVAL  A column of C.runs for one run id (h.runVal).
v = local_one(C.runs, C.runs.id == string(id), column, "C.runs for run " + id);
end


function v = local_rankCases(C, id, metric, column)
%LOCAL_RANKCASES  A column of C.rankings for one run and metric, one value per system (h.rankCases).
rows = C.rankings.id == string(id) & C.rankings.metric == local_metricLabel(metric);
if ~any(rows)
    error("writeRegistry:runs", "Run %s has no rows in C.rankings for %s.", id, metric);
end
v = C.rankings.(column)(rows);
end


function v = local_scoreCases(C, id, measure, phase, metric, column)
%LOCAL_SCORECASES  A column of C.scores for one run, measure, phase and metric, one value per case (h.scoreCases).
rows = C.scores.id == string(id) & C.scores.measure == string(measure) & ...
    C.scores.phase == string(phase);
m = local_metricOrAll(metric);
if m ~= "All"
    rows = rows & C.scores.metric == m;
end
if ~any(rows)
    error("writeRegistry:runs", "Run %s has no rows in C.scores for %s, %s, %s.", id, measure, phase, m);
end
v = C.scores.(column)(rows);
end


function v = local_attrVersion(A, id, column)
%LOCAL_ATTRVERSION  A column of a graph-version comparison's versions table (h.attrVersion).
v = local_one(A.versions, A.versions.id == string(id), column, "the versions table for " + id);
end


function v = local_attrTopk(A, id, metric, column)
%LOCAL_ATTRTOPK  A column of a graph-version comparison's top-k table (h.attrTopk).
v = local_one(A.topk, A.topk.id == string(id) & A.topk.metric == local_metricLabel(metric), ...
    column, "the version top-k table for " + id);
end


function v = local_attrScore(A, id, measure, phase, metric, column)
%LOCAL_ATTRSCORE  A column of a graph-version comparison's scores table (h.attrScore).
rows = A.scores.id == string(id) & A.scores.measure == string(measure) & ...
    A.scores.phase == string(phase) & A.scores.metric == local_metricOrAll(metric);
v = local_one(A.scores, rows, column, "the version scores table for " + id);
end


function v = local_attrRank(A, step, lens, metric, column)
%LOCAL_ATTRRANK  A column of a graph-version comparison's rankings table (h.attrRank).
%   lens "connected", "isolated" or "All"; metric a name or label or "All";
%   one value, or a column when lens or metric is "All".
rows = A.rankings.step == string(step);
if string(lens) ~= "All"
    rows = rows & A.rankings.lens == string(lens);
end
m = local_metricOrAll(metric);
if m ~= "All"
    rows = rows & A.rankings.metric == m;
end
if ~any(rows)
    error("writeRegistry:rows", "No rows of the version rankings for %s, %s, %s.", step, lens, m);
end
v = A.rankings.(column)(rows);
end


function v = local_minutes(cache, C, R, scale, stat)
%LOCAL_MINUTES  Minutes per cost unit of tau over a scale's systems (h.minutes; D38).
%   tableSensitivity.m's out.minutes: each system's median over its links
%   of the minutes a link takes at its scale's speed, per cost unit;
%   computed once per call and kept in cache.
key = "minutes|" + string(C.baseline);
if ~isKey(cache, key)
    s = tableSensitivity(C, R);
    cache(key) = s.minutes;
end
M = cache(key);
x = M.minutesPerUnit(M.scale == string(scale));
if isempty(x)
    error("writeRegistry:rows", "No system of scale %s.", scale);
end
switch string(stat)
    case "min", v = min(x);
    case "max", v = max(x);
    otherwise
        error("writeRegistry:minutes", "stat is min or max, not %s.", stat);
end
end


function v = local_bound(R, field)
%LOCAL_BOUND  A field of the complete-overlap bound's information (h.bound; D17).
[~, info] = ridershipVectors(R.net, "largest");
v = info.(field);
end


function v = local_gateways(cache, S, n, what)
%LOCAL_GATEWAYS  Ranks of the gateways the connected RWBC lens promotes most (h.gateways).
%   inspectGatewayRanks.m on the set: its n interchanges of largest
%   promotion in the baseline, with their isolated ranks, their systems'
%   sizes and their connected ranks under the baseline and every other
%   whole-station run (the baseline first); computed once per set and n.
if nargin < 4, what = "connected"; end
key = "gateways|" + n + "|" + strjoin(sort(string({S.id})), ",");
if ~isKey(cache, key)
    out = inspectGatewayRanks(S, N=n);
    if isfield(out, "figure") && isgraphics(out.figure)
        close(out.figure);
    end
    cache(key) = out.data;
end
D = cache(key);
cols = startsWith(string(D.Properties.VariableNames), "rank_");
switch string(what)
    case "connected"
        v = D{:, cols};
    case "baseline"
        v = D{:, find(cols, 1)};
    case "isolated"
        v = D.rankI;
    case "n"
        v = D.n;
    otherwise
        error("writeRegistry:gateways", "what is connected, baseline, isolated or n, not %s.", what);
end
end


function v = local_metricRho(S, id, metric)
%LOCAL_METRICRHO  Spearman correlation over the corridor's stations of a run's connected metric values with the baseline's (h.metricRho).
f = necNames().metrics.name(local_metricIndex(necNames().metrics.name, metric));
B = S([S.isBaseline]).R;
r = S(string({S.id}) == string(id));
if numel(r) ~= 1
    error("writeRegistry:runs", "The set has no single run %s.", id);
end
v = corr(r.R.metrics.connected.(f), B.metrics.connected.(f), Type="Spearman", Rows="complete");
end


function v = local_components(R, scale)
%LOCAL_COMPONENTS  Connected components of the union of the layers' own graphs without one scale's layers (h.components).
%   Each layer contributes its own links (net.S{k}), so a link that only
%   the excluded layers run does not join two stations of the others.
L = R.net.layers;
keep = find(L.scaleLabel ~= string(scale));
a = strings(0, 1);
b = strings(0, 1);
allNames = strings(0, 1);
for k = keep(:).'
    Sk = R.net.S{k};
    names = string(Sk.Nodes.Name);
    allNames = [allNames; names]; %#ok<AGROW>
    e = Sk.Edges.EndNodes;
    if iscell(e) || isstring(e)
        e = string(e);
    else
        e = names(e);
    end
    a = [a; e(:, 1)]; %#ok<AGROW>
    b = [b; e(:, 2)]; %#ok<AGROW>
end
U = graph(a, b);
U = addnode(U, setdiff(unique(allNames), string(U.Nodes.Name)));
v = max(conncomp(U));
end
