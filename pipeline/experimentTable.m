function E = experimentTable(file)
%EXPERIMENTTABLE  The experiment runner's configuration table, read and checked.
%
%   E = EXPERIMENTTABLE(file) reads the configuration table of the
%   experiment runner (config/experiments.csv; NEC_runExperiments.m,
%   tracker row 35) and returns it as a table, one row per configuration,
%   with the configuration built and checked. file is the path of the
%   table (string scalar or character vector), whose columns are
%     set        group of configurations whose runs are saved together in
%                results/<set>/ (letters, digits, '_', '-'): "rev2" (the
%                analysis runs of tracker rows 44-50), "rev1gravity" (the
%                regression against run D, row 35), "check" (the runner's
%                own checks)
%     id         name of the configuration and of its run folder, unique
%                within its set (letters, digits, '_', '-', '.')
%     family     kind of configuration: baseline, graphs, tau, ridership,
%                removal, domirank, gravity, check
%     rows       tracker rows that use it, e.g. "45" or "35;44"
%     preset     "rev1" or "rev2" (necConfig.m)
%     overrides  settings that differ from the preset, as name=value pairs
%                separated by semicolons, e.g. "tau=2; removal=layer";
%                values are numbers, true/false, nan or text (double quotes
%                are removed)
%     metrics    "all" (or empty), or the names of the metrics to run
%                (necNames), separated by semicolons or spaces, e.g. "rwbc"
%                for the rev1gravity runs (decision D43)
%     reuse      ids of configurations of the same set whose task stores
%                the run may take tasks from (runStressTests.m), separated
%                by semicolons or spaces; tasks are taken only where the
%                context of the stress tests is the same
%     notes      free text, without commas
%   Every column is read as text, with empty cells as "" and blanks
%   trimmed; rows with an empty id are dropped. E holds these columns, as
%   strings, and adds
%     cfg        1-by-1 cell: necConfig(preset, overrides...)
%     metricList 1-by-1 cell: string row of metric names (empty for "all")
%     reuseList  1-by-1 cell: string row of reused ids
%     pairs      1-by-1 cell: the overrides as a Name, Value cell row
%
%   Errors, naming the file and, where one is at fault, the row:
%   experimentTable:noFile (no such file), experimentTable:columns (a
%   column missing, or an empty file), experimentTable:id and
%   experimentTable:set (other characters than those above),
%   experimentTable:override (an override that is not name=value),
%   experimentTable:config (a configuration that necConfig refuses),
%   experimentTable:metric (an unknown metric), experimentTable:duplicate
%   (an id repeated within its set) and experimentTable:reuse (a reused id
%   missing from the set).
%
% See also NEC_RUNEXPERIMENTS, NECCONFIG, RUNPIPELINE.

arguments
    file (1,1) string
end

% The file, and the columns it must have
if ~isfile(file)
    error("experimentTable:noFile", "Experiment table not found: %s", file);
end
cols = ["set", "id", "family", "rows", "preset", "overrides", "metrics", "reuse", "notes"];
% The header is the first line; every column is read as text (no type or
% header detection, which a table of one or two rows can mislead)
lines = readlines(file, "EmptyLineRule", "skip");
if isempty(lines)
    error("experimentTable:columns", "%s is empty; it needs the columns %s.", file, strjoin(cols, ", "));
end
head = strtrim(split(strtrim(lines(1)), ",")).';
if ~isempty(setdiff(cols, head))
    error("experimentTable:columns", "%s needs the columns %s.", file, strjoin(cols, ", "));
end
% The data rows, every column as text; a row with more cells than the
% header (e.g. a comma in the notes) is an error
io = delimitedTextImportOptions("NumVariables", numel(head), "VariableNames", head, ...
    "VariableTypes", repmat("string", 1, numel(head)), "Delimiter", ",", "DataLines", [2 Inf], ...
    "EmptyLineRule", "skip", "ExtraColumnsRule", "error");
T = readtable(file, io);
% The known columns in order, missing cells as "", blanks trimmed; rows
% without an id dropped
T = T(:, cols);
for c = cols
    v = T.(c);
    v(ismissing(v)) = "";
    T.(c) = strtrim(v);
end
T = T(T.id ~= "", :);
n = height(T);
names = necNames().metrics.name.';

% Each row: id and set checked, the configuration built from the preset
% and the overrides, the metric and reuse lists read
[cfgs, metricList, reuseList, pairs] = deal(cell(n, 1));
for i = 1:n
    where = sprintf("%s, row %d (%s/%s)", file, i + 1, T.set(i), T.id(i));
    if isempty(regexp(T.id(i), '^[A-Za-z0-9_.\-]+$', 'once'))
        error("experimentTable:id", "%s: the id may hold letters, digits, '_', '-' and '.'.", where);
    end
    if isempty(regexp(T.set(i), '^[A-Za-z0-9_\-]+$', 'once'))
        error("experimentTable:set", "%s: the set may hold letters, digits, '_' and '-'.", where);
    end
    pairs{i} = local_pairs(T.overrides(i), where);
    try
        cfgs{i} = necConfig(T.preset(i), pairs{i}{:});
    catch err
        error("experimentTable:config", "%s: %s", where, err.message);
    end
    m = local_list(T.metrics(i));
    if isempty(m) || isequal(m, "all")
        m = strings(1, 0);
    else
        bad = setdiff(m, names);
        if ~isempty(bad)
            error("experimentTable:metric", "%s: unknown metric(s) %s.", where, strjoin(bad, ", "));
        end
    end
    metricList{i} = m;
    reuseList{i} = local_list(T.reuse(i));
end

% Ids unique within a set; reused ids present in the same set
for s = unique(T.set).'
    ids = T.id(T.set == s);
    [u, ~, j] = unique(ids);
    dup = u(accumarray(j, 1) > 1);
    if ~isempty(dup)
        error("experimentTable:duplicate", "Set %s repeats the id(s) %s.", s, strjoin(dup, ", "));
    end
end
for i = 1:n
    missing = setdiff(reuseList{i}, T.id(T.set == T.set(i)));
    if ~isempty(missing)
        error("experimentTable:reuse", "%s/%s reuses %s, which set %s lacks.", ...
            T.set(i), T.id(i), strjoin(missing, ", "), T.set(i));
    end
end
% The table with the built configurations and the lists
E = T;
E.cfg = cfgs;
E.metricList = metricList;
E.reuseList = reuseList;
E.pairs = pairs;
end


function p = local_pairs(text, where)
%LOCAL_PAIRS  "a=1; b.c=x" as {"a", 1, "b.c", "x"}.
%   p = LOCAL_PAIRS(text, where) reads text, one cell of the overrides
%   column, into a 1-by-2m cell row of names and values for necConfig;
%   where names the row in errors. A value "true" or "false" (any case)
%   becomes logical, "nan" NaN, a number a double, and any other text a
%   string without its double quotes.
p = {};
for part = split(text, ";").'
    s = strtrim(part);
    if s == ""
        continue
    end
    % Name and value split at the first "="
    k = strfind(s, "=");
    if isempty(k)
        error("experimentTable:override", "%s: override ""%s"" is not name=value.", where, s);
    end
    name = strtrim(extractBefore(s, k(1)));
    value = strtrim(extractAfter(s, k(1)));
    value = erase(value, """");
    % The value's type: logical, NaN, number, or else text
    num = str2double(value);
    if any(strcmpi(value, ["true", "false"]))
        v = strcmpi(value, "true");
    elseif strcmpi(value, "nan")
        v = NaN;
    elseif ~isnan(num)
        v = num;
    else
        v = value;
    end
    p = [p, {name, v}]; %#ok<AGROW>
end
end


function v = local_list(text)
%LOCAL_LIST  "a; b c" as ["a" "b" "c"]; "" as an empty string row.
%   v = LOCAL_LIST(text) splits one cell of the metrics or reuse column at
%   semicolons and spaces into a 1-by-n string row.
v = split(strtrim(text), [";", " "]).';
v = strtrim(v);
v = v(v ~= "");
if isempty(v)
    v = strings(1, 0);
end
end
