function A = aggregateBySystem(T, opts)
%AGGREGATEBYSYSTEM  Summaries of per-system statistics, unweighted and weighted.
%
%   A = AGGREGATEBYSYSTEM(T) summarizes a table that has one row per
%   system within each group, such as the outputs T, F and P of
%   topkDiagnostics.m. For every group, scale group ("All", then each
%   scale) and value variable, A gives the number of systems with a finite
%   value, the unweighted mean, the node-weighted mean (weights N_k,
%   stations), the ridership-weighted mean (weights R_k, system
%   ridership), the median, the minimum and the maximum, and the largest
%   single system's share of each weight.
%
%   A = AGGREGATEBYSYSTEM(T, Name=Value) sets the options listed below.
%   Tables from topkDiagnostics.m store their grouping and value variables
%   in T.Properties.UserData and need no options. For other per-system
%   tables, e.g. the scores of comment 6 in the cases of quadrantCounts.m,
%   name the variables:
%       A = aggregateBySystem(Q.cases, GroupVars=["measure", "phase", ...
%           "metric"], Vars=["G_I", "G_C", "dG", "S_I", "S_C", "dS"]);
%   (that table has no N or ridership column, so its weighted means are
%   NaN).
%
%   Weighted means use the systems whose value is finite and whose weight
%   is finite and positive:
%       mean_w = sum_k w_k * v_k / sum_k w_k.
%   In the Rev1 data the NYC Subway holds 23.9% of the node weight (423 of
%   1,769 system stations) and 59.5% of the ridership weight (FY2019
%   station ridership), so the ridership-weighted mean is close to the NYC
%   Subway value; report it beside the other means, not instead of them.
%   maxNodeShare and maxRidershipShare show how much one system dominates.
%   Systems without a value (e.g. lists with k >= N, which
%   topkDiagnostics.m does not evaluate) are left out of every statistic;
%   nSystems counts those included.
%
%   Variables that T lacks, and value variables that are not numeric
%   columns, are the error aggregateBySystem:vars; a system that appears
%   twice in a group and scale group, the error aggregateBySystem:duplicate.
%
% -------------------------------------------------------------------------
% NAME-VALUE OPTIONS  (default in brackets)
% -------------------------------------------------------------------------
%   Vars               [T.Properties.UserData.valueVars, else every numeric
%                      or logical column that is not a key or weight]
%                      Variables to summarize.
%   GroupVars          [T.Properties.UserData.groupVars, else none]
%                      Variables that define groups, e.g. ["metric",
%                      "listType", "listParam"]. Proportional lists are
%                      grouped by the share p, so their k differs by system.
%   SystemVar          ["system"] System identifier; each system may appear
%                      only once per group and scale group.
%   ScaleVar           ["scale"] Scale of each system.
%   NodeWeightVar      ["N"] Node weight (stations).
%   RidershipWeightVar [UserData.ridershipWeightVar, else "ridership"]
%                      Ridership weight; "" for none.
%   ScaleOrder         [["Urban", "Regional", "Intercity"]] Order of the
%                      scale groups; other scales follow in table order.
%   IncludeAll         [true] Include the scale group "All".
%   ByScale            [true] Include one scale group per scale.
%
% -------------------------------------------------------------------------
% OUTPUT
% -------------------------------------------------------------------------
%   A   One row per group x scale group x variable: the group variables,
%       scaleGroup, variable, nSystems, meanUnweighted, meanNodeWeighted,
%       meanRidershipWeighted, median, min, max, maxNodeShare,
%       maxRidershipShare. A scale group without systems in a group has no
%       rows. A.Properties.UserData records the source ("aggregateBySystem"),
%       groupVars, vars, nodeWeightVar and ridershipWeightVar.
%
% -------------------------------------------------------------------------
% EXAMPLES
% -------------------------------------------------------------------------
%   [Tk, Fk, Pk] = topkDiagnostics(pS);
%   Ak = aggregateBySystem(Tk);
%   q = Ak.metric == "RWBC" & Ak.listType == "fixed" & Ak.listParam == 10 ...
%       & Ak.scaleGroup == "All" & ismember(Ak.variable, ["overlap", "kappa"]);
%   Ak(q, ["variable", "meanUnweighted", "meanNodeWeighted", ...
%          "meanRidershipWeighted", "median", "min", "max"])
%
%   % Wide layout: one column per variable for one statistic
%   W = unstack(Ak(:, ["metric", "listType", "listParam", "scaleGroup", ...
%       "variable", "meanNodeWeighted"]), "meanNodeWeighted", "variable");
%
% See also TOPKDIAGNOSTICS, COMPARELENSES, QUADRANTCOUNTS.


% =========================================================================
% 0. ARGUMENTS
% =========================================================================
arguments
    % Per-system table: one row per system within each group.
    T table
    % Name-value options; see the header for full descriptions.
    opts.Vars string = "<auto>"
    opts.GroupVars string = "<auto>"
    opts.SystemVar (1,1) string = "system"
    opts.ScaleVar (1,1) string = "scale"
    opts.NodeWeightVar (1,1) string = "N"
    opts.RidershipWeightVar string = "<auto>"
    opts.ScaleOrder string = ["Urban", "Regional", "Intercity"]
    opts.IncludeAll (1,1) logical = true
    opts.ByScale (1,1) logical = true
end

vn = string(T.Properties.VariableNames);
ud = T.Properties.UserData;
hasUD = isstruct(ud) && isscalar(ud);

% --- 0.1 Grouping, weight and value variables ------------------------------
if isscalar(opts.GroupVars) && opts.GroupVars == "<auto>"
    if hasUD && isfield(ud, "groupVars")
        groupVars = string(ud.groupVars);
    else
        groupVars = strings(1, 0);
    end
else
    groupVars = opts.GroupVars;
end
groupVars = reshape(groupVars(strlength(groupVars) > 0), 1, []);

nodeVar = opts.NodeWeightVar;
if isscalar(opts.RidershipWeightVar) && opts.RidershipWeightVar == "<auto>"
    if hasUD && isfield(ud, "ridershipWeightVar")
        riderVar = string(ud.ridershipWeightVar);
    else
        riderVar = "ridership";
    end
else
    riderVar = opts.RidershipWeightVar;
end
if isempty(riderVar)
    riderVar = "";
end
riderVar = riderVar(1);

if isscalar(opts.Vars) && opts.Vars == "<auto>"
    if hasUD && isfield(ud, "valueVars")
        vars = string(ud.valueVars);
    else
        excl = [groupVars, opts.SystemVar, opts.ScaleVar, nodeVar, riderVar, "systemIndex"];
        isNum = false(size(vn));
        for j = 1:numel(vn)
            x = T.(vn(j));
            isNum(j) = (isnumeric(x) || islogical(x)) && iscolumn(x);
        end
        vars = vn(isNum & ~ismember(vn, excl));
    end
else
    vars = opts.Vars;
end
vars = reshape(vars, 1, []);

missingVars = setdiff([groupVars, opts.SystemVar, vars], vn);
if ~isempty(missingVars)
    error("aggregateBySystem:vars", "T has no variable(s) %s.", strjoin(missingVars, ", "));
end
for v = vars
    x = T.(v);
    if ~((isnumeric(x) || islogical(x)) && iscolumn(x))
        error("aggregateBySystem:vars", "Value variable %s is not a numeric column.", v);
    end
end

% --- 0.2 Scale groups ------------------------------------------------------
nT = height(T);
if ismember(opts.ScaleVar, vn)
    sc = string(T.(opts.ScaleVar));
    sc(ismissing(sc)) = "";
else
    sc = strings(nT, 1);
end
present = reshape(unique(sc(strlength(sc) > 0), "stable"), 1, []);
order = reshape(opts.ScaleOrder, 1, []);
ordered = [order(ismember(order, present)), present(~ismember(present, order))];
scaleGroups = strings(1, 0);
if opts.IncludeAll
    scaleGroups = "All";
end
if opts.ByScale
    scaleGroups = [scaleGroups, ordered];
end

% --- 0.3 Groups, in order of first appearance ------------------------------
if isempty(groupVars)
    gid = ones(nT, 1);
    firstRow = (1:min(1, nT))';
else
    key = strings(nT, 1);
    for v = groupVars
        key = key + "|" + local_key(T.(v));
    end
    [~, firstRow, gid] = unique(key, "stable");
end
nG = numel(firstRow);


% =========================================================================
% 1. SUMMARIES
% =========================================================================
% Systems, weights (NaN where T has no weight column) and values as doubles
sysCol = string(T.(opts.SystemVar));
wN = nan(nT, 1);                              % node weights
if strlength(nodeVar) > 0 && ismember(nodeVar, vn)
    wN = double(T.(nodeVar));
end
wR = nan(nT, 1);                              % ridership weights
if strlength(riderVar) > 0 && ismember(riderVar, vn)
    wR = double(T.(riderVar));
end
nV = numel(vars);
X = zeros(nT, nV);
for j = 1:nV
    X(:, j) = double(T.(vars(j)));
end

% One row per group x scale group x variable, over the systems with a
% finite value
nS = numel(scaleGroups);
cap = nG * nS * nV;
gRow = zeros(cap, 1);
sgOut = strings(cap, 1);
varOut = strings(cap, 1);
nSystems = zeros(cap, 1);
[mU, mN, mR, med, mn, mx, shN, shR] = deal(nan(cap, 1));
r = 0;
for g = 1:nG
    inG = gid == g;
    for s = 1:nS
        if scaleGroups(s) == "All"
            rows = inG;
        else
            rows = inG & sc == scaleGroups(s);
        end
        if ~any(rows)
            continue
        end
        if numel(unique(sysCol(rows))) < nnz(rows)
            error("aggregateBySystem:duplicate", ...
                "A system appears more than once in group %d (%s); add grouping variables.", ...
                g, scaleGroups(s));
        end
        for j = 1:nV
            r = r + 1;
            gRow(r) = firstRow(g);
            sgOut(r) = scaleGroups(s);
            varOut(r) = vars(j);
            x = X(rows, j);
            ok = isfinite(x);
            nSystems(r) = nnz(ok);
            if nSystems(r) == 0
                continue
            end
            mU(r) = mean(x(ok));
            med(r) = median(x(ok));
            mn(r) = min(x(ok));
            mx(r) = max(x(ok));
            [mN(r), shN(r)] = local_wmean(x, wN(rows), ok);
            [mR(r), shR(r)] = local_wmean(x, wR(rows), ok);
        end
    end
end

% Output: the group variables from each group's first row, then the
% statistics
keep = (1:r)';
A = [T(gRow(keep), groupVars), table(sgOut(keep), varOut(keep), nSystems(keep), ...
    mU(keep), mN(keep), mR(keep), med(keep), mn(keep), mx(keep), shN(keep), shR(keep), ...
    VariableNames=["scaleGroup", "variable", "nSystems", "meanUnweighted", ...
    "meanNodeWeighted", "meanRidershipWeighted", "median", "min", "max", ...
    "maxNodeShare", "maxRidershipShare"])];
A.Properties.UserData = struct("source", "aggregateBySystem", "groupVars", groupVars, ...
    "vars", vars, "nodeWeightVar", nodeVar, "ridershipWeightVar", riderVar);
end


% =========================================================================
% LOCAL FUNCTIONS
% =========================================================================

function [m, share] = local_wmean(x, w, ok)
%LOCAL_WMEAN  Weighted mean of x over rows with finite x and finite
%   positive weight, and the largest weight's share of the total.
%   x and w are the values and weights of a scale group's systems, ok
%   marks the finite values; m and share are NaN if no such row has a
%   finite positive weight.
use = ok & isfinite(w) & w > 0;
if ~any(use)
    m = NaN;
    share = NaN;
    return
end
m = sum(w(use) .* x(use)) / sum(w(use));
share = max(w(use)) / sum(w(use));
end

function s = local_key(x)
%LOCAL_KEY  Exact text key of a grouping column (numbers at full precision).
%   x is a column of T; s holds one string per row, "<missing>" for a
%   missing value.
if isnumeric(x) || islogical(x)
    s = compose("%.17g", double(x));
else
    s = string(x);
end
s(ismissing(s)) = "<missing>";
end
