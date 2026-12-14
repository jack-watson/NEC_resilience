function Q = signRobustQuadrants(R, gravity)
%SIGNROBUSTQUADRANTS  Quadrant counts whose outcomes hold under every gravity model (D28 as amended).
%
%   Q = SIGNROBUSTQUADRANTS(R, gravity) classifies the corridor and local
%   differences of the baseline run R as quadrantCounts.m does at
%   epsilon = 0, except for the metrics that the gravity runs hold (all
%   six in the rev2 set since decision D78; RWBC alone before it, D43):
%   there a difference counts as a gain or a loss only if it has the same
%   sign in R and in every run of gravity, and otherwise as no change. This
%   is decision D28 as the author amended it on 9 Nov 2026 (tracker row
%   45): a difference that the demand model alone can reverse is no
%   evidence of a gain or a loss. A metric that the gravity runs do not
%   hold keeps its exact signs: it is untested, not robust, since the
%   accessibility scores of every metric are weighted by modeled trips. Q
%   has the form of the output of quadrantCounts.m.
%
% INPUT
%   R        the baseline run (loadRun.m), with R.scores and R.net.layers
%   gravity  the gravity runs: run folders or run ids as loadRun.m takes
%            them (string array), or run states (cell array or struct
%            array), each with R's measures and layers and the metrics of
%            the others. In the rev2 set, the 21 runs grav_power_* and
%            grav_exponential_* other than grav_power_1.50, which is the
%            baseline's own gravity model
%
% OUTPUT
%   Q  struct with the fields of quadrantCounts.m's output:
%     epsilon   [0 0], the exact signs the rule starts from
%     cases     the system-level table: the scores and differences as
%               computed; corridor, local and quadrant under the rule; and
%               robustG and robustS, false where a gravity run reverses (or
%               loses) the sign of dG or dS
%     counts    the counts under the rule, with notRobust, the cases of the
%               row that have an outcome the rule set to no change
%               (withinBand counts them with the exact zeros)
%   and
%     rule      "signRobust"
%     runs      the ids of the gravity runs, a string row ("unsaved" for a
%               run state without a manifest)
%     metrics   the metrics the rule applies to (necNames().metrics.name)
%
%   Errors: signRobustQuadrants:runs (no gravity run),
%   signRobustQuadrants:metrics (gravity runs with different metrics, or
%   none of R's), signRobustQuadrants:measures (a gravity run without one
%   of R's measures), signRobustQuadrants:layers (another number of
%   layers).
%
% EXAMPLE (tracker row 45)
%   th = compose("%.2f", 0.5:0.25:3);
%   ids = "rev2/" + ["grav_power_" + th, "grav_exponential_" + th];
%   ids = ids(ids ~= "rev2/grav_power_1.50");
%   Q = signRobustQuadrants(loadRun("rev2/baseline"), ids);
%   Q.counts(Q.counts.metric == "All" & Q.counts.scaleGroup == "All", :)
%
% See also QUADRANTCOUNTS, COMPARECONFIGURATIONS, MAKEANALYSISOUTPUTS.

arguments
    R (1,1) struct
    gravity
end
layers = R.net.layers;
K = height(layers);
measures = string(R.scores.measures);
nm = necNames();
namesR = local_metrics(R.scores, nm);
if isstring(gravity) || ischar(gravity)
    gravity = cellstr(string(gravity));
elseif isstruct(gravity)
    gravity = num2cell(gravity);
end
if isempty(gravity)
    error("signRobustQuadrants:runs", "No gravity run.");
end

% Where every gravity run keeps the sign of the baseline's difference, for
% the metrics of the gravity runs: K x 2 phases x metrics x 2 (dG, dS)
ids = strings(1, numel(gravity));
for g = 1:numel(gravity)
    Rg = gravity{g};
    if ~isstruct(Rg)
        Rg = loadRun(Rg);
    end
    ids(g) = local_id(Rg);
    namesG = local_metrics(Rg.scores, nm);
    if g == 1
        first = namesG;
        rule = namesG(ismember(namesG, namesR));
        if isempty(rule)
            error("signRobustQuadrants:metrics", "The gravity runs share no metric with the baseline.");
        end
        d0 = struct();
        keep = struct();
        for m = measures
            d0.(m) = local_d(R.scores.(m).FR, namesR, rule, K);
            keep.(m) = ~isnan(d0.(m));
        end
    elseif ~isequal(sort(namesG), sort(first))
        error("signRobustQuadrants:metrics", "Gravity run %s has the metrics %s, the first %s.", ...
            ids(g), strjoin(namesG, ", "), strjoin(first, ", "));
    end
    for m = measures
        if ~isfield(Rg.scores, m) || ~ismember(m, string(Rg.scores.measures))
            error("signRobustQuadrants:measures", "Gravity run %s has no scores of %s.", ids(g), m);
        end
        FR = Rg.scores.(m).FR;
        if size(FR, 1) ~= K
            error("signRobustQuadrants:layers", "Gravity run %s: %d layers, the baseline %d.", ids(g), size(FR, 1), K);
        end
        keep.(m) = keep.(m) & sign(local_d(FR, namesG, rule, K)) == sign(d0.(m));
    end
end

% The rule as a difference of zero: the baseline's scores with G_C = G_I (or
% S_C = S_I) wherever a sign does not hold, classified at epsilon = 0
sc = R.scores;
for m = measures
    FR = sc.(m).FR;
    for h = 1:numel(rule)
        j = find(namesR == rule(h), 1);
        for p = 1:2
            off = ~keep.(m)(:, p, h, 1);
            FR(off, 1, j, p) = FR(off, 2, j, p);
            off = ~keep.(m)(:, p, h, 2);
            FR(off, 3, j, p) = FR(off, 4, j, p);
        end
    end
    sc.(m).FR = FR;
end
Q0 = quadrantCounts(R.scores, layers, 0);
Qr = quadrantCounts(sc, layers, 0);
cases = Qr.cases;
for v = ["G_I", "G_C", "dG", "relG", "S_I", "S_C", "dS", "relS"]
    cases.(v) = Q0.cases.(v);              % the scores as computed
end

% Which cases the gravity runs leave robust
abbrev = arrayfun(@(x) nm.metrics.abbrev(nm.metrics.name == x), rule);
phases = ["recovery", "failure"];
[robustG, robustS] = deal(true(height(cases), 1));
for r = find(ismember(cases.metric, abbrev)).'
    k = find(layers.name == cases.system(r), 1);
    p = find(phases == cases.phase(r), 1);
    h = find(abbrev == cases.metric(r), 1);
    robustG(r) = keep.(cases.measure(r))(k, p, h, 1);
    robustS(r) = keep.(cases.measure(r))(k, p, h, 2);
end
cases.robustG = robustG;
cases.robustS = robustS;

% The counts under the rule, with the cases the rule changed
counts = Qr.counts;
changed = Q0.cases.corridor ~= cases.corridor | Q0.cases.local ~= cases.local;
notRobust = zeros(height(counts), 1);
for i = 1:height(counts)
    use = cases.measure == counts.measure(i) & cases.phase == counts.phase(i);
    if counts.metric(i) ~= "All"
        use = use & cases.metric == counts.metric(i);
    end
    if counts.scaleGroup(i) ~= "All"
        use = use & cases.scale == counts.scaleGroup(i);
    end
    notRobust(i) = nnz(use & changed);
end
counts.notRobust = notRobust;
Q = struct("epsilon", [0 0], "cases", cases, "counts", counts, "rule", "signRobust", ...
    "runs", ids, "metrics", rule);
end


function names = local_metrics(scores, nm)
%LOCAL_METRICS  The metrics of an FR's third dimension, in its order.
if isfield(scores, "metrics")
    names = string(scores.metrics);
    names = names(:).';
else
    names = nm.metrics.name.';
end
end

function d = local_d(FR, names, rule, K)
%LOCAL_D  dG and dS of the metrics in rule: K x 2 phases x metrics x 2.
d = nan(K, 2, numel(rule), 2);
for h = 1:numel(rule)
    j = find(names == rule(h), 1);
    d(:, :, h, 1) = reshape(FR(:, 1, j, :) - FR(:, 2, j, :), K, 2);
    d(:, :, h, 2) = reshape(FR(:, 3, j, :) - FR(:, 4, j, :), K, 2);
end
end

function id = local_id(R)
%LOCAL_ID  The run id of a run state, "unsaved" without a manifest.
id = "unsaved";
if isfield(R, "manifest") && isfield(R.manifest, "runId")
    id = string(R.manifest.runId);
end
end
