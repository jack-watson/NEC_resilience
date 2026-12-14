function runs = runSet(items, opts)
%RUNSET  Saved runs of several configurations, labelled, with their baseline.
%
%   runs = RUNSET(items) loads each run in items and returns a struct array
%   with one element per run, sorted by gravity model, removal mode,
%   ridership rule and tau. items is a string array, character vector or
%   cell array of run folders or run ids, as loadRun.m takes them; a cell
%   array may also hold run states R already in memory, and a struct array
%   is taken as run states. Each element holds
%     R             the run state (with R.manifest when read from disk)
%     id            run id (R.manifest.runId; "unsaved" otherwise)
%     tau           transfer penalty, R.cfg.tau (cost units, ledger D4)
%     ridership     R.cfg.ridership.connected: "sum" or "largest" (D17)
%     removal       R.cfg.removal: "station" or "layer" (comment 4)
%     gravity       "<form> <alpha>" of R.cfg.gravity
%     domirank      R.cfg.domirank.adjacency: "binary" or "weighted" (D22);
%                   "" for a run saved before tracker row 31
%     metrics       the metrics the run has, a string row in the order of
%                   necNames().metrics: R.metrics.names, else the experiment
%                   runner's metric subset (R.experiment.metrics), else all
%                   six; fewer than six for a run of some metrics only
%                   (D43)
%     permutations  R.cfg.ranking.permutations
%     label         short description, e.g. "tau 2", "tau 0, complete
%                   overlap", "tau 2, layer only" (necNames().ridership and
%                   .removal), with the gravity model when the set varies
%                   it, "weighted DomiRank" (or "binary") when the DomiRank
%                   adjacency is not the preset's, and "RWBC only" (the
%                   necNames abbreviations) when the run has fewer metrics
%                   than the set
%     isBaseline    true for the baseline run (exactly one)
%     comparable    true for the baseline and the runs that differ from it
%                   only in tau, ridership rule and removal mode: the same
%                   gravity model, the preset's DomiRank adjacency and every
%                   metric of the set (tracker row 40); the comment 3-4
%                   items compare only these (makeConfigurationOutputs.m)
%   The baseline is the run with tau 0, summed ridership, whole-station
%   removal, the gravity model of both presets (form "power", alpha 1.5),
%   the preset's DomiRank adjacency and every metric that a run of the set
%   has; the other gravity settings are not compared. The last two
%   conditions (tracker row 40, D50) tell the baseline from the
%   weighted-DomiRank run and from an RWBC-only gravity run of alpha 1.5,
%   which share its other settings. Since D78 the gravity run of alpha 1.5
%   of the rev2 set has all six metrics and repeats every setting of the
%   baseline: where several runs satisfy the rule and exactly one of them
%   has the run id "baseline", the experiment table's baseline row, that
%   run is the baseline.
%
%   runs = RUNSET(items, Baseline=b) names the baseline instead, by index
%   into items or by run id.
%   runs = RUNSET(___, Keep=fields) keeps only these top-level fields of
%   each R (default: all), to save memory when many runs are read; cfg and
%   manifest are always kept.
%
%   All runs must share the graph file and the preset; their
%   configurations may differ in tau, ridership rule, removal mode and
%   gravity model. The set feeds compareConfigurations.m, the comment 3-4
%   display items (tableSensitivity.m, figureTransferRemoval.m) and the
%   inspection figures (tracker row 34).
%
%   Errors: runSet:empty (no runs), runSet:mixed (different graph files or
%   presets), runSet:baseline (no single baseline run; the message names
%   the candidates, and Baseline= picks one).
%
% See also LOADRUN, COMPARECONFIGURATIONS, MAKECONFIGURATIONOUTPUTS.

arguments
    items
    opts.Baseline = []
    opts.Keep (1,:) string = strings(1, 0)
end

% Items as a cell array, one run each
if isstruct(items)
    items = num2cell(items);
elseif isstring(items) || ischar(items)
    items = cellstr(string(items));
end
n = numel(items);
if n == 0
    error("runSet:empty", "No runs given.");
end
% Each run, read from disk or given, trimmed to Keep, with its settings
nm = necNames();
allMetrics = nm.metrics.name.';
runs = struct("R", {}, "id", {}, "tau", {}, "ridership", {}, "removal", {}, ...
    "gravity", {}, "domirank", {}, "metrics", {}, "permutations", {}, "label", "", "isBaseline", {}, ...
    "comparable", {});
for i = 1:n
    it = items{i};
    if isstruct(it)
        R = it;
    else
        [R, m] = loadRun(string(it));
        R.manifest = m;
    end
    % The metrics the run has, read before Keep may drop R.metrics
    metrics = local_metrics(R, allMetrics);
    if ~isempty(opts.Keep)
        drop = setdiff(string(fieldnames(R)).', [opts.Keep, "cfg", "manifest"]);
        R = rmfield(R, cellstr(drop));
    end
    id = "unsaved";
    if isfield(R, "manifest") && isfield(R.manifest, "runId")
        id = string(R.manifest.runId);
    end
    c = R.cfg;
    runs(i).R = R;
    runs(i).id = id;
    runs(i).tau = double(c.tau);
    runs(i).ridership = string(c.ridership.connected);
    runs(i).removal = string(c.removal);
    runs(i).gravity = sprintf("%s %g", c.gravity.form, c.gravity.alpha);
    runs(i).domirank = "";
    if isfield(c, "domirank") && isfield(c.domirank, "adjacency")
        runs(i).domirank = string(c.domirank.adjacency);
    end
    runs(i).metrics = metrics;
    runs(i).permutations = double(c.ranking.permutations);
end

% Consistency of the set
graphs = arrayfun(@(r) string(r.R.cfg.graphFile), runs);
presets = arrayfun(@(r) string(r.R.cfg.preset), runs);
if numel(unique(graphs)) > 1 || numel(unique(presets)) > 1
    error("runSet:mixed", "The runs use different graph files or presets: %s; %s.", ...
        strjoin(unique(graphs), ", "), strjoin(unique(presets), ", "));
end

% The preset's DomiRank adjacency (a run without one counts as the
% preset's) and the metrics of the set (D50)
pre = necConfig(presets(1));
ownAdjacency = arrayfun(@(r) r.domirank == "" || r.domirank == string(pre.domirank.adjacency), runs);
setMetrics = allMetrics(ismember(allMetrics, [runs.metrics]));
allOfSet = arrayfun(@(r) all(ismember(setMetrics, r.metrics)), runs);

% Labels
varyGravity = numel(unique([runs.gravity])) > 1;
for i = 1:n
    lab = sprintf("tau %g", runs(i).tau);
    if runs(i).ridership ~= "sum"
        lab = lab + ", " + lower(nm.ridership.label(nm.ridership.name == runs(i).ridership));
    end
    if runs(i).removal ~= "station"
        lab = lab + ", " + lower(nm.removal.label(nm.removal.name == runs(i).removal));
    end
    if varyGravity
        lab = lab + ", " + runs(i).gravity;
    end
    if ~ownAdjacency(i)
        lab = lab + ", " + runs(i).domirank + " DomiRank";
    end
    if ~allOfSet(i)
        lab = lab + ", " + strjoin(nm.metrics.abbrev(ismember(nm.metrics.name, runs(i).metrics)).', " and ") + " only";
    end
    runs(i).label = lab;
end

% Baseline
if isempty(opts.Baseline)
    base = find([runs.tau] == 0 & [runs.ridership] == "sum" & [runs.removal] == "station" ...
        & [runs.gravity] == "power 1.5" & ownAdjacency & allOfSet);
    % Several runs can satisfy the rule: the rev2 set's gravity run of
    % alpha 1.5 repeats the baseline's settings (D78). The run that the
    % experiment table names "baseline" is then the baseline
    if numel(base) > 1 && nnz([runs(base).id] == "baseline") == 1
        base = base([runs(base).id] == "baseline");
    end
elseif isnumeric(opts.Baseline)
    base = opts.Baseline;
else
    base = find([runs.id] == string(opts.Baseline));
end
if numel(base) ~= 1
    cand = "";
    if numel(base) > 1
        cand = " (" + strjoin([runs(base).id], ", ") + ")";
    end
    error("runSet:baseline", "Expected one baseline run (tau 0, summed ridership, whole-station removal, power 1.5, the preset's DomiRank adjacency, every metric of the set); found %d%s. Name it with Baseline=.", numel(base), cand);
end
for i = 1:n
    runs(i).isBaseline = i == base;
end
% Runs comparable with the baseline: they differ from it only in tau,
% ridership rule and removal mode (tracker row 40)
for i = 1:n
    runs(i).comparable = runs(i).gravity == runs(base).gravity && ownAdjacency(i) && allOfSet(i);
end

% Order: gravity, removal (station first), ridership (sum first), tau, then
% the preset's DomiRank adjacency and the set's metrics first
key = table([runs.gravity].', double([runs.removal].' ~= "station"), ...
    double([runs.ridership].' ~= "sum"), [runs.tau].', double(~ownAdjacency(:)), double(~allOfSet(:)), ...
    VariableNames=["g", "rm", "rd", "tau", "dk", "sub"]);
[~, o] = sortrows(key);
runs = runs(o);
end


function m = local_metrics(R, allMetrics)
%LOCAL_METRICS  The metrics a run has, as a string row in necNames order.
%   m = LOCAL_METRICS(R, allMetrics) reads R.metrics.names (stationMetrics.m),
%   else the experiment runner's metrics column R.experiment.metrics ("all"
%   or names separated by semicolons or spaces), else takes allMetrics, the
%   six names of necNames().metrics.
if isfield(R, "metrics") && isfield(R.metrics, "names")
    have = string(R.metrics.names);
elseif isfield(R, "experiment") && isfield(R.experiment, "metrics")
    have = split(strtrim(string(R.experiment.metrics)), [";", " "]).';
    have = have(have ~= "");
    if isempty(have) || isequal(have, "all")
        have = allMetrics;
    end
else
    have = allMetrics;
end
m = allMetrics(ismember(allMetrics, have));
end
