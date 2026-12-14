function [curves, byOrder] = runStressTests(R, cfg, opts)
%RUNSTRESSTESTS  Sequential failure and recovery of every layer, by metric and lens.
%
%   curves = RUNSTRESSTESTS(R, cfg) is the stress-test step of the pipeline
%   (NEC_main.m Section 6; bosWashMain.m Section 7). For every layer k and
%   every station metric (all six, or those named by the option Metrics),
%   the stations of S{k} are removed one by one in the order of the
%   connected lens and, separately, in the order of the isolated lens
%   (R.orders, rankStations.m), then restored in the same order. After each
%   removal and each restoration the performance measures cfg.performance
%   (performanceMeasures.m) are evaluated on the corridor, the station
%   graph G or the platform-expanded graph (R.rep), and on the layer
%   subgraph S{k}. Each curve is divided by its value at the intact state,
%   so the giant component is counted relative to the largest component of
%   the intact graph (cfg.gccDenominator = "intact", D33). In both graph
%   files (necConfig.m) the layers of MBTA Commuter Rail, NJ Transit and
%   Amtrak are split at baseline, so for them that component is smaller
%   than the layer.
%
%   Every station of the layer is removed. Rev1 could limit the sequences
%   to the top-k stations (tKallTF = false, run C of tracker row 16); no
%   published result used those sequences, and tracker row 21 drops them.
%
%   Removal modes (cfg.removal):
%     "station"  whole-station removal, as Rev1: a station of the layer fails
%                for every system that serves it.
%     "layer"    layer-only removal (comment 4; tracker row 25):
%                on the corridor, only the layer's own platform of the
%                station fails, so the layer neither stops there nor runs
%                through, while the other systems keep the station, their
%                transfers and its links to other station nodes
%                (pegStressLayers.m). It needs the platform-expanded graph.
%   The layer's own scope S{k} holds only layer k, so there the two modes
%   remove the same station and give the same curves. The station orders
%   are those of R.orders in both modes.
%
%   Three engines evaluate the graph states:
%     Rev1's engine  seqFailRecovNEC.m and removeAndRestore.m on G,
%                    serially in the calling MATLAB session. Under Engine
%                    "auto" it runs when the representation is G, every
%                    lens has one distinct order (always under
%                    ranking.ties = "index"), cfg.parallel is false and
%                    accessibility is not among the measures, so that the
%                    rev1 preset reproduces the curves of runs A
%                    (efficiency) and B (giant component) bit for bit
%                    (decision D32, tier 1): MATLAB's sums are
%                    multithreaded, and the workers of a parallel pool run
%                    with one computational thread.
%     State engine   G in every other case: a lens with several distinct
%                    orders (random tie-breaking, D19), cfg.parallel or
%                    accessibility. Each state is the graph of the stations
%                    still present, built from G or S{k} in one rmnode
%                    call. After a removal it is the graph Rev1's engine
%                    builds, node for node; after a restoration it lists the
%                    same stations in their original order, where Rev1's
%                    engine appends them, so sums over it can differ in the
%                    last bits (tier 2).
%     PEG engine     the platform-expanded graph at the run's transfer
%                    penalty R.rep.tau (decision D30; tracker rows 24-25):
%                    on the corridor, stressTestPEG.m masks the platforms
%                    of the stations still out and evaluates the
%                    station-level measures (performanceMeasures(..., "PEG")):
%                    efficiency over station distances d_ij(tau), the
%                    minimum over platforms, with the fixed denominator
%                    N0*(N0-1); the stations in the largest component; and
%                    accessibility over d_ij(tau). S{k} is evaluated as by
%                    the state engine. Under whole-station removal at
%                    tau = 0 the PEG engine gives the state engine's curves.
%   The state and PEG engines share one task loop (local_taskEngine). Its
%   tasks, one per distinct order, run on the workers of a parallel pool
%   when Workers > 0 (the default under cfg.parallel): the current pool, or
%   one that gcp starts as parfor would; in this session otherwise. All
%   measures are evaluated on the same graph states in one pass.
%
%   Demand-weighted accessibility (cfg.performance "accessibility";
%   comment 6; tracker row 28) runs on the state and PEG
%   engines; on G it selects the state engine, and Rev1's engine refuses it.
%   On the corridor it weighs the run's raw corridor trips R.od.corridor.T
%   by 1/d_ij at every state and splits them by user group for layer k:
%   both ends at stations of S{k} (own), one end (cross), neither (other).
%   The corridor curve is the total divided by its intact value A_G(0); the
%   three group curves are divided by the same A_G(0), so that at every
%   state they add up to the corridor curve. On S{k} it weighs layer k's
%   own trips R.od.layer(k).T: the plan's secondary check, the closest
%   analogue of the local scope, divided by its own intact value.
%
%   With random tie-breaking (D19, rankStations.m) each lens of a layer
%   and metric has up to P = cfg.ranking.permutations orders, each kept
%   once with the permutations that drew it. All of them run through the
%   same tied blocks, so two orders remove the same set of stations
%   whenever the count removed (or restored) ends a block, and their states
%   differ only strictly inside blocks. The first distinct order is
%   evaluated at every state; each further order only at the states inside
%   tied blocks, the others being the first order's. curves then holds the
%   mean curve over the P permutations, and byOrder the curves of every
%   distinct order, from which resilienceScores.m computes the mean and the
%   spread of the scores over the permutations.
%
%   Task store (the experiment runner, tracker row 35). On the state and
%   PEG engines every task, one distinct order of a layer at its requested
%   states, has a key: the SHA-256 of the layer index, the number of
%   stations, the order and the states. With TaskStore the outputs of each
%   finished batch of tasks are written to that folder, so an interrupted
%   run resumes where it stopped; a later run with more permutations finds
%   there the tasks of the permutations it shares (rankStations.m draws the
%   first P orders of any larger run), so raising P computes only the new
%   orders; and a run whose tasks are those of another configuration (the
%   weighted-DomiRank run's five other metrics, the baseline's) finds them
%   in ReuseStores. A store holds a context (context.json): the graph
%   file's SHA-256 (for a graph built in memory, that of its node names,
%   edges and weights), the representation, tau, the engine, the edge
%   weights, the removal mode, the measures, the giant-component rule, the
%   ridership and gravity settings, the pool setting and the SHA-256 of the
%   code in stress/, network/ and demand/ and of networkEfficiency.m. Any
%   edit of those files, comments included, gives a new context. Tasks are
%   taken only from a store of the same context: TaskStore is an error
%   otherwise, and a reuse store is skipped. Taken tasks are the stored
%   values, bit for bit, so the curves equal those of an uninterrupted run
%   with the same batches; Rev1's engine uses no store.
%
%   [curves, byOrder] = RUNSTRESSTESTS(R, cfg, Name=Value) sets options:
%     Verbose  [true] print progress
%     Engine   ["auto"] "rev1" or "states" to force an engine on G (tests);
%              "peg" is the only engine on the platform-expanded graph.
%              Rev1's engine ignores Workers and the task-store options.
%     Workers  [Inf with cfg.parallel, else 0] workers of the state and PEG
%              engines; 0 runs them serially in the calling session
%     Metrics  [the six metrics] names of the metrics to run; curves then
%              holds only these, in the order of necNames().metrics (to
%              rerun the metrics a setting changes). An unknown name is an
%              error.
%     TaskStore    [""] folder of this run's task store (created if absent)
%     ReuseStores  [none] folders of other runs' stores to take tasks from
%     StopAfterBatches  [Inf] stop with the error runStressTests:stopped
%              after this many batches, each written to TaskStore when it
%              is set; no error if the last batch comes first (tests of
%              resumption)
%
% INPUT
%   R     run state with R.net (loadNetwork), R.rep (buildRepresentation)
%         and R.orders (rankStations); R.od (tripDemand) for accessibility
%   cfg   configuration (necConfig): performance, removal, gccDenominator
%         and parallel; with a task store also edgeWeights, ridership and
%         gravity, which enter its context. The representation is taken
%         from R.rep.kind.
%
% OUTPUT
%   curves, the stress-test part of the run state R:
%     measures      1-by-M measure names (cfg.performance)
%     labels        1-by-M display labels ("Efficiency", "GCC",
%                   "Accessibility")
%     metrics       1-by-J metric names (all six, or those of Metrics), in
%                   the order of necNames().metrics
%     <measure>     struct with one field per metric, each a K-by-2 cell
%                   laid out as Rev1's E_arr_<short> (bosWashMain.m Section 7):
%                     {k,1}  2-by-(2n+1) corridor curves R(G): the connected
%                            order in row 1, the isolated order in row 2
%                     {k,2}  2-by-(2n+1) layer curves R(S{k}), rows as above
%                   where n is the number of stations of S{k}. Each row is
%                   divided by its value at the intact state; column n+1 is
%                   the state after the last removal (t_{f-r}), column 2n+1
%                   the restored network. Under D19, the mean over the P
%                   permutations.
%     accessibilityGroups  with accessibility only: groups, the names
%                   ["own" "cross" "other"]; own, cross and other, each a
%                   struct with one field per metric, a K-by-2 cell laid out
%                   as the curves ({k,1} the corridor, rows connected and
%                   isolated order; {k,2} empty, since a layer has one
%                   group), divided by A_G(0); baseline, A_G(0) in trips
%                   times inverse cost; under D19 the mean over the
%                   permutations, as for the curves
%     permutations  P (1 under ranking.ties = "index")
%     engine        "rev1", "states" or "peg"
%     representation  R.rep.kind, "G" or "PEG"
%     tau           transfer penalty of the corridor, R.rep.tau
%     removal       removal mode, cfg.removal
%     seconds       K-by-1 run time of each layer (the sum of its tasks on
%                   the state and PEG engines; a task taken from a store
%                   counts with the time it took when it was computed)
%     tasks         on the state and PEG engines: nTasks, nTaken (from the
%                   stores), states (all tasks), statesComputed,
%                   wallSeconds (this call's task loop) and taskSeconds
%                   (the computed tasks), workers (those the batches were
%                   sized for; 1 in this session)
%   byOrder  [] when P = 1 and on Rev1's engine. Otherwise one field per
%            measure, each with one field per metric, a K-by-2 cell
%            (connected, isolated lens) of structs:
%              G     u-by-(2n+1) corridor curves, one row per distinct order
%              S     u-by-(2n+1) layer curves
%              draw  P-by-1 row of G and S that each permutation drew
%              own, cross, other   (accessibility) u-by-(2n+1) group curves
%
% ERRORS  runStressTests:<id>, for settings this step cannot run:
%   representation (R.rep.kind other than "G" or "PEG"), removal (an
%   unknown mode, or "layer" on G), gccDenominator (other than "intact"),
%   trips (accessibility without R.od), metric (an unknown Metrics name)
%   and engine (an engine that cannot run the settings); and stopped
%   (StopAfterBatches), storeContext (a TaskStore of another context) and
%   storeFile (a batch file that exists already).
%
% See also SEQFAILRECOVNEC, STRESSTESTPEG, PEGSTRESSLAYERS, PERFORMANCEMEASURES,
%          RESILIENCESCORES, RANKSTATIONS.

arguments
    R (1,1) struct
    cfg (1,1) struct
    opts.Verbose (1,1) logical = true
    opts.Engine (1,1) string {mustBeMember(opts.Engine, ["auto", "rev1", "states", "peg"])} = "auto"
    opts.Workers (1,1) double = NaN
    opts.Metrics (1,:) string = strings(1, 0)
    opts.TaskStore (1,1) string = ""
    opts.ReuseStores (1,:) string = strings(1, 0)
    opts.StopAfterBatches (1,1) double = Inf
end

% Settings this step can run: the representation, the removal mode and the
% giant-component rule (D33)
if ~ismember(R.rep.kind, ["G", "PEG"])
    error("runStressTests:representation", "Unknown representation ""%s"".", R.rep.kind);
end
switch cfg.removal
    case "station"
    case "layer"
        if R.rep.kind ~= "PEG"
            error("runStressTests:removal", ...
                "Layer-only removal (comment 4) needs the platform-expanded graph (cfg.representation = ""PEG"").");
        end
    otherwise
        error("runStressTests:removal", ...
            "Unknown removal mode ""%s""; use ""station"" or ""layer"".", cfg.removal);
end
if cfg.gccDenominator ~= "intact"
    error("runStressTests:gccDenominator", ...
        "Giant-component denominator ""%s"": only ""intact"" is built (audit item 18, D33).", ...
        cfg.gccDenominator);
end

% The measures (performanceMeasures.m); accessibility weighs the run's
% trips, R.od
measures = string(cfg.performance);
[funs, labels, needsG] = performanceMeasures(measures);
access = any(measures == "accessibility");
if access && ~(isfield(R, "od") && isfield(R.od, "corridor") && isfield(R.od, "layer"))
    error("runStressTests:trips", ...
        "Accessibility weighs the run's trips: R needs R.od from tripDemand.m.");
end
% The metrics: all six, or those of the option Metrics, in the order of
% necNames().metrics
metrics = necNames().metrics.name.';
if ~isempty(opts.Metrics)
    bad = setdiff(opts.Metrics, metrics);
    if ~isempty(bad)
        error("runStressTests:metric", "Unknown metric(s): %s.", strjoin(bad, ", "));
    end
    metrics = metrics(ismember(metrics, opts.Metrics));
end
% The corridor graph G and the K layer subgraphs S{k}
G = R.net.G;
S = R.net.S;
K = numel(S);

% Options of the functions on G and S{k} (Rev1's resOpts, which the state
% engine also hands them): efficiency not weighted by trips (the weighted
% branch of seqFailRecovNEC.m is not used), and every measure in one pass
resOpts = struct("weightByRshpTF", false);
resOpts.sysPerformanceFun = funs;

% The distinct orders of every layer, metric and lens (rankStations.m)
lenses = ["connected", "isolated"];
sets = cell(K, numel(metrics), 2);
for k = 1:K
    for j = 1:numel(metrics)
        for c = 1:2
            sets{k, j, c} = local_orderSet(R.orders.(metrics(j)), lenses(c), k, numnodes(S{k}));
        end
    end
end
% P, the number of permutations (1 under ranking.ties = "index"); multi,
% whether a lens has more than one distinct order
P = max(cellfun(@(x) numel(x.draw), sets), [], "all");
multi = any(cellfun(@(x) size(x.U, 2) > 1, sets), "all");

% The engine: the PEG engine on the PEG; on G under "auto", Rev1's engine
% unless several orders, cfg.parallel or accessibility need the state engine
engine = opts.Engine;
if R.rep.kind == "PEG"
    if ~ismember(engine, ["auto", "peg"])
        error("runStressTests:engine", ...
            "On the platform-expanded graph the stress tests run on the PEG engine; Engine ""%s"" runs on G.", engine);
    end
    engine = "peg";
elseif engine == "peg"
    error("runStressTests:engine", "The PEG engine needs the platform-expanded graph.");
elseif engine == "auto"
    if multi || cfg.parallel || access
        engine = "states";
    else
        engine = "rev1";
    end
end
if engine == "rev1" && multi
    error("runStressTests:engine", ...
        "Rev1's engine runs one order per lens; random tie-breaking (D19) needs the state engine.");
end
if engine == "rev1" && access
    error("runStressTests:engine", ...
        "Rev1's engine evaluates efficiency and gcc only; accessibility (tracker row 28) needs the state or PEG engine.");
end
% Workers of the state and PEG engines (NaN, the default: by cfg.parallel)
workers = opts.Workers;
if isnan(workers)
    if cfg.parallel
        workers = Inf;                % every worker of the pool
    else
        workers = 0;                  % in this session
    end
end

% The curves: per measure and metric a K-by-2 cell ({k,1} the corridor,
% {k,2} the layer), and for accessibility the corridor's user groups
curves = struct("measures", measures, "labels", labels, "metrics", metrics);
for m = measures
    curves.(m) = struct();
    for name = metrics
        curves.(m).(name) = cell(K, 2);
    end
end
if access
    groups = ["own", "cross", "other"];
    curves.accessibilityGroups = struct("groups", groups, "baseline", NaN);
    for g = groups
        for name = metrics
            curves.accessibilityGroups.(g).(name) = cell(K, 2);
        end
    end
end

switch engine
    case "rev1"
        % Rev1's engine: seqFailRecovNEC.m for each layer and metric, both
        % lenses in one call, serially; row f of its outputs is measure f
        byOrder = [];
        seconds = zeros(K, 1);
        for k = 1:K
            t = tic;
            stationNames = S{k}.Nodes.Name;
            for j = 1:numel(metrics)
                name = metrics(j);
                con = stationNames(sets{k, j, 1}.U);   % removal order, connected lens
                iso = stationNames(sets{k, j, 2}.U);   % removal order, isolated lens
                [gC, gI, sC, sI] = seqFailRecovNEC(G, S{k}, iso, con, resOpts);
                for f = 1:numel(measures)
                    curves.(measures(f)).(name){k, 1} = [gC(f, :); gI(f, :)];
                    curves.(measures(f)).(name){k, 2} = [sC(f, :); sI(f, :)];
                end
            end
            seconds(k) = toc(t);
            if opts.Verbose
                fprintf("[runStressTests] %s  layer %2d of %d (%d stations): %.1f s\n", ...
                    string(datetime("now", "Format", "HH:mm:ss")), k, K, numnodes(S{k}), seconds(k));
            end
        end
    case {"states", "peg"}
        % What each task needs: the layers and their measures, and on the
        % corridor either G or the PEG's layer contexts and measures; for
        % accessibility the corridor trips, the layers' stations and each
        % layer's own trips.
        ctx = struct("kind", R.rep.kind, "S", {S}, "funs", {funs}, "resOpts", resOpts, ...
            "needs", needsG, "trips", needsG.trips);
        if needsG.trips
            ctx.T = R.od.corridor.T;
            ctx.member = false(numnodes(G), K);      % stations of each layer
            for k = 1:K
                ctx.member(R.net.stationIdx{k}, k) = true;
            end
            ctx.layerT = arrayfun(@(x) x.T, R.od.layer(:), "UniformOutput", false);
        end
        if engine == "peg"
            [ctx.funsPEG, ~, ctx.needsPEG] = performanceMeasures(measures, "PEG");
            ctx.L = pegStressLayers(R.rep, R.net, cfg.removal);
        else
            ctx.G = G;
            ctx.gIdx = cellfun(@(s) findnode(G, s.Nodes.Name), S, "UniformOutput", false);
        end
        % Task stores (tracker row 35); the context, which hashes the graph
        % file and the code, is built only when a store is named
        store = struct("folder", opts.TaskStore, "reuse", opts.ReuseStores, ...
            "stopAfter", opts.StopAfterBatches, "context", "");
        if strlength(store.folder) > 0 || ~isempty(store.reuse)
            store.context = string(jsonencode(local_context(R, cfg, engine)));
        end
        [curves, byOrder, seconds, tasks] = local_taskEngine(curves, sets, ctx, metrics, ...
            measures, workers, P, opts.Verbose, store);
        curves.tasks = tasks;
end
% What the curves were computed with
curves.permutations = P;
curves.engine = engine;
curves.representation = R.rep.kind;
curves.tau = 0;                       % G has no transfers to penalize
if isfield(R.rep, "tau")
    curves.tau = R.rep.tau;
end
curves.removal = cfg.removal;
curves.seconds = seconds;
end


function st = local_orderSet(o, lens, k, n)
%LOCAL_ORDERSET  The distinct orders of one lens and layer, the column each
%   permutation drew, and the tied blocks (rankStations.m); one order and
%   untied stations for an orders struct without these fields.
%   o is R.orders.(metric), lens "connected" or "isolated", k the layer
%   and n its number of stations; st.U is n-by-u (double), st.draw P-by-1
%   and st.blocks 1-by-b.
st.U = double(o.(lens){k});
if isfield(o, lens + "Draw")
    st.draw = o.(lens + "Draw"){k}(:);
else
    st.draw = ones(size(st.U, 2), 1);
end
if isfield(o, lens + "Blocks")
    st.blocks = o.(lens + "Blocks"){k};
else
    st.blocks = ones(1, n);
end
end


function inner = local_innerStates(blocks, n)
%LOCAL_INNERSTATES  States (1-by-(2n+1)) whose set of removed stations lies
%   strictly inside a tied block: after t removals (state t+1) when t ends
%   no block, and after r restorations (state n+1+r) when r ends no block.
%   At every other state, orders that differ only within blocks have
%   removed the same stations. blocks holds the sizes of the tied blocks
%   along the order (they sum to n); inner is a 1-by-(2n+1) logical.
b = [0, cumsum(blocks)];
atB = false(1, n + 1);
atB(b + 1) = true;                 % t = 0..n stations removed at a block end
inner = [~atB, ~atB(2:end)];
end


function [curves, byOrder, seconds, info] = local_taskEngine(curves, sets, ctx, ...
    metrics, measures, workers, P, verbose, store)
%LOCAL_TASKENGINE  The curves of every distinct order, one task each, on
%   the workers of a parallel pool (workers > 0) or in this session; the
%   state engine (ctx.kind = "G") or the PEG engine (ctx.kind = "PEG").
%   Tasks found in the task stores (store.folder, store.reuse) are taken
%   from there; each batch of computed tasks is written to store.folder.
%   curves is runStressTests's struct, filled in here; sets{k,j,c} the
%   orders of layer k, metric j and lens c (local_orderSet); ctx what every
%   task needs (local_task); workers the parfor limit (0: this session); P
%   the number of permutations; store the task stores (folder, reuse,
%   stopAfter, context). seconds is K-by-1, the task time of each layer,
%   and info is curves.tasks.
K = numel(ctx.S);
nM = numel(metrics);
% Rows of each measure in the values of a state: one, or four for
% accessibility (the total, then the own, cross and other groups)
width = ctx.needs.width;
last = cumsum(width);
firstRow = last - width + 1;
den = (1:last(end)).';             % row whose intact value divides each row
for f = find(width > 1)
    den(firstRow(f) + 1:last(f)) = firstRow(f);   % the groups: by the intact total A_G(0)
end

% Tasks: every distinct order of every layer, metric and lens, with its
% layer tk, order tOrder, requested states tStates (all of them for a
% lens's first order, those inside tied blocks for the others) and cost
% tCost, the number of those states; first(k,j,c) is the task of the
% lens's first order
nT = sum(cellfun(@(x) size(x.U, 2), sets), "all");
[tk, tCost] = deal(zeros(nT, 1));
[tOrder, tStates] = deal(cell(nT, 1));
first = zeros(K, nM, 2);
t = 0;
for k = 1:K
    n = numnodes(ctx.S{k});
    for j = 1:nM
        for c = 1:2
            st = sets{k, j, c};
            inner = local_innerStates(st.blocks, n);
            first(k, j, c) = t + 1;
            for u = 1:size(st.U, 2)
                t = t + 1;
                tk(t) = k;
                tOrder{t} = st.U(:, u);
                if u == 1
                    tStates{t} = true(1, 2 * n + 1);
                else
                    tStates{t} = inner;
                end
                tCost(t) = nnz(tStates{t});
            end
        end
    end
end

% Tasks already computed: this run's store (an interrupted run, or one with
% fewer permutations) and the stores of runs with the same context
[outG, outS] = deal(cell(nT, 1));
sec = zeros(nT, 1);
taken = false(nT, 1);
keys = strings(nT, 1);
useStore = strlength(store.folder) > 0 || ~isempty(store.reuse);
if useStore
    md = java.security.MessageDigest.getInstance("SHA-256");
    for t = 1:nT
        keys(t) = local_taskKey(md, tk(t), tOrder{t}, tStates{t});
    end
    folders = store.reuse;
    if strlength(store.folder) > 0
        local_openStore(store.folder, store.context);   % an error for another context
        folders = [store.folder, folders];
    end
    for f = folders
        [sk, sG, sS, ss] = local_readStore(f, store.context, verbose);
        if isempty(sk)
            continue
        end
        [tf, loc] = ismember(keys, sk);
        tf = tf & ~taken;
        outG(tf) = sG(loc(tf));
        outS(tf) = sS(loc(tf));
        sec(tf) = ss(loc(tf));
        taken = taken | tf;
    end
    if verbose && any(taken)
        fprintf("[runStressTests] %s  %d of %d tasks (%d of %d states) taken from task stores\n", ...
            string(datetime("now", "Format", "HH:mm:ss")), nnz(taken), nT, ...
            sum(tCost(taken)), sum(tCost));
    end
end

% Largest tasks first, dealt round-robin into batches for progress reports.
% Each batch holds at least four tasks per worker, so that the pool stays
% busy when there are few tasks (one order per lens: 180 for the NEC).
rest = find(~taken);
[~, ord] = sort(tCost(rest), "descend");
ord = rest(ord);
nW = 1;
if workers > 0
    try
        pool = gcp();                 % the current pool, or one started now, as parfor would
        if ~isempty(pool)             % empty when pools are not started automatically
            nW = max(1, min(workers, pool.NumWorkers));
        end
    catch
        % no Parallel Computing Toolbox: parfor runs in this session
    end
end
% Number of batches (at most 20; none when every task was taken) and the
% states still to compute
nRest = numel(ord);
nB = max(1, min(20, floor(nRest / (4 * nW))));
if nRest == 0
    nB = 0;
end
todo = sum(tCost(ord));
% Batch files of this call: the time to the millisecond and a random tag,
% so that two calls in the same second never write the same file name
stamp = string(datetime("now", "Format", "yyyyMMdd'T'HHmmssSSS")) + "_" + ...
    extractBefore(string(char(java.util.UUID.randomUUID().toString())), 9);
% Each batch: its tasks on the pool (parfor), then its outputs written to
% the task store; StopAfterBatches stops after batch b with an error
tAll = tic;
done = 0;
for b = 1:nB
    idx = ord(b:nB:end);
    kB = tk(idx);
    oB = tOrder(idx);
    sB = tStates(idx);
    [oG, oS] = deal(cell(numel(idx), 1));
    tsec = zeros(numel(idx), 1);
    parfor (i = 1:numel(idx), workers)
        t0 = tic;
        [oG{i}, oS{i}] = local_task(ctx, kB(i), oB{i}, sB{i});
        tsec(i) = toc(t0);
    end
    outG(idx) = oG;
    outS(idx) = oS;
    sec(idx) = tsec;
    done = done + sum(tCost(idx));
    if strlength(store.folder) > 0
        local_writeBatch(store.folder, sprintf("tasks_%s_b%02d.mat", stamp, b), ...
            keys(idx), oG, oS, tsec);
    end
    if verbose
        fprintf("[runStressTests] %s  batch %2d of %d: %d tasks; %.0f%% of %d states; %.1f min\n", ...
            string(datetime("now", "Format", "HH:mm:ss")), b, nB, numel(idx), ...
            100 * done / todo, todo, toc(tAll) / 60);
    end
    if b >= store.stopAfter && b < nB
        error("runStressTests:stopped", ...
            "Stopped after batch %d of %d (StopAfterBatches); the task store holds the finished batches.", b, nB);
    end
end
% What the task loop did (curves.tasks)
info = struct("nTasks", nT, "nTaken", nnz(taken), "states", sum(tCost), ...
    "statesComputed", todo, "wallSeconds", toc(tAll), "taskSeconds", sum(sec(~taken)), ...
    "workers", nW);

% Curves: each further order takes the first order's values at the states
% outside tied blocks; every curve is divided by its intact value; the mean
% weights each distinct order by the permutations that drew it.
byOrder = [];
if P > 1
    byOrder = struct();
end
seconds = zeros(K, 1);
for k = 1:K
    n = numnodes(ctx.S{k});
    for j = 1:nM
        name = metrics(j);
        for c = 1:2
            st = sets{k, j, c};
            u = size(st.U, 2);
            idx = first(k, j, c) - 1 + (1:u);
            VG = cat(3, outG{idx});            % rows-by-(2n+1)-by-u
            VS = cat(3, outS{idx});
            for q = 2:u
                miss = isnan(VG(1, :, q));
                VG(:, miss, q) = VG(:, miss, 1);
                VS(:, miss, q) = VS(:, miss, 1);
            end
            % Each curve by its intact value (Rev1's resNorm); the groups of
            % accessibility by the intact total, A_G(0)
            if isfield(curves, "accessibilityGroups") && isnan(curves.accessibilityGroups.baseline)
                curves.accessibilityGroups.baseline = VG(firstRow(measures == "accessibility"), 1, 1);
            end
            VG = VG ./ VG(den, 1, :);
            VS = VS ./ VS(den, 1, :);
            % Weight of each distinct order: the share of the permutations
            % that drew it
            w = accumarray(st.draw, 1, [u, 1]) / numel(st.draw);
            for f = 1:numel(measures)
                m = measures(f);
                cG = reshape(VG(firstRow(f), :, :), 2 * n + 1, u).';
                cS = reshape(VS(firstRow(f), :, :), 2 * n + 1, u).';
                if u == 1
                    mG = cG;
                    mS = cS;
                else
                    mG = w.' * cG;
                    mS = w.' * cS;
                end
                % The layer's two 2-by-(2n+1) arrays, filled a lens (row c)
                % at a time
                if isempty(curves.(m).(name){k, 1})
                    curves.(m).(name){k, 1} = zeros(2, 2 * n + 1);
                    curves.(m).(name){k, 2} = zeros(2, 2 * n + 1);
                end
                curves.(m).(name){k, 1}(c, :) = mG;
                curves.(m).(name){k, 2}(c, :) = mS;
                % The curves of every distinct order (D19)
                if P > 1
                    if ~isfield(byOrder, m) || ~isfield(byOrder.(m), name)
                        byOrder.(m).(name) = cell(K, 2);
                    end
                    byOrder.(m).(name){k, c} = struct("G", cG, "S", cS, "draw", st.draw);
                end
                if width(f) > 1               % accessibility: the corridor's user groups
                    gNames = curves.accessibilityGroups.groups;
                    for q = 1:numel(gNames)
                        g = gNames(q);
                        cg = reshape(VG(firstRow(f) + q, :, :), 2 * n + 1, u).';
                        if u == 1
                            mg = cg;
                        else
                            mg = w.' * cg;
                        end
                        if isempty(curves.accessibilityGroups.(g).(name){k, 1})
                            curves.accessibilityGroups.(g).(name){k, 1} = zeros(2, 2 * n + 1);
                        end
                        curves.accessibilityGroups.(g).(name){k, 1}(c, :) = mg;
                        if P > 1
                            byOrder.(m).(name){k, c}.(g) = cg;
                        end
                    end
                end
            end
            seconds(k) = seconds(k) + sum(sec(idx));
        end
    end
end
if verbose
    fprintf("[runStressTests] %s  %d tasks (%d permutations), %d states, %d computed: %.1f min (%.1f min of task time)\n", ...
        string(datetime("now", "Format", "HH:mm:ss")), nT, P, sum(tCost), todo, info.wallSeconds / 60, ...
        info.taskSeconds / 60);
end
end


function key = local_taskKey(md, k, order, states)
%LOCAL_TASKKEY  SHA-256 of a task: layer index, number of stations, order
%   and requested states, as 64 hexadecimal digits. md is a
%   java.security.MessageDigest for SHA-256 (reset here), k the layer,
%   order the n-by-1 station indices and states the 1-by-(2n+1) logical
%   of the task; key is a string.
md.reset();
md.update(typecast(uint32([k; numel(order)]), "int8"));
if numel(order) <= intmax("uint16")
    md.update(typecast(uint16(order(:)), "int8"));
else
    md.update(typecast(uint32(order(:)), "int8"));
end
md.update(typecast(uint8(states(:)), "int8"));
key = string(lower(reshape(dec2hex(typecast(md.digest(), "uint8"), 2).', 1, [])));
end


function c = local_context(R, cfg, engine)
%LOCAL_CONTEXT  What a task's curves depend on besides its order and states.
%   R and cfg as for runStressTests, engine the engine chosen; c is a
%   struct that runStressTests encodes as JSON, the text of context.json.
%   c.code hashes the code files byte for byte, so any edit of them,
%   comments included, changes the context.
c = struct();
c.version = 1;
if isfield(R.net, "file") && strlength(string(R.net.file)) > 0 && isfile(R.net.file)
    c.graph = fileSha256(R.net.file);
else                                      % a graph built in memory (tests)
    G = R.net.G;
    c.graph = local_textHash(jsonencode(struct("nodes", {string(G.Nodes.Name)}, ...
        "ends", {string(G.Edges.EndNodes)}, "weights", G.Edges.Weight)));
end
c.representation = string(R.rep.kind);
c.tau = 0;
if isfield(R.rep, "tau")
    c.tau = double(R.rep.tau);
end
c.engine = string(engine);
c.edgeWeights = string(cfg.edgeWeights);
c.removal = string(cfg.removal);
c.performance = string(cfg.performance);
c.gccDenominator = string(cfg.gccDenominator);
c.ridership = cfg.ridership;
c.gravity = cfg.gravity;
c.parallel = logical(cfg.parallel);
c.code = local_codeHash();
end


function h = local_codeHash()
%LOCAL_CODEHASH  SHA-256 over the SHA-256 of every file of stress/, network/
%   and demand/ and of metrics/networkEfficiency.m: the code a task's
%   curves and the run's trips come from.
root = fileparts(fileparts(mfilename("fullpath")));
f = [dir(fullfile(root, "stress", "*.m")); dir(fullfile(root, "network", "*.m")); ...
    dir(fullfile(root, "demand", "*.m")); dir(fullfile(root, "metrics", "networkEfficiency.m"))];
rel = strings(numel(f), 1);
for i = 1:numel(f)
    % A label "folder/name sha256" per file: text to hash, not a path
    [~, sub] = fileparts(f(i).folder);
    rel(i) = sub + "/" + f(i).name + " " + fileSha256(fullfile(f(i).folder, f(i).name));
end
% Sorted, so the hash does not depend on the order in which dir lists files
h = local_textHash(strjoin(sort(rel), newline));
end


function h = local_textHash(s)
%LOCAL_TEXTHASH  SHA-256 of a text's UTF-8 bytes.
%   s is a string or character vector; h is 64 hexadecimal digits.
md = java.security.MessageDigest.getInstance("SHA-256");
md.update(typecast(unicode2native(char(s), "UTF-8"), "int8"));
h = string(lower(reshape(dec2hex(typecast(md.digest(), "uint8"), 2).', 1, [])));
end


function local_openStore(folder, context)
%LOCAL_OPENSTORE  Create a task store with this context, or check that an
%   existing store has it. folder is the TaskStore folder (created if
%   absent) and context the JSON text of local_context; another context
%   is the error runStressTests:storeContext.
file = fullfile(folder, "context.json");
if ~isfolder(folder)
    mkdir(folder);
end
if ~isfile(file)
    fid = fopen(file, "w");
    fprintf(fid, "%s\n", context);
    fclose(fid);
    return
end
old = string(strtrim(fileread(file)));
if old ~= context
    error("runStressTests:storeContext", ...
        "Task store %s was written for another context (%s); move it aside or name another folder.", ...
        folder, local_contextDiff(old, context));
end
end


function [keys, vG, vS, sec] = local_readStore(folder, context, verbose)
%LOCAL_READSTORE  Every task of a store with this context; empty for a store
%   that is missing or has another context. keys, vG, vS and sec stack the
%   batch files tasks_*.mat of the folder (local_writeBatch): task keys,
%   corridor and layer values, seconds. With verbose, a store skipped for
%   its context is reported.
[keys, vG, vS, sec] = deal(strings(0, 1), cell(0, 1), cell(0, 1), zeros(0, 1));
file = fullfile(folder, "context.json");
if ~isfile(file)
    return
end
old = string(strtrim(fileread(file)));
if old ~= context
    if verbose
        fprintf("[runStressTests] task store %s not used: its context differs (%s)\n", ...
            folder, local_contextDiff(old, context));
    end
    return
end
files = dir(fullfile(folder, "tasks_*.mat"));
for i = 1:numel(files)
    B = load(fullfile(files(i).folder, files(i).name), "keys", "vG", "vS", "sec");
    keys = [keys; B.keys(:)]; %#ok<AGROW>
    vG = [vG; B.vG(:)]; %#ok<AGROW>
    vS = [vS; B.vS(:)]; %#ok<AGROW>
    sec = [sec; B.sec(:)]; %#ok<AGROW>
end
end


function local_writeBatch(folder, name, keys, vG, vS, sec)
%LOCAL_WRITEBATCH  One batch of computed tasks, written under a temporary
%   name (which local_readStore does not read) and then renamed, so that a
%   stopped run leaves no partial batch. An existing batch file is never
%   replaced (the error runStressTests:storeFile). keys, vG, vS and sec
%   are the batch's task keys, corridor and layer values and seconds.
tmp = fullfile(folder, "partial_" + name);
target = fullfile(folder, name);
if isfile(target)
    error("runStressTests:storeFile", "Task store file %s exists already.", target);
end
save(tmp, "keys", "vG", "vS", "sec", "-v7");
movefile(tmp, target);
end


function d = local_contextDiff(a, b)
%LOCAL_CONTEXTDIFF  The top-level fields in which two contexts differ.
%   a and b are context texts (JSON); d lists the fields, comma-separated.
A = jsondecode(a);
B = jsondecode(b);
f = union(fieldnames(A), fieldnames(B));
d = strings(0, 1);
for i = 1:numel(f)
    if ~isfield(A, f{i}) || ~isfield(B, f{i}) || ~isequaln(A.(f{i}), B.(f{i}))
        d(end + 1) = string(f{i}); %#ok<AGROW>
    end
end
d = strjoin(d, ", ");
end


function [vG, vS] = local_task(ctx, k, order, states)
%LOCAL_TASK  Performance of one removal order of layer k at the requested
%   states (NaN elsewhere): on the corridor (G, or the PEG through
%   stressTestPEG.m) and on the layer subgraph S{k}. For accessibility the
%   corridor weighs the corridor trips with layer k's stations as the own
%   group, and S{k} weighs layer k's own trips. order is the n-by-1
%   removal order (indices into S{k}) and states the 1-by-(2n+1) logical
%   of the states to evaluate; vG and vS have one row per value of the
%   measures (ctx.needs.width) and 2n+1 columns.
dataS = [];
dataG = [];
if ctx.trips
    dataS = struct("T", ctx.layerT{k}, "own", []);
    dataG = struct("T", ctx.T, "own", ctx.member(:, k));
end
% The layer S{k} as on G; the corridor on the PEG (stressTestPEG.m) or on G,
% where ctx.gIdx{k} maps the stations of S{k} to nodes of G
vS = local_graphStates(ctx.S{k}, order, states, ctx.funs, ctx.resOpts, ctx.needs, dataS);
if ctx.kind == "PEG"
    vG = stressTestPEG(ctx.L(k), order, states, ctx.funsPEG, ctx.needsPEG, dataG);
else
    vG = local_graphStates(ctx.G, ctx.gIdx{k}(order), states, ctx.funs, ctx.resOpts, ctx.needs, dataG);
end
end


function v = local_graphStates(Gr, nodes, states, funs, resOpts, needs, data)
%LOCAL_GRAPHSTATES  Performance of a removal order at the requested states
%   of the graph Gr (G or S{k}), as seqFailRecovNEC.m evaluates it: state
%   t+1 after the first t removals, state n+1+r after the first r
%   restorations. nodes(i) is the node of Gr of the i-th station of the
%   order. Each state is the graph of the stations still present (rmnode),
%   which keeps them in the order of Gr. With needs.trips the functions
%   also get the scope's trips data.T and own group data.own (pms.T,
%   pms.own) and the nodes still present (pms.present); needs.width gives
%   the values of each function. pms also holds, as in seqFailRecovNEC.m,
%   G (the state), numNodes (the node count of Gr, the denominator of
%   efficiency), isWeighted (true) and resOpts. v is
%   sum(needs.width)-by-(2n+1), NaN at the states not requested.
n = numel(nodes);
nF = numel(funs);
% Rows of each function's values in v
last = cumsum(needs.width);
rows = arrayfun(@(f) last(f) - needs.width(f) + 1:last(f), 1:nF, "UniformOutput", false);
v = nan(last(end), 2 * n + 1);
N = numnodes(Gr);
% Each requested state: the graph of the stations still present
for s = find(states)
    if s <= n + 1
        gone = nodes(1:s - 1);         % t = s-1 stations removed
    else
        gone = nodes(s - n:n);         % r = s-n-1 restored; the rest still out
    end
    Gs = rmnode(Gr, gone);
    pms = struct("G", Gs, "numNodes", N, "isWeighted", true, "resOpts", resOpts);
    if needs.trips
        keep = true(N, 1);
        keep(gone) = false;
        pms.present = find(keep);
        pms.T = data.T;
        pms.own = data.own;
    end
    % Every node of the state works (Rev1's node states y)
    y = ones(numnodes(Gs), 1);
    for f = 1:nF
        v(rows{f}, s) = funs{f}(y, pms);
    end
end
end
