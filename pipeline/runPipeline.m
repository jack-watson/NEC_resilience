function R = runPipeline(cfg, opts)
%RUNPIPELINE  Run the NEC pipeline for one configuration.
%
%   R = RUNPIPELINE(cfg) runs, in order, the steps that NEC_main.m shows
%   one section each, and returns the run state R:
%     R.cfg       the configuration (necConfig)
%     R.net       loadNetwork(cfg): graph, layers, ridership
%     R.rep       buildRepresentation(R.net, cfg): station distances (G or PEG)
%     R.od        tripDemand(R.net, R.rep, cfg): corridor and layer trips
%     R.metrics   stationMetrics(R, cfg): six metrics in both lenses
%     R.orders    rankStations(R.metrics, cfg): orders by metric, layer,
%                 lens and permutation, with the seeds of the permutations
%     R.curves    runStressTests(R, cfg): failure and recovery curves (the
%                 mean over the permutations under random tie-breaking, D19)
%     R.scores    resilienceScores(R.curves, cfg, byOrder): rho_r, D_f,
%                 lambda_r; under D19 their mean and spread over the
%                 permutations (byOrder, the curves of every distinct
%                 order, is passed from step to step and not kept in R)
%     R.compare   compareLenses(R, cfg): lens comparisons, best metrics,
%                 top-k tables, the cross-system share and, under the rev2
%                 preset, the reporting rule and quadrant counts
%     R.timings   seconds per step and in total
%   cfg is a configuration of necConfig.m.
%
%   R = RUNPIPELINE(cfg, Save=true) also writes R and its manifest with
%   saveRun and returns the manifest in R.manifest.
%   R = RUNPIPELINE(cfg, Through=step) stops after the named step, e.g.
%   "orders" for the station orders without the stress tests.
%
%   Options (default in brackets):
%     Save         [false] save the run with saveRun.m
%     Through      ["compare", all steps] the last step: "network",
%                  "representation", "demand", "metrics", "orders",
%                  "stressTests", "scores" or "compare"
%     Verbose      [true] print the start of each step and the run time,
%                  and the stress tests' progress (runStressTests.m)
%   and the options of the experiment runner (NEC_runExperiments.m;
%   tracker row 35):
%     Metrics      [all six] names of the metrics to compute, rank and
%                  stress-test (stationMetrics.m, runStressTests.m). The
%                  rev1gravity configurations run RWBC alone (D43).
%     TaskStore    [""] folder of the stress tests' task store
%                  (runStressTests.m): an interrupted run resumes from it,
%                  and a run with more permutations computes only the new
%                  orders
%     ReuseStores  [none] task stores of other configurations, from which
%                  the stress tests take the tasks of the same context
%     StopAfterBatches  [Inf] stop the stress tests after this many batches
%                  with the error runStressTests:stopped (tests of
%                  resumption)
%     Experiment   [struct([])] struct describing the configuration (its
%                  row of the experiment table), kept as R.experiment and
%                  written to the manifest by saveRun
%   Errors of the steps pass to the caller.
%
%   The outputs (tables, figures and the workbook, outputs/) read saved
%   runs and are not steps of the pipeline. NEC_main.m calls the same step
%   functions in the same order, one section each; the experiment runner
%   (tracker row 35) and the tests call this function.
%
% See also NEC_MAIN, NEC_RUNEXPERIMENTS, NECCONFIG, SAVERUN, LOADRUN.

arguments
    cfg (1,1) struct
    opts.Save (1,1) logical = false
    opts.Through (1,1) string {mustBeMember(opts.Through, ["network", "representation", ...
        "demand", "metrics", "orders", "stressTests", "scores", "compare"])} = "compare"
    opts.Verbose (1,1) logical = true
    opts.Metrics (1,:) string = strings(1, 0)
    opts.TaskStore (1,1) string = ""
    opts.ReuseStores (1,:) string = strings(1, 0)
    opts.StopAfterBatches (1,1) double = Inf
    opts.Experiment struct = struct([])
end

% The steps in order, up to opts.Through
steps = ["network", "representation", "demand", "metrics", "orders", "stressTests", "scores", "compare"];
last = find(steps == opts.Through);
tAll = tic;
% The run state; R.experiment only when the experiment runner gives it
R = struct("cfg", cfg);
if ~isempty(opts.Experiment)
    R.experiment = opts.Experiment;
end
R.timings = struct();
% byOrder, the curves of every distinct order, passes from the stress
% tests to the scores without being kept in R
byOrder = [];
% A metric subset (D43) goes to the metric and stress-test steps; the
% other steps work on the metrics the run has
if isempty(opts.Metrics)
    metricArgs = {};
else
    metricArgs = {"Metrics", opts.Metrics};
end

% Each step adds its field to R and its run time to R.timings
for s = steps(1:last)
    t = tic; local_say(opts, s);
    switch s
        case "network"
            R.net = loadNetwork(cfg);
        case "representation"
            R.rep = buildRepresentation(R.net, cfg);
        case "demand"
            R.od = tripDemand(R.net, R.rep, cfg);
        case "metrics"
            R.metrics = stationMetrics(R, cfg, metricArgs{:});
        case "orders"
            R.orders = rankStations(R.metrics, cfg);
        case "stressTests"
            [R.curves, byOrder] = runStressTests(R, cfg, "Verbose", opts.Verbose, metricArgs{:}, ...
                "TaskStore", opts.TaskStore, "ReuseStores", opts.ReuseStores, ...
                "StopAfterBatches", opts.StopAfterBatches);
        case "scores"
            R.scores = resilienceScores(R.curves, cfg, byOrder);
        case "compare"
            R.compare = compareLenses(R, cfg);
    end
    R.timings.(s) = toc(t);
end

% Total run time, then the run saved if asked
R.timings.total = toc(tAll);
local_say(opts, sprintf("done in %.1f min", R.timings.total / 60));

if opts.Save
    R.manifest = saveRun(R);
    local_say(opts, "saved " + R.manifest.runDir);
end
end


function local_say(opts, msg)
%LOCAL_SAY  Print msg, a step name or text, as one time-stamped progress
%   line when opts.Verbose is true.
if opts.Verbose
    fprintf("[runPipeline] %s  %s\n", string(datetime("now", "Format", "HH:mm:ss")), msg);
end
end
