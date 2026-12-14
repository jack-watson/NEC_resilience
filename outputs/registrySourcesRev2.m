function sources = registrySourcesRev2(opts)
%REGISTRYSOURCESREV2  The sources of registry group rev2: the analysis runs of tracker rows 44-50 and the saved Rev1 run.
%
%   sources = REGISTRYSOURCESREV2() returns the struct that
%   writeRegistry("rev2", sources) reads (tracker row 52, decision D61),
%   with the runs of the rev2 set that NEC_runExperiments.m saved at the tag
%   rev2-freeze (tracker rows 44-50):
%     rev2      the baseline run
%     rev2conf  the baseline and the configurations of comments 3-4: tau1,
%               tau2, tau4, tau8, largest_tau0, joint_tau8_largest,
%               layer_tau0 and layer_tau2 (rows 46-49)
%     rev2grav  the baseline and the 22 gravity runs grav_power_<theta>
%               and grav_exponential_<theta>, theta 0.50:0.25:3.00 (row 45;
%               grav_power_1.50 is the baseline's own model; all six
%               metrics since D78, RWBC alone before it, D43)
%     rev2dr    the baseline and domirank_weighted (row 50)
%     rev2attr  graph versions, in order: graph21Jun, graph24Oct,
%               graph27Oct and the baseline (row 44; writeRegistry.m's
%               struct("versions", runs))
%     rev1      the saved Rev1 run: the rev1 preset with both performance
%               measures on the Rev1 graph, the run group rev1 reads
%               (tracker row 36), for the Rev1 values the response letter
%               sets beside the Rev2 ones
%   Every field holds run folders, so writeRegistry.m reads the runs; no
%   run is loaded here.
%
%   sources = REGISTRYSOURCESREV2(Name=Value) sets
%     Set   folder of the rev2 runs (default: the folder that the
%           environment variable NEC_REV2_RUNS names, else results/rev2 of
%           the repository)
%     Rev1  the saved Rev1 run, a folder or run id (default: the folder
%           that NEC_REGISTRY_RUN names, else rev1_20261106T195800, the run
%           of tracker row 36)
%
%   Error: registrySourcesRev2:runs (a run folder without run.mat).
%
% EXAMPLE (tracker rows 52 and 56)
%   reg = writeRegistry("rev2", registrySourcesRev2(), Folder="results/registry");
%
% See also WRITEREGISTRY, RUNSET, COMPAREGRAPHVERSIONS, MAKEANALYSISOUTPUTS.

arguments
    opts.Set (1,1) string = ""
    opts.Rev1 (1,1) string = ""
end
root = necPaths(Add=false);
if opts.Set == ""
    opts.Set = string(getenv("NEC_REV2_RUNS"));
    if opts.Set == ""
        opts.Set = fullfile(root, "results", "rev2");
    end
end
if opts.Rev1 == ""
    opts.Rev1 = string(getenv("NEC_REGISTRY_RUN"));
    if opts.Rev1 == ""
        opts.Rev1 = "rev1_20261106T195800";
    end
end
if ~isfolder(opts.Rev1) && isfolder(fullfile(root, "results", opts.Rev1))
    opts.Rev1 = fullfile(root, "results", opts.Rev1);
end

% The run ids of config/experiments.csv's rev2 set
theta = compose("%.2f", 0.5:0.25:3);
grav = ["grav_power_" + theta, "grav_exponential_" + theta];
conf = ["tau1", "tau2", "tau4", "tau8", "largest_tau0", "joint_tau8_largest", "layer_tau0", "layer_tau2"];
versions = ["graph21Jun", "graph24Oct", "graph27Oct", "baseline"];
run = @(ids) fullfile(opts.Set, ids);

% Every run folder must hold a saved run
all = [run(["baseline", conf, grav, "domirank_weighted", versions]), opts.Rev1];
missing = all(~arrayfun(@(d) isfile(fullfile(d, "run.mat")), all));
if ~isempty(missing)
    error("registrySourcesRev2:runs", "No saved run in %s.", strjoin(unique(missing), ", "));
end

sources = struct( ...
    "rev2", run("baseline"), ...
    "rev2conf", run(["baseline", conf]), ...
    "rev2grav", run(["baseline", grav]), ...
    "rev2dr", run(["baseline", "domirank_weighted"]), ...
    "rev2attr", struct("versions", run(versions)), ...
    "rev1", opts.Rev1);
end
