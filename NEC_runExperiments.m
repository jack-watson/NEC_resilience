function status = NEC_runExperiments(opts)
%NEC_RUNEXPERIMENTS  Run the configurations of the experiment table, resumably.
%
%   status = NEC_RUNEXPERIMENTS(Set=s) runs every configuration of the set s
%   of the experiment table (config/experiments.csv, read by
%   experimentTable.m) through the pipeline steps of NEC_main.m
%   (runPipeline.m) and saves each run with its configuration, manifest and
%   git commit in results/<set>/<id>/ (saveRun.m). It is the experiment
%   runner of the Rev2 Code Blueprint (tracker row 35):
%     * One configuration at a time, each on the parallel pool. A serial
%       MATLAB session already keeps the P620's 12 cores busy (rows 23-24),
%       so configurations run side by side would not finish sooner
%       (decision D45).
%     * Resumable. A configuration whose run folder holds a complete run of
%       the same settings and metrics (the SHA-256 of its configuration and
%       the metric subset in the manifest, and run.mat matching its
%       checksum) is skipped; the metric subset counts since tracker row 40
%       (D50), since the settings hash leaves it out. Every
%       batch of stress-test tasks is written to the configuration's task
%       store, results/<set>/_work/<id>/tasks (runStressTests.m), so a run
%       stopped by an error, a closed session or a power cut resumes at its
%       last finished batch: run the same call again. A run folder of other
%       settings (e.g. fewer permutations), or an incomplete one, is
%       renamed <id>__superseded_<time>, never deleted, and the new run
%       takes the tasks it shares with the old one from the store.
%     * Shared tasks. A configuration may name others of its set in the
%       table's reuse column; the stress tests then take, from their task
%       stores, the tasks whose context is the same (the weighted-DomiRank
%       run takes the baseline's tasks for the other five metrics).
%     * Metric subsets. The metrics column restricts the metrics, the
%       orders and the stress tests to some metrics (RWBC for the
%       rev1gravity runs, decision D43; the rev2 gravity runs hold all six
%       since D78).
%   Progress goes to the command window and, one line per event, to
%   results/<set>/runner_log.csv: time, id, event (start, saved, skipped,
%   superseded, failed, stopped, dry run), minutes, the stress-test states
%   (all, computed), milliseconds per computed state, the run folder and a
%   message.
%
%   status = NEC_RUNEXPERIMENTS(Ids=ids) or (Family=f) selects
%   configurations by id or family instead or as well; at least one of
%   Set, Ids and Family is needed, and a configuration must match each one
%   given.
%
%   Options (default in brackets):
%     Set, Ids, Family  [none] string rows that select configurations
%     Table          ["config/experiments.csv"] the table, from the root
%                    unless the path is absolute
%     Permutations   [NaN] overrides ranking.permutations (tests)
%     DryRun         [false] build each configuration through the station
%                    orders only, and report its stress-test states and the
%                    estimated hours of stress tests at 20.5 ms per state
%                    (the P620's 12 workers, measured in tracker row 35)
%                    and 14.5 ms (a 28-CPU Explorer node, scaled from the
%                    cross-platform check of row 43); no run is saved, and
%                    the log gets a "dry run" line
%     Workers        [NaN] size of the parallel pool to start; NaN keeps the
%                    current pool or the profile's default
%     StopAfterBatches  [Inf] stop each configuration's stress tests after
%                    this many batches (tests of resumption)
%     ResultsRoot    [""] folder that holds the sets' results folders;
%                    "" is results/ of the repository whose code runs.
%                    Name the working repository's results/ to run the
%                    code of a git worktree of a commit (as tracker row
%                    34's check runs) and keep the runs in one place.
%     ContinueOnError  [true] log a failed configuration and go on, whether
%                    the pipeline fails or a folder step does (making the
%                    set's folder, renaming a superseded run; tracker row 40)
%     Verbose        [true] print the pipeline's progress and, at the end,
%                    the status table; the log lines are always printed
%
%   status is a table with one row per configuration selected: id, set,
%   event, minutes, states, statesComputed, msPerState, runDir, message.
%
%   Errors: NEC_runExperiments:selection (no Set, Ids or Family),
%   NEC_runExperiments:none (no configuration matches), those of
%   experimentTable.m and, with ContinueOnError=false, that of the first
%   configuration that fails, NEC_runExperiments:folder when it is a folder
%   that cannot be made or renamed. A log that cannot be written gives the
%   warning NEC_runExperiments:log.
%
%   Run it as a batch job with its own log, e.g.
%     matlab -batch "cd('<repository>'); NEC_runExperiments(Set='rev2')" ^
%         -logfile <log> > <stdout> 2>&1
%   (a batch job without -logfile and redirected output failed at its first
%   progress line in tracker row 30).
%
% See also EXPERIMENTTABLE, RUNPIPELINE, SAVERUN, RUNSTRESSTESTS, RUNSET.

arguments
    opts.Set (1,:) string = strings(1, 0)
    opts.Ids (1,:) string = strings(1, 0)
    opts.Family (1,:) string = strings(1, 0)
    opts.Table (1,1) string = "config/experiments.csv"
    opts.Permutations (1,1) double = NaN
    opts.DryRun (1,1) logical = false
    opts.Workers (1,1) double = NaN
    opts.StopAfterBatches (1,1) double = Inf
    opts.ResultsRoot (1,1) string = ""
    opts.ContinueOnError (1,1) logical = true
    opts.Verbose (1,1) logical = true
end

% A selection is required
if isempty(opts.Set) && isempty(opts.Ids) && isempty(opts.Family)
    error("NEC_runExperiments:selection", "Name a Set, Ids or a Family of the experiment table.");
end
% The table, from the repository root unless the path is absolute
root = string(necPaths());
tableFile = opts.Table;
if isempty(regexp(char(tableFile), '^([A-Za-z]:[\\/]|[\\/])', 'once'))
    tableFile = fullfile(root, tableFile);
end
E = experimentTable(tableFile);
% The configurations that match every criterion given
sel = true(height(E), 1);
if ~isempty(opts.Set)
    sel = sel & ismember(E.set, opts.Set);
end
if ~isempty(opts.Ids)
    sel = sel & ismember(E.id, opts.Ids);
end
if ~isempty(opts.Family)
    sel = sel & ismember(E.family, opts.Family);
end
rows = find(sel);
if isempty(rows)
    error("NEC_runExperiments:none", "No configuration of %s matches the selection.", tableFile);
end
% The pool, if a size is given, and the default results folder
if ~isnan(opts.Workers)
    local_pool(opts.Workers);
end
if strlength(opts.ResultsRoot) == 0
    opts.ResultsRoot = fullfile(root, "results");
end
% The table's SHA-256 and its path from the root, kept with every run
tableSha = fileSha256(tableFile);
rel = erase(tableFile, root + filesep);

% One configuration after another (D45), one status row each
status = table();
for i = rows.'
    status = [status; local_runOne(E(i, :), root, rel, tableSha, opts)]; %#ok<AGROW>
end
if opts.Verbose
    disp(status(:, ["id", "event", "minutes", "states", "statesComputed", "msPerState"]));
end
end


function s = local_runOne(e, root, tableRel, tableSha, opts)
%LOCAL_RUNONE  Run, resume or skip one configuration; one status row.
%   s = LOCAL_RUNONE(e, root, tableRel, tableSha, opts) takes e, one row of
%   the table of experimentTable.m; root, the repository root; tableRel
%   and tableSha, the table's path from the root and its SHA-256; and the
%   options of NEC_runExperiments. s is a one-row status table.
id = e.id;
set = e.set;
cfg = e.cfg{1};
% Permutations overrides the configuration's number of random orders
if isfinite(opts.Permutations)
    cfg.ranking.permutations = opts.Permutations;
end
% Folders: <set>/ for the runs and the log, <set>/<id> for this run and
% <set>/_work/<id> for its task store. cfg.paths.results tells saveRun.m
% where to save, relative to the root when the results are the
% repository's own
resultsDir = fullfile(opts.ResultsRoot, set);
if opts.ResultsRoot == fullfile(root, "results")
    cfg.paths.results = "results/" + set;     % relative to the root, as the presets
else
    cfg.paths.results = resultsDir;
end
runDir = fullfile(resultsDir, id);
workDir = fullfile(resultsDir, "_work", id);
% The set's folder; one that cannot be made fails this configuration as a
% pipeline error would (ContinueOnError, tracker row 40)
if ~isfolder(resultsDir)
    [ok, msg] = mkdir(resultsDir);
    if ~ok
        s = local_folderFailed(id, set, resultsDir, ...
            sprintf("cannot make the folder %s: %s", resultsDir, msg), opts);
        return
    end
end
% The SHA-256 of the settings, without cfg.paths, so that a complete run is
% recognised wherever runs are kept; it goes to the manifest with the
% table row (R.experiment)
cfgSha = local_textHash(jsonencode(rmfield(cfg, "paths")));   % the settings, not where runs go
experiment = struct("id", id, "set", set, "family", e.family, "rows", e.rows, ...
    "preset", e.preset, "overrides", e.overrides, "metrics", e.metrics, "reuse", e.reuse, ...
    "notes", e.notes, "table", tableRel, "tableSha256", tableSha, "cfgSha256", cfgSha);
metrics = e.metricList{1};

% Dry run: the steps through the station orders, and the number of
% stress-test states those orders give
if opts.DryRun
    t0 = tic;
    try
        R = runPipeline(cfg, "Through", "orders", "Metrics", metrics, "Verbose", opts.Verbose);
        n = local_stateCount(R.orders, R.metrics.names, R.net.S);
        % The rates of a whole-station configuration with 100 permutations:
        % the P620's 12 workers (row 35) and a 28-CPU Explorer node (row 43)
        msg = sprintf("%d permutations; about %.1f h of stress tests on the P620 (20.5 ms per state) or %.1f h on a 28-CPU Explorer node (14.5 ms)", ...
            cfg.ranking.permutations, n * 0.0205 / 3600, n * 0.0145 / 3600);
        s = local_status(id, set, "dry run", toc(t0) / 60, n, n, NaN, "", msg);
        local_log(resultsDir, s);
    catch err
        s = local_status(id, set, "failed", toc(t0) / 60, NaN, NaN, NaN, "", ...
            "dry run: " + string(err.identifier) + ": " + string(err.message));
        local_log(resultsDir, s);
        if ~opts.ContinueOnError
            rethrow(err);
        end
    end
    return
end

% Skip a complete run of these settings and metrics; rename any other run
% folder (a rename that fails fails this configuration, tracker row 40)
if local_isComplete(runDir, cfgSha, metrics)
    s = local_status(id, set, "skipped", NaN, NaN, NaN, NaN, runDir, "complete run of these settings");
    local_log(resultsDir, s);
    return
end
if isfolder(runDir)
    old = runDir + "__superseded_" + string(datetime("now", "Format", "yyyyMMdd'T'HHmmss"));
    [ok, msg] = movefile(runDir, old);
    if ~ok
        s = local_folderFailed(id, set, resultsDir, ...
            sprintf("cannot rename %s: %s", runDir, msg), opts);
        return
    end
    local_log(resultsDir, local_status(id, set, "superseded", NaN, NaN, NaN, NaN, old, ...
        "run folder of other settings or metrics, or incomplete, renamed"));
end
% Task stores of the configurations named in the reuse column
reuse = strings(1, 0);
for r = e.reuseList{1}
    reuse(end + 1) = fullfile(resultsDir, "_work", r, "tasks"); %#ok<AGROW>
end
% Run and save. A stop after StopAfterBatches is logged as "stopped" and
% any other error as "failed", rethrown when ContinueOnError is false; the
% same call later resumes from the task store
local_log(resultsDir, local_status(id, set, "start", NaN, NaN, NaN, NaN, runDir, ...
    sprintf("%s; %d permutations; %s", e.overrides, cfg.ranking.permutations, local_metricsText(metrics))));
t0 = tic;
try
    R = runPipeline(cfg, "Metrics", metrics, "TaskStore", fullfile(workDir, "tasks"), ...
        "ReuseStores", reuse, "StopAfterBatches", opts.StopAfterBatches, ...
        "Experiment", experiment, "Verbose", opts.Verbose);
    R.manifest = saveRun(R, RunId=id);
    [n, nc, ms] = local_rates(R);
    s = local_status(id, set, "saved", toc(t0) / 60, n, nc, ms, runDir, ...
        sprintf("git %s", local_short(R.manifest.git)));
    local_log(resultsDir, s);
catch err
    event = "failed";
    if err.identifier == "runStressTests:stopped"
        event = "stopped";
    end
    s = local_status(id, set, event, toc(t0) / 60, NaN, NaN, NaN, runDir, ...
        string(err.identifier) + ": " + string(err.message));
    local_log(resultsDir, s);
    if event == "failed" && ~opts.ContinueOnError
        rethrow(err);
    end
end
end


function tf = local_isComplete(runDir, cfgSha, metrics)
%LOCAL_ISCOMPLETE  A saved run of these settings and metrics whose run.mat
%   matches its manifest.
%   tf = LOCAL_ISCOMPLETE(runDir, cfgSha, metrics) is true when runDir
%   holds manifest.json and run.mat, the manifest's experiment.cfgSha256 is
%   cfgSha, its experiment.metrics (the table's metrics column as written)
%   names the same metric subset as metrics (a string row, empty for all
%   six), and run.mat's SHA-256 is the manifest's; false otherwise,
%   including when the manifest cannot be read. The settings hash leaves
%   out the metric subset, which runPipeline.m takes as an option, so the
%   subset is compared on its own (tracker row 40, D50); a manifest
%   without experiment.metrics counts as all six, the table's default.
tf = false;
mf = fullfile(runDir, "manifest.json");
rf = fullfile(runDir, "run.mat");
if ~isfile(mf) || ~isfile(rf)
    return
end
try
    m = jsondecode(fileread(mf));
    if ~isfield(m, "experiment") || ~isfield(m.experiment, "cfgSha256")
        return
    end
    stored = strings(1, 0);
    if isfield(m.experiment, "metrics")
        stored = local_metricList(string(m.experiment.metrics));
    end
    tf = string(m.experiment.cfgSha256) == cfgSha ...
        && local_metricKey(stored) == local_metricKey(metrics) ...
        && fileSha256(rf) == string(m.files.sha256);
catch
    tf = false;
end
end


function v = local_metricList(text)
%LOCAL_METRICLIST  The table's metrics column as a string row.
%   v = LOCAL_METRICLIST(text) splits text at semicolons and spaces, as
%   experimentTable.m reads the column; "all" or no name gives an empty
%   row (all six metrics).
v = split(strtrim(text), [";", " "]).';
v = strtrim(v);
v = v(v ~= "");
if isempty(v) || isequal(v, "all")
    v = strings(1, 0);
end
end


function k = local_metricKey(v)
%LOCAL_METRICKEY  A metric subset as one text, for comparison.
%   k = LOCAL_METRICKEY(v) is "all" for an empty row or a row naming all
%   six metrics, otherwise the sorted names joined by ";".
if isempty(v) || all(ismember(necNames().metrics.name, v))
    k = "all";
else
    k = strjoin(sort(v), ";");
end
end


function s = local_folderFailed(id, set, resultsDir, msg, opts)
%LOCAL_FOLDERFAILED  Status row of a configuration whose folder step failed.
%   s = LOCAL_FOLDERFAILED(id, set, resultsDir, msg, opts) logs the
%   configuration as failed with the message msg and returns its status
%   row; with opts.ContinueOnError false it then raises
%   NEC_runExperiments:folder. A log in a folder that does not exist gives
%   the warning NEC_runExperiments:log (local_log).
s = local_status(id, set, "failed", NaN, NaN, NaN, NaN, "", "NEC_runExperiments:folder: " + msg);
local_log(resultsDir, s);
if ~opts.ContinueOnError
    error("NEC_runExperiments:folder", "%s", msg);
end
end


function n = local_stateCount(orders, names, S)
%LOCAL_STATECOUNT  Stress-test states of a run's orders, as runStressTests.m
%   evaluates them: 2n+1 for the first distinct order of each layer, metric
%   and lens, and 2(n - b) more for each further one, b its tied blocks.
%   n = LOCAL_STATECOUNT(orders, names, S) takes R.orders, the names of
%   the metrics run and the layer subgraphs R.net.S.
n = 0;
for name = string(names)
    for lens = ["connected", "isolated"]
        for k = 1:numel(S)
            nk = numnodes(S{k});
            u = size(orders.(name).(lens){k}, 2);
            if isfield(orders.(name), lens + "Blocks")
                b = numel(orders.(name).(lens + "Blocks"){k});
            else
                b = nk;
            end
            n = n + 2 * nk + 1 + (u - 1) * 2 * (nk - b);
        end
    end
end
end


function [n, nc, ms] = local_rates(R)
%LOCAL_RATES  States of the stress tests, those computed in this call, and
%   milliseconds of wall time per computed state.
%   [n, nc, ms] = LOCAL_RATES(R) reads R.curves.tasks; NaN where the run
%   has no task counts (Rev1's engine), and ms NaN when no state was
%   computed.
[n, nc, ms] = deal(NaN);
if isfield(R, "curves") && isfield(R.curves, "tasks")
    t = R.curves.tasks;
    n = t.states;
    nc = t.statesComputed;
    if nc > 0
        ms = 1000 * t.wallSeconds / nc;
    end
end
end


function s = local_status(id, set, event, minutes, states, computed, ms, runDir, msg)
%LOCAL_STATUS  One row of the status table, from its nine values: id, set,
%   event, minutes, states, statesComputed, msPerState, runDir, message.
s = table(string(id), string(set), string(event), minutes, states, computed, ms, string(runDir), ...
    string(msg), VariableNames=["id", "set", "event", "minutes", "states", "statesComputed", ...
    "msPerState", "runDir", "message"]);
end


function local_log(resultsDir, s)
%LOCAL_LOG  One line of results/<set>/runner_log.csv, and the same on screen.
%   LOCAL_LOG(resultsDir, s) appends the status row s with the time to
%   resultsDir/runner_log.csv, writing the header line in a new file. A log
%   that cannot be opened gives a warning, and nothing is printed.
file = fullfile(resultsDir, "runner_log.csv");
newFile = ~isfile(file);
fid = fopen(file, "a");
if fid < 0
    warning("NEC_runExperiments:log", "Cannot write %s.", file);
    return
end
closer = onCleanup(@() fclose(fid));
if newFile
    fprintf(fid, "time,id,event,minutes,states,statesComputed,msPerState,runDir,message\n");
end
% The time, and the message without the commas and line breaks that would
% break the CSV line
t = string(datetime("now", "Format", "yyyy-MM-dd HH:mm:ss"));
msg = replace(s.message, [",", newline, char(13)], [";", " ", " "]);
fprintf(fid, "%s,%s,%s,%.2f,%.0f,%.0f,%.2f,%s,%s\n", t, s.id, s.event, s.minutes, s.states, ...
    s.statesComputed, s.msPerState, s.runDir, msg);
fprintf("[NEC_runExperiments] %s  %s %s: %s\n", t, s.id, s.event, msg);
end


function local_pool(w)
%LOCAL_POOL  A parallel pool of w workers (the profile's limit raised for
%   this session if needed).
%   LOCAL_POOL(w) keeps a current pool of w workers; a pool of another
%   size is deleted and a new one started on the "Processes" profile.
p = gcp("nocreate");
if ~isempty(p) && p.NumWorkers == w
    return
end
if ~isempty(p)
    delete(p);
end
c = parcluster("Processes");
if c.NumWorkers < w
    c.NumWorkers = w;
end
parpool(c, w);
end


function t = local_metricsText(m)
%LOCAL_METRICSTEXT  The metric subset m, a string row, as text for the
%   log: "all metrics" when m is empty.
if isempty(m)
    t = "all metrics";
else
    t = strjoin(m, ", ");
end
end


function c = local_short(git)
%LOCAL_SHORT  The first seven characters of the commit in git, the
%   manifest's git struct; "" when it records no commit.
c = "";
if isfield(git, "commit") && strlength(string(git.commit)) >= 7
    c = extractBefore(string(git.commit), 8);
end
end


function h = local_textHash(s)
%LOCAL_TEXTHASH  SHA-256 of a text's UTF-8 bytes.
%   h = LOCAL_TEXTHASH(s) is a string of 64 lower-case hexadecimal digits,
%   as fileSha256.m gives for a file.
md = java.security.MessageDigest.getInstance("SHA-256");
md.update(typecast(unicode2native(char(s), "UTF-8"), "int8"));
h = string(lower(reshape(dec2hex(typecast(md.digest(), "uint8"), 2).', 1, [])));
end
