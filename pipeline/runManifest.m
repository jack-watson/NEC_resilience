function manifest = runManifest(R, runDir, runId)
%RUNMANIFEST  What produced a saved run, and checksums of its files.
%
%   manifest = RUNMANIFEST(R, runDir, runId) describes the run R that
%   saveRun.m has just written to runDir/run.mat; saveRun.m writes the
%   result to runDir/manifest.json.
%
% INPUT
%   R       run state, as saved: R.cfg, R.net.file and R.timings are read,
%           and R.orders.info, R.curves.tasks and R.experiment when present
%   runDir  folder of the run, which holds run.mat
%   runId   name of the run, the name of its folder
%
% OUTPUT  manifest, a struct:
%     runId, runDir, created     identity of the run, and the time of the
%                                manifest (ISO 8601 with the UTC offset)
%     preset                     R.cfg.preset
%     git                        commit, branch and the tracked files
%                                modified since that commit (empty if the
%                                repository cannot be read, with the reason
%                                in git.error)
%     matlab                     version, release, computer, threads
%                                (maxNumCompThreads of the client)
%     seeds                      ranking seed, permutations, tie rule and
%                                random generator (the substream of every
%                                layer, metric and lens is in R.orders.info)
%     runSeconds                 R.timings.total
%     timings                    seconds per pipeline step (R.timings)
%     stressTests                the stress tests' task counts, states and
%                                times on the state and PEG engines
%                                (R.curves.tasks; tracker row 35)
%     experiment                 the configuration's row of the experiment
%                                table, when the runner ran it (R.experiment;
%                                NEC_runExperiments.m, tracker row 35)
%     graphFile, graphSha256     input graph (R.net.file) and its SHA-256
%     files                      run.mat: name, bytes and SHA-256
%     cfg                        the configuration (Inf and NaN are written
%                                as null in manifest.json)
%
% See also SAVERUN, FILESHA256, LOADRUN.

% Identity of the run
root = necPaths(Add=false);
manifest = struct();
manifest.runId = runId;
manifest.runDir = string(runDir);
manifest.created = string(datetime("now", "Format", "yyyy-MM-dd'T'HH:mm:ssXXX", "TimeZone", "local"));
manifest.preset = R.cfg.preset;

% Git state of the repository whose code runs; where it cannot be read
% (e.g. a copy without .git), the error is recorded instead
git = struct("commit", "", "branch", "", "modifiedFiles", strings(0, 1));
try
    repo = gitrepo(root);
    git.commit = string(repo.LastCommit.ID);
    git.branch = string(repo.CurrentBranch.Name);
    git.modifiedFiles = string(repo.ModifiedFiles(:));
catch err
    git.error = string(err.message);
end
manifest.git = git;

% MATLAB, the seeds of the random orders, the timings and, from the
% experiment runner, the stress tests' task counts and the table row
manifest.matlab = struct("version", string(version), "release", string(version("-release")), ...
    "computer", string(computer), "threads", maxNumCompThreads);
manifest.seeds = struct("ranking", R.cfg.ranking.seed, "permutations", R.cfg.ranking.permutations, ...
    "ties", R.cfg.ranking.ties, "generator", "");
if isfield(R, "orders") && isfield(R.orders, "info")
    manifest.seeds.generator = R.orders.info.generator;   % substreams: R.orders.info.draws
end
manifest.runSeconds = R.timings.total;
manifest.timings = R.timings;
if isfield(R, "curves") && isfield(R.curves, "tasks")
    manifest.stressTests = R.curves.tasks;
end
if isfield(R, "experiment")
    manifest.experiment = R.experiment;
end
% Input graph and run.mat, with their SHA-256 (loadRun.m checks run.mat's)
manifest.graphFile = R.net.file;
manifest.graphSha256 = fileSha256(R.net.file);
f = dir(fullfile(runDir, "run.mat"));
manifest.files = struct("name", "run.mat", "bytes", f.bytes, ...
    "sha256", fileSha256(fullfile(runDir, "run.mat")));
manifest.cfg = R.cfg;
end
