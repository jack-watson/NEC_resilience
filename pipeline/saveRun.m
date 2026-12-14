function manifest = saveRun(R, opts)
%SAVERUN  Write the run state R and its manifest to a folder of its own.
%
%   manifest = SAVERUN(R) writes R to <results>/<run id>/run.mat (MAT-file
%   version 7.3) and its manifest to <results>/<run id>/manifest.json.
%   <run id> is the preset and the time, e.g. rev1_20261105T190512;
%   <results> is R.cfg.paths.results, taken from the repository root
%   unless it is an absolute path ("results" in both presets; results/<set>
%   for the experiment runner's runs). A field R.manifest is left out of
%   run.mat, since the manifest describes run.mat. Outputs (tables,
%   figures, the numbers registry) read saved runs only, so any of them
%   can be redrawn without rerunning the analysis.
%
%   manifest = SAVERUN(R, RunId=id) names the folder <id> instead (the
%   experiment runner names it after the configuration).
%
%   The manifest (runManifest.m) records the git commit, MATLAB version,
%   seeds, run time and the SHA-256 of run.mat and of the graph file.
%
% INPUT
%   R         run state of runPipeline.m or NEC_main.m; runManifest.m reads
%             R.cfg, R.net.file and R.timings.total
%   RunId     [""] name of the run folder; "" gives <preset>_<time>
%
% OUTPUT
%   manifest  the struct of runManifest.m, as written to manifest.json
%
%   An existing run folder is the error saveRun:exists; nothing is
%   overwritten.
%
% See also RUNMANIFEST, LOADRUN, RUNPIPELINE.

arguments
    R (1,1) struct
    opts.RunId (1,1) string = ""
end

% Run folder <results>/<run id>, which must not exist yet
root = necPaths(Add=false);
runId = opts.RunId;
if runId == ""
    runId = string(R.cfg.preset) + "_" + string(datetime("now", "Format", "yyyyMMdd'T'HHmmss"));
end
results = string(R.cfg.paths.results);
if isempty(regexp(char(results), '^([A-Za-z]:[\\/]|[\\/])', 'once'))
    results = fullfile(root, results);   % relative to the repository root
end
runDir = fullfile(results, runId);
if isfolder(runDir)
    error("saveRun:exists", "Run folder already exists: %s", runDir);
end
mkdir(runDir);

% R without its manifest, then the manifest, which records run.mat's
% SHA-256 and so comes after it
if isfield(R, "manifest")
    R = rmfield(R, "manifest");
end
save(fullfile(runDir, "run.mat"), "R", "-v7.3");
manifest = runManifest(R, runDir, runId);
fid = fopen(fullfile(runDir, "manifest.json"), "w");
fprintf(fid, "%s\n", jsonencode(manifest, PrettyPrint=true));
fclose(fid);
end
