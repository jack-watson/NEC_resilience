function [R, manifest] = loadRun(runDir)
%LOADRUN  Read a run saved by saveRun.
%
%   [R, manifest] = LOADRUN(runDir) returns the run state R from
%   runDir/run.mat and the manifest from runDir/manifest.json, after
%   checking run.mat against the SHA-256 the manifest records. A runDir
%   that names no folder is taken from results/ of the repository: a run
%   id, or <set>/<id> for a run of the experiment runner.
%
% INPUT
%   runDir    run folder or run id: character vector or string scalar
%
% OUTPUT
%   R         the run state as saveRun.m saved it, with the manifest added
%             as R.manifest
%   manifest  struct decoded from manifest.json (runManifest.m). Inf and
%             NaN settings, written as null, come back as [] (as NaN within
%             a numeric array). It also holds loadedFrom, the absolute path
%             of the folder read, which manifest.json does not: the
%             outputs of the run go there (outputFolder.m; tracker row 40)
%
%   Errors: loadRun:noRun when no such run folder exists; loadRun:checksum
%   when the SHA-256 of run.mat differs from the manifest's.
%
% See also SAVERUN, RUNMANIFEST, RUNSET.

% A name that is not a folder is looked up in results/ of the repository
runDir = string(runDir);
if ~isfolder(runDir)
    root = necPaths(Add=false);
    cand = fullfile(root, "results", runDir);
    if isfolder(cand)
        runDir = cand;
    else
        error("loadRun:noRun", "No run folder %s", runDir);
    end
end
% The manifest, and run.mat checked against the SHA-256 it records
manifest = jsondecode(fileread(fullfile(runDir, "manifest.json")));
% The folder read, as an absolute path, beside the manifest's own fields:
% a run copied from another computer (e.g. the cluster) records where it
% was saved, not where it is now
d = dir(fullfile(runDir, "manifest.json"));
manifest.loadedFrom = string(d(1).folder);
file = fullfile(runDir, "run.mat");
if fileSha256(file) ~= string(manifest.files.sha256)
    error("loadRun:checksum", "run.mat in %s does not match its manifest.", runDir);
end
% The run state, with the manifest that saveRun.m leaves out of run.mat
S = load(file, "R");
R = S.R;
R.manifest = manifest;
end
