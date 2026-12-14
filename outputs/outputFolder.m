function folder = outputFolder(R, kind)
%OUTPUTFOLDER  Folder of a run's tables or figures.
%
%   folder = OUTPUTFOLDER(R, kind) is <run folder>/<kind>, where <run
%   folder> is the folder the run was read from (R.manifest.loadedFrom,
%   loadRun.m) for a run read from disk, else the folder saveRun.m
%   recorded (R.manifest.runDir) for a run just saved, and
%   <repository>/results/unsaved/<kind> for a run that was not saved. The
%   folder is not created here. A run moved or copied since it was saved
%   (e.g. from the cluster to results/cluster_explorer/) thus gets its
%   outputs where it now is (tracker row 40; before, the folder of the
%   computer that saved it).
%
% INPUT
%   R       run state (runPipeline.m, loadRun.m)
%   kind    "figures" or "tables"
%
% OUTPUT
%   folder  the folder, a string scalar
%
% See also MAKEOUTPUTS, SAVEFIGUREFILES, SAVERUN.

arguments
    R (1,1) struct
    kind (1,1) string {mustBeMember(kind, ["figures", "tables"])}
end

% The folder the run was read from (loadRun.m), else the run folder that
% saveRun.m recorded, else results/unsaved/
if isfield(R, "manifest") && isfield(R.manifest, "loadedFrom") && strlength(string(R.manifest.loadedFrom)) > 0
    folder = fullfile(string(R.manifest.loadedFrom), kind);
elseif isfield(R, "manifest") && isfield(R.manifest, "runDir") && strlength(string(R.manifest.runDir)) > 0
    folder = fullfile(string(R.manifest.runDir), kind);
else
    folder = fullfile(necPaths(Add=false), "results", "unsaved", kind);
end
end
