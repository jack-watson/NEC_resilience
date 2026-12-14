function [root, folders] = necPaths(opts)
%NECPATHS  NEC code folders on the MATLAB path, and the repository root.
%
%   root = NECPATHS() adds the code folders of this repository (the folder
%   that holds this file) to the top of the MATLAB path and returns the
%   repository root. It replaces addpath(genpath(cd)), which depended on
%   the current folder and also added .git, data, results and every
%   subfolder of the DomiRank port.
%
%   [root, folders] = NECPATHS(Add=false) returns the root and the folders
%   without changing the path, e.g. for matlab.unittest.fixtures.PathFixture.
%
%   NECPATHS(Provenance=true) also adds provenance/, the code that builds the
%   graph versions in data/; it is otherwise kept off the analysis path.
%
%   Options (default in brackets):
%     Add         [true] add the folders to the MATLAB path
%     Provenance  [false] include provenance/
%
% OUTPUT
%   root     string scalar, the absolute path of the repository root
%   folders  1-by-F string row: root, then the code folders below that
%            exist, in path order
%
% FOLDERS, in path order (Rev2 Code Blueprint, decision D31)
%   (root)        entry points (NEC_main.m, NEC_runExperiments.m,
%                 NEC_runTests.m, NEC_release.m, runPEGStationMetrics.m)
%                 and this function
%   config        settings (necConfig) and labels (necNames)
%   pipeline      step sequence and run storage
%   network       graph, layers and representations
%   demand        trip demand (gravity model)
%   metrics       station metrics and orders
%   stress        removal-and-restoration sequences
%   scores        resilience scores and lens comparisons
%   outputs       tables and figures from saved runs (tracker rows 22, 34)
%   outputs/inspection  figures that inspect the Rev2 analysis components
%                 (comments 3-6), drawn by makeOutputs(..., Inspection=true)
%                 (tracker row 34)
%   plotting      drawing helpers
%   external/DomiRank   the DomiRank port: its functions are the package
%                 +domirank, called as domirank.<name> (tracker row 31)
% Folders that do not exist are skipped. Never added: tests, data,
% results, docs and .git. The files of simulation/ and utilities/, which nothing
% called, were retired in tracker rows 37-39 (D48), and the Rev1
% gravity-sensitivity scripts of sensitivity/ once output functions drew
% Supplementary Figs. 5-7 (tracker row 54; the sweep itself is kept as a
% test fixture, tests/fixtures/gravityMdlSensitivity.m).
%
% See also NECCONFIG, RUNPIPELINE.

arguments
    opts.Add (1,1) logical = true
    opts.Provenance (1,1) logical = false
end

% The root is the folder of this file; the code folders, in path order
root = string(fileparts(mfilename("fullpath")));
names = ["config", "pipeline", "network", "demand", "metrics", "stress", ...
    "scores", "outputs", fullfile("outputs", "inspection"), "plotting", ...
    fullfile("external", "DomiRank")];
if opts.Provenance
    names(end + 1) = "provenance";
end
% Absolute paths, keeping only the folders that exist
folders = [root, fullfile(root, names)];
folders = folders(isfolder(folders));

if opts.Add
    % addpath puts the first folder of the list at the top of the path.
    addpath(char(strjoin(folders, pathsep)));
end
end
