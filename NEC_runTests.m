function results = NEC_runTests(suite, opts)
%NEC_RUNTESTS  Run the NEC test suites from one command.
%
%   results = NEC_RUNTESTS() runs the unit suite: every test of tests/ and
%   of the DomiRank port (external/DomiRank/tests/test_domirank.m) that is
%   not tagged "Regression". These tests read only files that git tracks
%   (the graph files and tables of data/) or build toy networks, so they
%   run in any copy of the repository, the release included. The one
%   exception: three tests of testTopkDiagnostics.m, a function-based file
%   that cannot carry tags, also read two Rev1 files that git does not
%   track (data/GCC_workspace_24July2026.mat and
%   results/GMRSA_rankShiftTbl.csv) and are skipped, counted as
%   incomplete, where those files are missing, as in the release.
%
%   results = NEC_RUNTESTS(suite) runs one of
%     "unit"        the default, as above
%     "regression"  the tests tagged "Regression", which compare the code
%                   with the Rev1 reference store of tracker row 16
%                   (decision D32: tier 1 bit for bit, tier 2 within 1e-12)
%                   and with saved runs. A test whose store or run is not
%                   found is skipped, and counted as incomplete.
%                   testRev1Regression.m runs the rev1 preset itself (about
%                   40 minutes on the P620), unless the environment
%                   variable NEC_REGRESSION_RUN names a saved run.
%     "all"         both
%
%   results = NEC_RUNTESTS(___, Name=Value) also takes (default in
%   brackets; "" leaves the test's own default):
%     Reference    [""] the Rev1 reference store, NEC_REV1_REFERENCE; the
%                  tests' default is NEC_rev1_reference beside the
%                  repository
%     Rev1Run      [""] a run saved with the rev1 preset (folder or run id
%                  under results/), for testOutputs.m and testRegistry.m:
%                  NEC_OUTPUTS_RUN and NEC_REGISTRY_RUN
%     Rev2Run      [""] the folder of a saved run of the rev2 preset,
%                  NEC_REV2_RUN; the tests' default is
%                  results/rev2_20261106T204838
%     GravityRuns  [""] the folder of the 22 rev1gravity runs (tracker row
%                  35), NEC_REV1GRAVITY_RUNS; default results/rev1gravity
%     Name         [""] only the tests whose name matches this pattern, with
%                  * as wildcard, e.g. "testRunSet/*"
%     Report       [""] a folder for the results table
%                  (tests_<suite>_<time>.csv) and a summary
%                  (tests_<suite>_<time>.txt: commit, MATLAB release,
%                  counts, the tests not passed); "" writes none
%     Verbose      [true] the tests' text output and the summary
%   The variables are set for this call only and restored after it, as are
%   the MATLAB path and the current folder.
%
% OUTPUT  results, the matlab.unittest.TestResult array; table(results)
%   lists every test with its duration. The summary printed (and written
%   with Report) counts the tests passed, failed and incomplete, and names
%   every test not passed.
%
%   From a fresh session, as tracker row 43 runs it:
%     matlab -batch "cd('<repository>'); r = NEC_runTests('all', Report='results/tests'); exit(any([r.Failed]))"
%
% See also NEC_MAIN, NEC_RUNEXPERIMENTS, NEC_RELEASE, RUNTESTS.

arguments
    suite (1,1) string {mustBeMember(suite, ["unit", "regression", "all"])} = "unit"
    opts.Reference (1,1) string = ""
    opts.Rev1Run (1,1) string = ""
    opts.Rev2Run (1,1) string = ""
    opts.GravityRuns (1,1) string = ""
    opts.Name (1,1) string = ""
    opts.Report (1,1) string = ""
    opts.Verbose (1,1) logical = true
end
import matlab.unittest.TestSuite
import matlab.unittest.TestRunner
import matlab.unittest.selectors.HasTag
import matlab.unittest.selectors.HasName
import matlab.unittest.constraints.Matches

root = string(fileparts(mfilename("fullpath")));

% The path and the current folder come back as they were, whatever a test
% does (the DomiRank port's test adds its folder and leaves it)
oldPath = path;
oldFolder = pwd;
restorePath = onCleanup(@() path(oldPath));
restoreFolder = onCleanup(@() cd(oldFolder));
necPaths();

% The environment variables the tests read, set for this call only
given = struct("NEC_REV1_REFERENCE", opts.Reference, "NEC_OUTPUTS_RUN", opts.Rev1Run, ...
    "NEC_REGISTRY_RUN", opts.Rev1Run, "NEC_REV2_RUN", opts.Rev2Run, ...
    "NEC_REV1GRAVITY_RUNS", opts.GravityRuns);
restoreEnv = local_setenv(given); %#ok<NASGU>

% The suite: tests/ and the DomiRank port's tests, then the selection
suiteAll = [TestSuite.fromFolder(char(fullfile(root, "tests"))), ...
    TestSuite.fromFolder(char(fullfile(root, "external", "DomiRank", "tests")))];
switch suite
    case "unit"
        s = suiteAll.selectIf(~HasTag("Regression"));
    case "regression"
        s = suiteAll.selectIf(HasTag("Regression"));
    otherwise
        s = suiteAll;
end
if strlength(opts.Name) > 0
    pattern = "^" + string(regexptranslate("wildcard", char(opts.Name))) + "$";
    s = s.selectIf(HasName(Matches(pattern)));
end
if isempty(s)
    error("NEC_runTests:empty", "No test of the %s suite matches the selection.", suite);
end

% Run, with or without the text output
if opts.Verbose
    runner = TestRunner.withTextOutput;
else
    runner = TestRunner.withNoPlugins;
end
t0 = tic;
results = runner.run(s);
minutes = toc(t0) / 60;

% Summary, printed and, with Report, written beside the results table
lines = local_summary(results, suite, root, minutes);
if opts.Verbose
    fprintf("%s\n", lines);
end
if strlength(opts.Report) > 0
    folder = opts.Report;
    if isempty(regexp(char(folder), '^([A-Za-z]:[\\/]|[\\/])', 'once'))
        folder = fullfile(root, folder);
    end
    if ~isfolder(folder)
        mkdir(folder);
    end
    stem = fullfile(folder, "tests_" + suite + "_" + string(datetime("now", "Format", "yyyyMMdd'T'HHmmss")));
    T = table(results);
    T.Details = [];
    writetable(T, stem + ".csv");
    writelines(lines, stem + ".txt");
end
end


function lines = local_summary(results, suite, root, minutes)
%LOCAL_SUMMARY  Lines of the summary of a test run.
%   lines = LOCAL_SUMMARY(results, suite, root, minutes) gives the suite,
%   the commit of the repository at root, the MATLAB release, the counts of
%   tests passed, failed and incomplete, the run time in minutes and the
%   name of every test not passed, with the first line of its diagnostic.
commit = "unknown";
try
    [st, out] = system(sprintf('git -C "%s" rev-parse --short HEAD', root));
    if st == 0
        commit = strtrim(string(out));
    end
catch
end
lines = [sprintf("NEC_runTests %s: %d tests, %d passed, %d failed, %d incomplete, %.1f min", ...
    suite, numel(results), nnz([results.Passed]), nnz([results.Failed]), ...
    nnz([results.Incomplete]), minutes); ...
    sprintf("repository %s at %s; MATLAB %s; %s", root, commit, version, ...
    string(datetime("now", "Format", "yyyy-MM-dd HH:mm:ss")))];
for r = results(:).'
    if r.Passed
        continue
    end
    state = "failed";
    if r.Incomplete
        state = "incomplete";
    end
    first = "";
    try
        rep = string(r.Details.DiagnosticRecord(1).Report);
        rep = strtrim(splitlines(rep));
        rep = rep(rep ~= "" & ~startsWith(rep, "=") & ~startsWith(rep, "-"));
        first = rep(min(2, numel(rep)));
    catch
    end
    lines(end + 1, 1) = sprintf("  %s: %s  %s", state, r.Name, first); %#ok<AGROW>
end
end


function c = local_setenv(given)
%LOCAL_SETENV  Set the environment variables given, for the caller only.
%   c = LOCAL_SETENV(given) sets each field of the struct given whose value
%   is not "" as an environment variable and returns an onCleanup object
%   that restores the earlier values when it is cleared.
names = strings(1, 0);
old = strings(1, 0);
for n = string(fieldnames(given)).'
    if strlength(given.(n)) > 0
        names(end + 1) = n; %#ok<AGROW>
        old(end + 1) = string(getenv(n)); %#ok<AGROW>
        setenv(n, given.(n));
    end
end
c = onCleanup(@() local_restoreEnv(names, old));
end


function local_restoreEnv(names, old)
%LOCAL_RESTOREENV  Set each environment variable names(i) back to old(i).
for i = 1:numel(names)
    setenv(names(i), old(i));
end
end
