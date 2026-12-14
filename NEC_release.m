function info = NEC_release(opts)
%NEC_RELEASE  Build the NEC release from a clean export of a commit, with checks.
%
%   info = NEC_RELEASE() builds a check release of the commit HEAD. It
%   exports the commit with git archive into a temporary folder, so that
%   the release holds only committed files as committed; keeps the files
%   that config/release.csv includes; checks them; copies the release
%   folder to results/release/<version>/ with a zip archive and a manifest;
%   and then runs the unit tests and the dependency analysis on the
%   temporary copy in a MATLAB session started for it from MATLAB's default
%   path. Nothing in the repository is changed or deleted. The checks:
%     files         every file of the commit matches a rule of
%                   config/release.csv (pattern, include or exclude, reason;
%                   the first matching rule counts; * matches within a
%                   folder, ** across folders, ? one character); a file
%                   that matches none stops the build
%     documents     no file of the release is a manuscript, letter or review
%                   record: no .doc(x), .pdf, .tex, .bib or .ppt(x) file
%                   (the macro file of the frozen numbers registry,
%                   registry/*.tex, excepted: tracker row 56),
%                   and, outside the code and data/, no file name with
%                   "review", "response", "rebuttal", "tracker", "ledger",
%                   "blueprint", "manuscript", "supplement" or "cover
%                   letter"; mentions of the reviewers in code comments are
%                   counted, not refused
%     third party   every component of config/thirdParty.csv is in the
%                   release, and its status is "licensed" or "granted"
%                   (the DomiRank port was "pending" under decision D51
%                   and is "licensed" since D83)
%     tests         NEC_runTests("unit") passes on the release
%     dependencies  matlab.codetools.requiredFilesAndProducts finds every
%                   file the code needs inside the release, and the
%                   products it names, by folder and with its certainty,
%                   are those of DEPENDENCIES.md; the list computed is
%                   written beside the release, ready to commit when the
%                   code's needs change
%     metadata      README.md, LICENSE, CITATION.cff and data/LICENSE.md are
%                   in the release
%   A check build reports a failed check as a warning; a public build stops
%   at it (NEC_release:public).
%
%   info = NEC_RELEASE(Name=Value) takes (default in brackets)
%     Commit    ["HEAD"] the commit or tag to export
%     Version   [""] the release's label; "" takes the commit's tag when it
%               has one, else "check-<short commit>"
%     Output    ["results/release"] the folder of the builds, from the
%               repository root unless absolute; a build goes to
%               <Output>/<Version>/, which must not exist
%     Public    [false] a build for publication (tracker row 73): the
%               working tree must have no uncommitted change, the commit a
%               tag, and every check must pass
%     RunTests  [true] run the tests and the dependency analysis (about 15
%               minutes on the P620); a public build always does
%     Results   [""] a folder of frozen result tables (tracker row 56) to
%               add to the release as results/frozen/
%     Mode      ["build"] "session" is the step that runs in the new MATLAB
%               session, from the copy: the tests and the dependency
%               analysis, written to Output; not for direct use
%
% OUTPUT  info, a struct: version, commit, public, folder (the release
%   tree), zip, files (table: path, bytes, sha256), excluded (table: path,
%   reason), checks (table: check, passed, message), thirdParty (the
%   register), reviewerMentions, tests (passed, failed, incomplete) and
%   products (table: product, version, certain, folders). Beside the zip the build
%   writes manifest.csv (path, bytes, SHA-256 of every file), excluded.csv,
%   checks.csv, release_info.json, DEPENDENCIES.md (as computed), the test
%   report (tests/) and the log of the MATLAB session (session.log).
%
%   Errors: NEC_release:git (a git command failed), NEC_release:exists (the
%   build folder exists), NEC_release:unclassified (a file matches no rule),
%   NEC_release:public (a public build failed a check).
%
%   Example
%     info = NEC_release();                      % check build of HEAD
%     info = NEC_release(Commit="v2.0.0", Public=true, Results="results/frozen");
%
% See also NEC_RUNTESTS, NEC_MAIN, NEC_RUNEXPERIMENTS.

arguments
    opts.Commit (1,1) string = "HEAD"
    opts.Version (1,1) string = ""
    opts.Output (1,1) string = "results/release"
    opts.Public (1,1) logical = false
    opts.RunTests (1,1) logical = true
    opts.Results (1,1) string = ""
    opts.Mode (1,1) string {mustBeMember(opts.Mode, ["build", "session"])} = "build"
end

root = necPaths();
if opts.Mode == "session"
    info = local_session(root, opts.Output);
    return
end
outRoot = local_abs(root, opts.Output);

% --- The commit, its tag, the label and the build folder -----------------
commit = local_git(root, "rev-parse --verify """ + opts.Commit + "^{commit}""");
short = extractBefore(commit, 8);
[tagStatus, tag] = local_gitTry(root, "describe --tags --exact-match " + commit);
if strlength(opts.Version) > 0
    label = opts.Version;
elseif tagStatus == 0
    label = tag;
else
    label = "check-" + short;
end
buildDir = fullfile(outRoot, label);
if isfolder(buildDir)
    error("NEC_release:exists", "The build folder %s exists; name another Version or Output.", buildDir);
end
treeName = "NEC_resilience_" + label;
fprintf("NEC_release: %s (commit %s) into %s\n", label, short, buildDir);
checks = table('Size', [0 3], 'VariableTypes', ["string", "logical", "string"], ...
    'VariableNames', ["check", "passed", "message"]);

% A public build needs a working tree without uncommitted changes and a tag
dirty = local_git(root, "status --porcelain --untracked-files=no");
checks(end + 1, :) = {"clean tree", strlength(dirty) == 0, ...
    local_ifText(strlength(dirty) == 0, "", "uncommitted changes: " + replace(dirty, newline, "; "))};
checks(end + 1, :) = {"tag", tagStatus == 0, local_ifText(tagStatus == 0, tag, "the commit has no tag")};

% --- Export the commit (git archive) into a temporary folder ------------
% The release is assembled outside the repository and copied into the
% build folder when complete, so nothing in the repository is deleted
work = string(tempname);
mkdir(work);
cleanup = onCleanup(@() rmdir(work, "s"));
tree = fullfile(work, treeName);
tmpZip = fullfile(work, "export.zip");
local_git(root, sprintf('archive --format=zip --output="%s" %s', tmpZip, commit));
unzip(tmpZip, tree);
delete(tmpZip);
tracked = strtrim(splitlines(local_git(root, "-c core.quotepath=off ls-tree -r --name-only " + commit)));
tracked = tracked(tracked ~= "");

% --- Files: every tracked file classified by config/release.csv ----------
rules = readtable(fullfile(tree, "config", "release.csv"), "TextType", "string", ...
    "Delimiter", ",", "VariableNamingRule", "preserve");
regex = strings(height(rules), 1);
for k = 1:height(rules)
    regex(k) = local_globRegex(rules.pattern(k));
end
rule = zeros(numel(tracked), 1);
for i = 1:numel(tracked)
    for k = 1:numel(regex)
        if ~isempty(regexp(char(tracked(i)), char(regex(k)), "once"))
            rule(i) = k;
            break
        end
    end
end
if any(rule == 0)
    error("NEC_release:unclassified", "No rule of config/release.csv matches: %s.", ...
        strjoin(tracked(rule == 0), ", "));
end
out = rules.action(rule) == "exclude";
excluded = table(tracked(out), rules.reason(rule(out)), 'VariableNames', ["path", "reason"]);
for f = excluded.path.'
    delete(fullfile(tree, f));
end
local_removeEmptyFolders(tree);
checks(end + 1, :) = {"files", true, sprintf("%d of %d tracked files in the release, %d excluded", ...
    nnz(~out), numel(tracked), nnz(out))};

% Frozen result tables (tracker row 56), copied in as results/frozen/
if strlength(opts.Results) > 0
    copyfile(local_abs(root, opts.Results), fullfile(tree, "results", "frozen"));
end

% --- Documents: no manuscript, letter or review record -------------------
% (file types of documents anywhere; names of review records among the
% files that are neither code nor data)
files = local_files(tree);
[~, names, ext] = fileparts(files);
badExt = ismember(lower(ext), [".doc", ".docx", ".pdf", ".tex", ".bib", ".ppt", ".pptx"]) & ...
    ~(lower(ext) == ".tex" & startsWith(files, "registry/"));   % the registry's macros (row 56)
badName = ~ismember(lower(ext), [".m", ".mat"]) & ~startsWith(files, "data/") & ...
    contains(lower(names), ["review", "response", "rebuttal", "tracker", "ledger", ...
    "blueprint", "manuscript", "supplement", "cover_letter", "cover letter"]);
bad = files(badExt | badName);
checks(end + 1, :) = {"documents", isempty(bad), ...
    local_ifText(isempty(bad), "none", "review documents: " + strjoin(bad, ", "))};
mentions = 0;
for f = files(ismember(lower(ext), [".m", ".md", ".txt", ".csv", ".json", ".cff"])).'
    mentions = mentions + numel(regexp(fileread(fullfile(tree, f)), 'Reviewer \d', 'match'));
end

% --- Metadata files ---------------------------------------------------------
meta = ["README.md", "LICENSE", "CITATION.cff", "data/LICENSE.md"];
missingMeta = meta(~ismember(meta, files));
checks(end + 1, :) = {"metadata", isempty(missingMeta), ...
    local_ifText(isempty(missingMeta), strjoin(meta, ", "), "missing: " + strjoin(missingMeta, ", "))};

% --- Third-party components (decisions D51 and D83) ------------------------
tp = readtable(fullfile(tree, "config", "thirdParty.csv"), "TextType", "string", ...
    "Delimiter", ",", "VariableNamingRule", "preserve");
inRelease = false(height(tp), 1);
for k = 1:height(tp)
    inRelease(k) = any(files == tp.path(k) | startsWith(files, tp.path(k) + "/"));
end
okStatus = ismember(tp.status, ["licensed", "granted"]);
msg = strjoin(tp.component + " (" + tp.status + ")", "; ");
if ~all(okStatus)
    msg = "not cleared for publication: " + strjoin(tp.component(~okStatus) + " (" + tp.status(~okStatus) + ")", "; ");
end
if ~all(inRelease)
    msg = msg + "; not in the release: " + strjoin(tp.path(~inRelease), ", ");
end
checks(end + 1, :) = {"third party", all(inRelease) && all(okStatus), msg};

% --- Manifest, release folder and archive (before any test runs) ---------
bytes = zeros(numel(files), 1);
sha = strings(numel(files), 1);
for i = 1:numel(files)
    d = dir(fullfile(tree, files(i)));
    bytes(i) = d.bytes;
    sha(i) = fileSha256(fullfile(tree, files(i)));
end
manifest = table(files, bytes, sha, 'VariableNames', ["path", "bytes", "sha256"]);
mkdir(buildDir);
copyfile(tree, fullfile(buildDir, treeName));
writetable(manifest, fullfile(buildDir, "manifest.csv"));
writetable(excluded, fullfile(buildDir, "excluded.csv"));
zipFile = fullfile(buildDir, treeName + ".zip");
zip(zipFile, treeName, work);

% --- Tests and dependencies in a new MATLAB session --------------------------
tests = struct("passed", NaN, "failed", NaN, "incomplete", NaN);
products = table();
if opts.RunTests || opts.Public
    [tests, products, outside, logFile] = local_runSession(tree, buildDir);
    if isnan(tests.passed)
        msg = "no result from the MATLAB session; see " + logFile;
    else
        msg = sprintf("unit tests: %d passed, %d failed, %d incomplete (log %s)", ...
            tests.passed, tests.failed, tests.incomplete, logFile);
    end
    checks(end + 1, :) = {"tests", tests.failed == 0 && tests.passed > 0, msg};
    if ismember("product", string(products.Properties.VariableNames))
        committed = local_readDependencies(fullfile(tree, "DEPENDENCIES.md"));
        computed = local_writeDependencies(products, fullfile(buildDir, "DEPENDENCIES.md"), commit);
        same = isequal(sort(committed), sort(computed)) && ~isempty(computed);
        msg = sprintf("%d products; no file needed from outside the release", height(products));
        if ~isempty(outside)
            msg = "files needed from outside the release: " + strjoin(outside, ", ");
        end
        if ~same
            msg = msg + "; DEPENDENCIES.md differs from the list computed in " + ...
                fullfile(buildDir, "DEPENDENCIES.md");
        end
        checks(end + 1, :) = {"dependencies", isempty(outside) && same, msg};
    else
        checks(end + 1, :) = {"dependencies", false, "no result from the MATLAB session; see " + logFile};
    end
else
    checks(end + 1, :) = {"tests", false, "not run (RunTests=false)"};
end

% --- Outcome ------------------------------------------------------------------
writetable(checks, fullfile(buildDir, "checks.csv"));
info = struct("version", label, "commit", commit, "public", opts.Public, ...
    "folder", fullfile(buildDir, treeName), "zip", zipFile, "files", manifest, ...
    "excluded", excluded, "checks", checks, "thirdParty", tp, "reviewerMentions", mentions, ...
    "tests", tests, "products", products, "matlab", string(version("-release")), ...
    "built", string(datetime("now", "Format", "yyyy-MM-dd HH:mm:ss")));
j = info;
j.files = numel(files);
j.excluded = height(excluded);
writelines(jsonencode(j, "PrettyPrint", true), fullfile(buildDir, "release_info.json"));
fprintf("NEC_release: %d files, %d excluded, %d mentions of a reviewer in comments; checks:\n", ...
    numel(files), height(excluded), mentions);
for i = 1:height(checks)
    fprintf("  %-13s %-7s %s\n", checks.check(i), local_ifText(checks.passed(i), "passed", "FAILED"), ...
        checks.message(i));
end
failed = checks(~checks.passed, :);
if ~isempty(failed)
    if opts.Public
        error("NEC_release:public", "The public build failed: %s.", strjoin(failed.check, ", "));
    end
    warning("NEC_release:check", "A check build: %d check(s) would stop a public build (%s).", ...
        height(failed), strjoin(failed.check, ", "));
end
clear cleanup
end


function [tests, products, outside, logFile] = local_runSession(tree, buildDir)
%LOCAL_RUNSESSION  Unit tests and dependencies of the release in a new
%   MATLAB session.
%   [tests, products, outside, logFile] = LOCAL_RUNSESSION(tree, buildDir)
%   starts MATLAB in batch mode on the release tree (a temporary copy,
%   already archived), from the default path, runs NEC_release(Mode=
%   "session") of the release and reads what it wrote to buildDir: the
%   test counts, the products by folder and the files needed from outside
%   the tree. The session's log is buildDir/session.log.
logFile = fullfile(buildDir, "session.log");
stmt = sprintf("restoredefaultpath; cd('%s'); NEC_release(Mode='session', Output='%s');", ...
    replace(tree, "'", "''"), replace(buildDir, "'", "''"));
% On Windows the line starts with cd, not a quote, so that cmd.exe keeps
% the quotes around the paths with spaces
if ispc
    cmd = sprintf('cd /d "%s" && matlab.exe -batch "%s" -logfile "%s"', ...
        fullfile(matlabroot, "bin"), stmt, logFile);
else
    cmd = sprintf('"%s" -batch "%s" -logfile "%s"', fullfile(matlabroot, "bin", "matlab"), stmt, logFile);
end
fprintf("NEC_release: unit tests and dependencies in a new MATLAB session (log %s)\n", logFile);
system(cmd);
tests = struct("passed", NaN, "failed", NaN, "incomplete", NaN);
countsFile = fullfile(buildDir, "session_tests.txt");
if isfile(countsFile)
    c = str2double(split(strtrim(fileread(countsFile)), ","));
    tests = struct("passed", c(1), "failed", c(2), "incomplete", c(3));
end
products = table();
outside = strings(0, 1);
if isfile(fullfile(buildDir, "session_products.csv"))
    products = readtable(fullfile(buildDir, "session_products.csv"), "TextType", "string");
    if ismember("certain", string(products.Properties.VariableNames)) && ~islogical(products.certain)
        products.certain = ismember(lower(string(products.certain)), ["1", "true"]);
    end
end
if isfile(fullfile(buildDir, "session_outside.txt"))
    outside = readlines(fullfile(buildDir, "session_outside.txt"));
    outside = outside(outside ~= "");
end
end


function info = local_session(root, outDir)
%LOCAL_SESSION  The step of NEC_release that runs in the new MATLAB session.
%   info = LOCAL_SESSION(root, outDir) runs NEC_runTests("unit") on the
%   release copy at root, writing its report to outDir/tests and the
%   counts to outDir/session_tests.txt, then the dependency analysis of
%   each folder: outDir/session_products.csv (product, version, certain,
%   folders) and outDir/session_outside.txt (files needed from outside
%   root).
r = NEC_runTests("unit", Report=fullfile(outDir, "tests"));
writelines(sprintf("%d,%d,%d", nnz([r.Passed]), nnz([r.Failed]), nnz([r.Incomplete])), ...
    fullfile(outDir, "session_tests.txt"));
% Dependencies, folder by folder: the products each folder's files need,
% and any file they need from outside the release
groups = ["(root)", "config", "pipeline", "network", "demand", "metrics", "stress", "scores", ...
    "outputs", "outputs/inspection", "plotting", "provenance", "tests", "tests/fixtures", "external/DomiRank"];
necPaths(Provenance=true);
names = strings(0, 1);
vers = strings(0, 1);
certain = false(0, 1);
folders = strings(0, 1);
outside = strings(0, 1);
for g = groups
    if g == "(root)"
        d = dir(fullfile(root, "*.m"));
    elseif g == "external/DomiRank"
        d = dir(fullfile(root, g, "**", "*.m"));
    else
        d = dir(fullfile(root, g, "*.m"));
    end
    if isempty(d)
        continue
    end
    f = string(fullfile({d.folder}, {d.name}));
    [needed, pl] = matlab.codetools.requiredFilesAndProducts(cellstr(f));
    needed = string(needed);
    outside = [outside; needed(~startsWith(needed, root))]; %#ok<AGROW>
    for p = pl
        k = find(names == string(p.Name), 1);
        if isempty(k)
            names(end + 1, 1) = string(p.Name); %#ok<AGROW>
            vers(end + 1, 1) = string(p.Version); %#ok<AGROW>
            certain(end + 1, 1) = p.Certain; %#ok<AGROW>
            folders(end + 1, 1) = g; %#ok<AGROW>
        else
            certain(k) = certain(k) || p.Certain;
            folders(k) = folders(k) + "; " + g;
        end
    end
end
products = table(names, vers, certain, folders, 'VariableNames', ["product", "version", "certain", "folders"]);
writetable(products, fullfile(outDir, "session_products.csv"));
writelines(unique(outside), fullfile(outDir, "session_outside.txt"));
info = struct("tests", r, "products", products, "outside", unique(outside));
end


function pairs = local_writeDependencies(products, file, commit)
%LOCAL_WRITEDEPENDENCIES  DEPENDENCIES.md from the computed products.
%   pairs = LOCAL_WRITEDEPENDENCIES(products, file, commit) writes the
%   table of products (product, version, certain, folders) as the markdown
%   file that the repository keeps, and returns its "product | certain |
%   folders" rows for comparison with the committed file. A product the
%   analysis names without certainty (Certain false in every folder) is
%   one whose function shares its name with a variable or function of the
%   code; the file says so, and such products are not requirements.
yesNo = ["no", "yes"];
lines = ["# MATLAB products the NEC code needs", "", ...
    "Computed by `NEC_release.m` with `matlab.codetools.requiredFilesAndProducts`, folder by folder, " + ...
    "from commit " + extractBefore(commit, 8) + " in MATLAB R" + string(version("-release")) + ...
    ". The version column is the release the analysis was checked in; the code runs in MATLAB R2024b " + ...
    "(the Explorer cluster) and R2025a (the workstation of the analysis).", "", ...
    "A product marked ""no"" under Certain is named only because a variable or function of the code " + ...
    "shares its name with a function of that product; such a product is not needed.", "", ...
    "| Product | Version checked | Certain | Folders whose files name it |", "| --- | --- | --- | --- |"];
yn = yesNo(1 + products.certain);   % a row, as yesNo is: one entry per product
pairs = products.product + " | " + yn(:) + " | " + products.folders;
for i = 1:height(products)
    lines(end + 1) = "| " + products.product(i) + " | " + products.version(i) + " | " + ...
        yesNo(1 + products.certain(i)) + " | " + products.folders(i) + " |"; %#ok<AGROW>
end
writelines(lines, file);
end


function pairs = local_readDependencies(file)
%LOCAL_READDEPENDENCIES  The "product | certain | folders" rows of a
%   DEPENDENCIES.md.
%   pairs = LOCAL_READDEPENDENCIES(file) reads the table rows of the file
%   (empty when it does not exist); other lines are not compared.
pairs = strings(0, 1);
if ~isfile(file)
    return
end
for l = readlines(file).'
    c = strtrim(split(l, "|"));
    if numel(c) == 6 && c(2) ~= "Product" && ~startsWith(c(2), "---")
        pairs(end + 1, 1) = c(2) + " | " + c(4) + " | " + c(5); %#ok<AGROW>
    end
end
end


function r = local_globRegex(p)
%LOCAL_GLOBREGEX  A pattern of config/release.csv as an anchored regular
%   expression: ** any characters, * any characters but "/", ? one.
r = regexprep(p, "([.+()^$|{}\[\]\\])", "\\$1");
r = replace(r, "**", char(1));
r = replace(r, "*", "[^/]*");
r = replace(r, "?", "[^/]");
r = replace(r, char(1), ".*");
r = "^" + r + "$";
end


function f = local_files(tree)
%LOCAL_FILES  Every file below tree, as paths relative to it with "/".
d = dir(fullfile(tree, "**", "*"));
d = d(~[d.isdir]);
f = string(fullfile({d.folder}, {d.name})).';
f = replace(erase(f, tree + filesep), filesep, "/");
f = sort(f);
end


function local_removeEmptyFolders(tree)
%LOCAL_REMOVEEMPTYFOLDERS  Remove the folders below tree left empty by
%   the excluded files, deepest first.
d = dir(fullfile(tree, "**"));
d = d([d.isdir] & ~ismember({d.name}, {'.', '..'}));
p = string(fullfile({d.folder}, {d.name}));
[~, o] = sort(strlength(p), "descend");
for q = p(o)
    if isfolder(q) && numel(dir(q)) == 2
        rmdir(q);
    end
end
end


function out = local_git(root, args)
%LOCAL_GIT  Output of a git command in the repository at root; an error
%   NEC_release:git when it fails.
[st, out] = local_gitTry(root, args);
if st ~= 0
    error("NEC_release:git", "git %s failed: %s", args, out);
end
end


function [st, out] = local_gitTry(root, args)
%LOCAL_GITTRY  Status and trimmed output of a git command at root.
[st, out] = system(sprintf('git -C "%s" %s', root, args));
out = strtrim(string(out));
end


function p = local_abs(root, p)
%LOCAL_ABS  A path from the repository root unless already absolute.
if isempty(regexp(char(p), '^([A-Za-z]:[\\/]|[\\/])', 'once'))
    p = fullfile(root, p);
end
end


function t = local_ifText(cond, a, b)
%LOCAL_IFTEXT  a when cond is true, else b ("" when b is not given).
if nargin < 3
    b = "";
end
if cond
    t = a;
else
    t = b;
end
end
