classdef testRegistry < matlab.unittest.TestCase
%TESTREGISTRY  The numbers registry: its files, writeRegistry.m and the Rev1 main text (tracker row 36).
%
%   results = runtests("tests/testRegistry.m");
%   table(results)
%
%   registryFiles  config/registry.csv and config/registryAmendments.csv
%                  pass writeRegistry.m's checks; group rev1 holds the
%                  analysis numbers of the Rev1 main text (D46), each with
%                  its printed value, under names of letters only (D47),
%                  with the ten misprints listed below flagged
%   machinery      a registry of a few rows on a run state in memory: the
%                  formats (decimals, signed decimals, integers with and
%                  without commas, words), the four statuses, the CSV and
%                  the macro file (a negative value with a minus sign),
%                  and the errors for a bad name, a duplicate, a failing
%                  expression, an unknown format, a non-integer in an
%                  integer format, an unknown check, a misprint without a
%                  note, a date not written yyyy-MM-dd, a source the call
%                  does not give, a mismatch under Strict and a row added
%                  after the freeze without an amendment (an amendment of
%                  action add admits it; a row added on the day of the
%                  freeze needs none)
%   rev1           group rev1 on the saved Rev1 runs: every row matches
%                  the printed value but the flagged misprints, whose
%                  computed values are those listed below; both files are
%                  written
%   rev2Files      group rev2 (tracker row 52, D61): at least 600 rows,
%                  names of letters only and unique, sources those of
%                  registrySourcesRev2.m, no printed value yet, and the
%                  Rev1 names kept where the quantity is the same
%   newSources     the source kinds of row 52, on toy states: a run set
%                  with its comparison made, struct("S", runs, "C", C), and
%                  graph versions, struct("versions", runs, "A", A)
%   rev2           group rev2 on the analysis runs of rows 44-50 and the
%                  saved Rev1 run (registrySourcesRev2.m): every expression
%                  gives a value, those listed below are the runs', and
%                  every quantity of the frozen registry
%                  (registry/registry_rev2.csv, tracker row 56) prints as
%                  it was frozen, or the amendment log changes or removes
%                  it
%
%   registryFiles and machinery read only files that git tracks and write
%   only to a temporary folder. The rev1 test reads the run saved with the
%   rev1 preset and both performance measures that NEC_REGISTRY_RUN names
%   (or else NEC_OUTPUTS_RUN or NEC_REGRESSION_RUN; no default), and the
%   22 runs of the experiment table's set rev1gravity (results/rev1gravity,
%   or the folder that NEC_REV1GRAVITY_RUNS names; tracker row 35); without
%   them it is skipped. The rev2 test reads the 35 runs of the rev2 set
%   (results/rev2, or the folder that NEC_REV2_RUNS names) and the Rev1 run
%   (NEC_REGISTRY_RUN, else rev1_20261106T195800); without them it is
%   skipped. These two are tagged Regression (tracker row 40). About 2
%   minutes each, most of it reading the runs; a few seconds without them.
%
% See also WRITEREGISTRY, TESTOUTPUTS, TESTGRAVITYREGRESSION.

    properties (SetAccess = private)
        Root   % repository root
    end

    properties (Constant)
        % The computed values of the Rev1 main text's flagged misprints;
        % the registry's notes say what was printed and why
        Misprints = [ ...
            "InterchangesWord", "Eighty-eight"; ...
            "RwbcCorrFailGain", "35.1"; ...
            "RwbcSysRecLoss", "16.4"; ...
            "RwbcSysFailChange", "-0.05"; ...
            "MeasuresAgreeMin", "0.4"; ...
            "GccRwbcCorrFailGain", "36.33"; ...
            "GccRwbcSysFailLoss", "-0.32"; ...
            "GccAllSysFailChangeIntercity", "-0.8"; ...
            "DomirankBestSysFailConn", "15"; ...
            "GravCorrRecConnMin", "0.9193"]
        % Columns of the two files
        Columns = ["group", "name", "section", "quantity", "source", "expression", ...
            "format", "printed", "check", "added", "note"]
        % The sources of group rev2 (registrySourcesRev2.m)
        Rev2Sources = ["rev2", "rev2conf", "rev2grav", "rev2dr", "rev2attr", "rev1"]
        % Values of group rev2 on the analysis runs of rows 44-50 and the
        % saved Rev1 run (tracker row 52)
        Rev2Values = [ ...
            "Stations", "1,641"; "InterchangesWord", "Ninety-six"; "TripsCrossShare", "27.4"; ...
            "RwbcOverlapIsoConn", "53.3"; "RwbcKappaIsoConn", "0.353"; "RwbcCorrRecConn", "0.920"; ...
            "QuadEffRecTrade", "74"; "RobustEffRecTrade", "73"; "LayerEffRecSignChanges", "42"; ...
            "TauEightCrossShare", "19.0"; "BoundRemovedMillions", "178.2"; "GravSpecs", "22"; ...
            "GatewayRankWorst", "7"; "DrWeightedSpearmanConnMedian", "0.976"; "AttrRwbcOverlapJun", "46.7"; ...
            "RevOneRwbcOverlapIsoConn", "46.7"; "RevOneAllCorrFailGainUrban", "159.6"; "RevOneQuadEffRecTrade", "71"]
        AmendmentColumns = ["date", "group", "name", "action", "reason", "by"]
    end

    methods (TestClassSetup)
        function paths(tc)
            % The repository's code folders on the path while the tests run
            import matlab.unittest.fixtures.PathFixture
            root = string(fileparts(fileparts(mfilename("fullpath"))));
            tc.applyFixture(PathFixture(root));
            [~, folders] = necPaths(Add=false);
            tc.applyFixture(PathFixture(folders));
            tc.Root = root;
        end
    end

    methods (Test)
        function registryFiles(tc)
            % The files pass writeRegistry's checks, which run before the
            % sources are read: an empty sources struct fails only there
            tc.verifyError(@() writeRegistry("rev1", struct()), "writeRegistry:source");
            T = testRegistry.readCsv(fullfile(tc.Root, "config", "registry.csv"), tc.Columns);
            r = T(T.group == "rev1", :);
            tc.verifyGreaterThanOrEqual(height(r), 85, "The Rev1 main text quotes about 85 analysis numbers (D46).");
            tc.verifyTrue(all(~cellfun(@isempty, regexp(r.name, '^[A-Z][A-Za-z]*$', 'once'))), ...
                "Names are CamelCase letters only (D47).");
            tc.verifyEqual(numel(unique(r.name)), height(r), "Names are unique within the group.");
            tc.verifyTrue(all(ismember(r.source, ["rev1", "rev1gravity"])));
            tc.verifyTrue(all(ismember(r.check, ["exact", "misprint"])), "Every Rev1 row is checked.");
            tc.verifyTrue(all(r.printed ~= ""), "Every Rev1 row has its printed value.");
            tc.verifyEqual(sort(r.name(r.check == "misprint")), sort(tc.Misprints(:, 1)));
            tc.verifyTrue(all(r.note(r.check == "misprint") ~= ""), "Every misprint has a note.");
            A = testRegistry.readCsv(fullfile(tc.Root, "config", "registryAmendments.csv"), tc.AmendmentColumns);
            tc.verifyClass(A, "table");
        end

        function machinery(tc)
            % writeRegistry on small registries written to a temporary folder
            import matlab.unittest.fixtures.TemporaryFolderFixture
            tmp = string(tc.applyFixture(TemporaryFolderFixture).Folder);
            % A run state in memory and seven rows of group toy, in every
            % format, with the statuses match, misprint and unchecked, and a
            % row of another group under the same name
            R = struct("n", 1659, "x", 0.12345, "k", 91, "h", 112);
            src = struct("toy", R);
            rows = [ ...
                "toy,ToyCount,s,count,toy,R.n,""int,"",""1,659"",exact,2026-11-08,"; ...
                "toy,ToyShare,s,share,toy,100 * R.x,%.1f,12.3,exact,2026-11-08,"; ...
                "toy,ToyWord,s,count in words,toy,R.k,Word,Ninety-one,exact,2026-11-08,"; ...
                "toy,ToyHundred,s,count in words,toy,R.h,word,one hundred twelve,exact,2026-11-08,"; ...
                "toy,ToyPlain,s,count,toy,R.n - 1659 + 15,int,15,exact,2026-11-08,"; ...
                "toy,ToyWrong,s,a misprint,toy,R.x,%.3f,0.124,misprint,2026-11-08,""printed from a value rounded first, as the note says"""; ...
                "toy,ToyFree,s,unchecked,toy,R.x * 2,%.2f,,none,2026-11-08,"; ...
                "other,ToyCount,s,same name in another group,toy,R.n,int,1659,exact,2026-11-08,"];
            [reg, am] = testRegistry.files(tmp, "ok", rows, strings(0, 1));
            out = writeRegistry("toy", src, Registry=reg, Amendments=am, Folder=tmp, Name="toy");
            tc.verifyEqual(out.name.', ["ToyCount", "ToyShare", "ToyWord", "ToyHundred", "ToyPlain", "ToyWrong", "ToyFree"]);
            tc.verifyEqual(out.text.', ["1,659", "12.3", "Ninety-one", "one hundred twelve", "15", "0.123", "0.25"]);
            tc.verifyEqual(out.status.', ["match", "match", "match", "match", "match", "misprint", "unchecked"]);
            tc.verifyEqual(out.macro(1), "\necToyCount");
            tc.verifyEqual(out.value(2), 12.345);
            u = out.Properties.UserData;
            tc.verifyEqual([u.counts.match, u.counts.misprint, u.counts.mismatch, u.counts.unchecked], [5, 1, 0, 1]);
            % The files: values at full precision, one macro per quantity
            V = readtable(fullfile(tmp, "toy.csv"), TextType="string", Delimiter=",");
            tc.verifyEqual(height(V), 7);
            tex = readlines(fullfile(tmp, "toy.tex"));
            tc.verifyEqual(nnz(startsWith(tex, "\newcommand{\nec")), 7);
            tc.verifyTrue(any(startsWith(tex, "\newcommand{\necToyCount}{1,659}% count")));
            tc.verifyTrue(any(contains(tex, "\newcommand{\necToyWrong}{0.123}") & contains(tex, "[misprint; printed 0.124]")));
            % A mismatch: an error under Strict, a status otherwise
            bad = rows(1:2);
            bad(2) = replace(bad(2), "12.3", "12.4");
            [reg2, am2] = testRegistry.files(tmp, "mismatch", bad, strings(0, 1));
            tc.verifyError(@() writeRegistry("toy", src, Registry=reg2, Amendments=am2), "writeRegistry:mismatch");
            out2 = writeRegistry("toy", src, Registry=reg2, Amendments=am2, Strict=false);
            tc.verifyEqual(out2.status.', ["match", "mismatch"]);
            % Errors of the registry file and of the evaluation
            cases = { ...
                "toy,Toy1,s,q,toy,R.n,int,1659,exact,2026-11-08,", "writeRegistry:name"; ...
                ["toy,ToyA,s,q,toy,R.n,int,1659,exact,2026-11-08,"; "toy,ToyA,s,q,toy,R.n,int,1659,exact,2026-11-08,"], "writeRegistry:duplicate"; ...
                "toy,ToyA,s,q,toy,R.missing,int,1659,exact,2026-11-08,", "writeRegistry:expression"; ...
                "toy,ToyA,s,q,toy,R.x,int,0,exact,2026-11-08,", "writeRegistry:format"; ...
                "toy,ToyA,s,q,toy,R.n,%.1g,1659,exact,2026-11-08,", "writeRegistry:format"; ...
                "toy,ToyA,s,q,toy,R.n,int,1659,maybe,2026-11-08,", "writeRegistry:check"; ...
                "toy,ToyA,s,q,toy,R.n,int,1659,misprint,2026-11-08,", "writeRegistry:check"; ...
                "toy,ToyA,s,q,toy,R.n,int,1659,exact,8 Nov 2026,", "writeRegistry:date"; ...
                "toy,ToyA,s,q,nowhere,R.n,int,1659,exact,2026-11-08,", "writeRegistry:source"};
            for c = 1:size(cases, 1)
                [regc, amc] = testRegistry.files(tmp, "case" + c, cases{c, 1}, strings(0, 1));
                tc.verifyError(@() writeRegistry("toy", src, Registry=regc, Amendments=amc), cases{c, 2}, ...
                    "case " + c);
            end
            % The freeze: a row added after it needs an amendment of action add
            row = "toy,ToyLate,s,q,toy,R.n,int,1659,exact,2026-11-20,";
            [regf, amf] = testRegistry.files(tmp, "frozen", row, strings(0, 1));
            tc.verifyError(@() writeRegistry("toy", src, Registry=regf, Amendments=amf, Frozen="2026-11-15"), ...
                "writeRegistry:amendment");
            [regf, amf] = testRegistry.files(tmp, "amended", row, ...
                "2026-11-20,toy,ToyLate,add,first quoted in Methods,JRW");
            out3 = writeRegistry("toy", src, Registry=regf, Amendments=amf, Frozen="2026-11-15");
            tc.verifyEqual(out3.status, "match");
            tc.verifyEqual(writeRegistry("toy", src, Registry=regf, Amendments=amf, Frozen="2026-11-20").status, "match", ...
                "A row added on the day of the freeze needs no amendment.");
            % Signs (tracker row 56): a negative value with a minus sign in
            % the macro file and a hyphen in the table; a signed format
            rowsS = ["toy,ToyNeg,s,a negative value,toy,-R.x,%.2f,-0.12,exact,2026-11-08,"; ...
                "toy,ToySigned,s,a signed difference,toy,R.x,%+.2f,+0.12,exact,2026-11-08,"];
            [regs, ams] = testRegistry.files(tmp, "signs", rowsS, strings(0, 1));
            outs = writeRegistry("toy", src, Registry=regs, Amendments=ams, Folder=tmp, Name="signs");
            tc.verifyEqual(outs.text.', ["-0.12", "+0.12"]);
            tc.verifyEqual(outs.status.', ["match", "match"]);
            texs = readlines(fullfile(tmp, "signs.tex"));
            tc.verifyTrue(any(startsWith(texs, "\newcommand{\necToyNeg}{\ensuremath{-}0.12}")));
            tc.verifyTrue(any(startsWith(texs, "\newcommand{\necToySigned}{+0.12}")));
        end

        function rev2Files(tc)
            % Group rev2 (tracker row 52, D61): the quantities of the Rev2
            % main text, response letter and Supplement prose, each with an
            % expression on the analysis runs and no printed value until
            % the text quotes it through its macro
            T = testRegistry.readCsv(fullfile(tc.Root, "config", "registry.csv"), tc.Columns);
            r = T(T.group == "rev2", :);
            tc.verifyGreaterThanOrEqual(height(r), 600, "Group rev2 lists the quantities of three texts (D61).");
            tc.verifyTrue(all(~cellfun(@isempty, regexp(r.name, '^[A-Z][A-Za-z]*$', 'once'))), ...
                "Names are CamelCase letters only (D47).");
            tc.verifyEqual(numel(unique(r.name)), height(r), "Names are unique within the group.");
            tc.verifyTrue(all(ismember(r.source, tc.Rev2Sources)), "Every row names a source of registrySourcesRev2.m.");
            tc.verifyTrue(all(r.check == "none" & r.printed == ""), "No row of group rev2 has a printed value yet.");
            tc.verifyTrue(all(r.expression ~= "" & r.quantity ~= "" & r.section ~= ""));
            % Where a rev1 row has the same name, the quantity is the same
            % (the tracker's rule for row 52): the same expression, up to
            % the list size and the mask of the gravity models other than
            % the baseline's
            r1 = T(T.group == "rev1", :);
            [~, i1, i2] = intersect(r1.name, r.name);
            tc.verifyGreaterThanOrEqual(numel(i1), 40, "Rev2 keeps the Rev1 names of the same quantities.");
            same = (r1.source(i1) == "rev1" & r.source(i2) == "rev2") | ...
                (r1.source(i1) == "rev1gravity" & r.source(i2) == "rev2grav");
            tc.verifyTrue(all(same), "A Rev1 name names the same quantity on the Rev2 run or run set.");
        end

        function newSources(tc)
            % The two source kinds of tracker row 52: a run set with its
            % comparison made, and graph versions with theirs, on toy states
            S = struct("R", {struct("n", 1), struct("n", 2)}, "id", {"a", "b"}, "isBaseline", {false, true});
            C = struct("x", 10);
            A = struct("versions", table(["v1"; "v2"], [1659; 1641], VariableNames=["id", "N0"]));
            versions = {struct("n", 1659), struct("n", 1641)};
            src = struct("set", struct("S", S, "C", C), "ver", struct("versions", {versions}, "A", A));
            import matlab.unittest.fixtures.TemporaryFolderFixture
            tmp = string(tc.applyFixture(TemporaryFolderFixture).Folder);
            rows = [ ...
                "toy,ToySet,s,q,set,C.x + R.n,int,,none,2026-11-09,"; ...
                "toy,ToyVersion,s,q,ver,""h.attrVersion(C, 'v1', 'N0') - R.n"",int,,none,2026-11-09,"];
            [reg, am] = testRegistry.files(tmp, "sources", rows, strings(0, 1));
            out = writeRegistry("toy", src, Registry=reg, Amendments=am);
            tc.verifyEqual(out.text.', ["12", "18"], "The set's baseline is its run b; the last version is R.");
        end
    end

    methods (Test, TestTags = {'Regression'})
        % Reads saved runs: the rev1 run and the rev1gravity set
        function rev1(tc)
            % Group rev1 on the saved runs: every row a match or a flagged
            % misprint, and both files written
            import matlab.unittest.fixtures.TemporaryFolderFixture
            runDir = "";
            for v = ["NEC_REGISTRY_RUN", "NEC_OUTPUTS_RUN", "NEC_REGRESSION_RUN"]
                if runDir == ""
                    runDir = string(getenv(v));
                end
            end
            tc.assumeTrue(runDir ~= "", "Set NEC_REGISTRY_RUN to a run saved with the rev1 preset.");
            setDir = string(getenv("NEC_REV1GRAVITY_RUNS"));
            if setDir == ""
                setDir = fullfile(tc.Root, "results", "rev1gravity");
            end
            tc.assumeTrue(isfolder(setDir), "The rev1gravity runs are not found: " + setDir);
            [R, m] = loadRun(runDir);
            R.manifest = m;
            tc.fatalAssertEqual(R.cfg.preset, "rev1");
            tc.fatalAssertEqual(string(R.cfg.performance), ["efficiency", "gcc"]);
            tmp = string(tc.applyFixture(TemporaryFolderFixture).Folder);
            reg = writeRegistry("rev1", struct("rev1", R, "rev1gravity", setDir), Folder=tmp);
            T = testRegistry.readCsv(fullfile(tc.Root, "config", "registry.csv"), tc.Columns);
            tc.verifyEqual(height(reg), nnz(T.group == "rev1"));
            tc.verifyEmpty(reg.name(reg.status ~= "match" & reg.status ~= "misprint"));
            tc.verifyEqual(sort(reg.name(reg.status == "misprint")), sort(tc.Misprints(:, 1)));
            for i = 1:size(tc.Misprints, 1)
                tc.verifyEqual(reg.text(reg.name == tc.Misprints(i, 1)), tc.Misprints(i, 2), tc.Misprints(i, 1));
            end
            tex = readlines(fullfile(tmp, "registry_rev1.tex"));
            tc.verifyEqual(nnz(startsWith(tex, "\newcommand{\nec")), height(reg));
            tc.verifyTrue(isfile(fullfile(tmp, "registry_rev1.csv")));
            tc.log(1, sprintf("Group rev1: %d quantities, %d match, %d flagged misprints; sources %s.", ...
                height(reg), nnz(reg.status == "match"), nnz(reg.status == "misprint"), ...
                strjoin(reg.Properties.UserData.sources, "; ")));
        end

        function rev2(tc)
            % Group rev2 on the analysis runs of rows 44-50 and the saved
            % Rev1 run (registrySourcesRev2.m): every expression gives a
            % value, the values listed in Rev2Values are the runs', and
            % both files are written
            import matlab.unittest.fixtures.TemporaryFolderFixture
            src = [];
            try
                src = registrySourcesRev2();
            catch err
                tc.assumeFail("The analysis runs or the Rev1 run are not found: " + err.message);
            end
            tmp = string(tc.applyFixture(TemporaryFolderFixture).Folder);
            reg = writeRegistry("rev2", src, Folder=tmp);
            T = testRegistry.readCsv(fullfile(tc.Root, "config", "registry.csv"), tc.Columns);
            tc.verifyEqual(height(reg), nnz(T.group == "rev2"));
            tc.verifyTrue(all(reg.status == "unchecked"), "Group rev2 has no printed values yet.");
            for i = 1:size(tc.Rev2Values, 1)
                tc.verifyEqual(reg.text(reg.name == tc.Rev2Values(i, 1)), tc.Rev2Values(i, 2), tc.Rev2Values(i, 1));
            end
            % The frozen registry (tracker row 56): every quantity prints as
            % it was frozen, unless the amendment log changes or removes it
            % (writeRegistry.m checks the rows added after the freeze)
            frozen = fullfile(tc.Root, "registry", "registry_rev2.csv");
            if isfile(frozen)
                o = detectImportOptions(frozen, TextType="string", Delimiter=",");
                o = setvartype(o, o.VariableNames, "string");
                F = readtable(frozen, o);
                F.text(ismissing(F.text)) = "";
                A = testRegistry.readCsv(fullfile(tc.Root, "config", "registryAmendments.csv"), tc.AmendmentColumns);
                A = A(A.group == "rev2", :);
                [~, iF, iR] = intersect(F.name, reg.name, "stable");
                changed = F.name(iF(reg.text(iR) ~= F.text(iF)));
                tc.verifyEmpty(setdiff(changed, A.name(A.action == "change")), ...
                    "A frozen value changes only by an amendment of action change.");
                tc.verifyEmpty(setdiff(setdiff(F.name, reg.name), A.name(A.action == "remove")), ...
                    "A frozen quantity leaves the registry only by an amendment of action remove.");
                tc.log(1, sprintf("Frozen registry: %d of %d quantities compared.", numel(iF), height(F)));
            end
            tex = readlines(fullfile(tmp, "registry_rev2.tex"));
            tc.verifyEqual(nnz(startsWith(tex, "\newcommand{\nec")), height(reg));
            tc.verifyTrue(isfile(fullfile(tmp, "registry_rev2.csv")));
            tc.log(1, sprintf("Group rev2: %d quantities; sources %s.", height(reg), ...
                strjoin(reg.Properties.UserData.sources, "; ")));
        end
    end

    methods (Static)
        function T = readCsv(file, cols)
            %READCSV  A registry file read as writeRegistry reads it: every column as text.
            %   T = READCSV(file, cols) is a table with the columns cols, all
            %   strings, missing cells "" and blanks trimmed (writeRegistry's
            %   local_read, without its check of the header line).
            io = delimitedTextImportOptions("NumVariables", numel(cols), "VariableNames", cols, ...
                "VariableTypes", repmat("string", 1, numel(cols)), "Delimiter", ",", ...
                "DataLines", [2 Inf], "EmptyLineRule", "skip", "ExtraColumnsRule", "error");
            T = readtable(file, io);
            for c = cols
                v = T.(c);
                v(ismissing(v)) = "";
                T.(c) = strtrim(v);
            end
        end

        function [reg, am] = files(folder, stem, rows, amendments)
            %FILES  A registry and an amendment log of the given rows, written to folder.
            %   [reg, am] = FILES(folder, stem, rows, amendments) writes
            %   <stem>_registry.csv and <stem>_amendments.csv to folder, each
            %   with its header line, and returns their paths.
            reg = fullfile(folder, stem + "_registry.csv");
            am = fullfile(folder, stem + "_amendments.csv");
            writelines([strjoin(testRegistry.Columns, ","); rows(:)], reg);
            writelines([strjoin(testRegistry.AmendmentColumns, ","); amendments(:)], am);
        end
    end
end
