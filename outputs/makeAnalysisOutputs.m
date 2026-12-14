function items = makeAnalysisOutputs(setFolder, opts)
%MAKEANALYSISOUTPUTS  The outputs of the analysis runs of tracker rows 44-50, from a saved run set.
%
%   items = MAKEANALYSISOUTPUTS(setFolder) draws, from the runs the
%   experiment runner saved in setFolder (default results/rev2 of the
%   repository), the outputs of tracker rows 44-50 into subfolders of
%   <setFolder>_outputs (e.g. results/rev2_outputs):
%     (row 44)  the baseline's tables and figures, makeOutputs.m with the
%               single-run inspection figures, in the baseline's own run
%               folder (tables/, figures/), as makeOutputs.m draws them
%     row44_attribution   compareGraphVersions.m on graph21Jun, graph24Oct,
%               graph27Oct and baseline: Attribution_versions.csv,
%               _topk.csv, _scores.csv, _steps.csv and _rankings.csv
%     row45_gravity   compareConfigurations.m on the baseline and the 22
%               gravity runs (Gravity_runs.csv, _rankings.csv, _scores.csv:
%               the inputs of Supplementary Table 4), that table's layout
%               for RWBC and each measure (tableSensitivity.m,
%               TableGravity_<measure>), and the quadrant counts of decision
%               D28 as amended on 9 Nov 2026 (signRobustQuadrants.m, from
%               the 21 gravity runs besides grav_power_1.50, the baseline's
%               own model) beside the exact ones:
%               Quadrants_signRobust_counts.csv, _cases.csv and
%               Quadrants_exact_counts.csv
%     row46_stationMetrics   the connected station metrics at tau 0, 1, 2,
%               4 and 8 (StationMetrics_byTau.csv), their agreement with tau
%               0 by metric with the run-level quantities
%               (StationMetrics_summary.csv), and tau in minutes by system
%               (StationMetrics_tauMinutes.csv, ledger D38)
%     row47_49_configurations/<measure>   makeConfigurationOutputs.m on the
%               runs comparable with the baseline (tau 1-8, the
%               complete-overlap rule, layer-only removal), one folder per
%               measure; the multi-run inspection figures with efficiency
%     row50_domirank   compareConfigurations.m on the baseline and
%               domirank_weighted (DomiRank_runs.csv, _rankings.csv,
%               _scores.csv) and the table for DomiRank and each measure
%               (tableSensitivity.m, TableDomiRankVariant_<measure>)
%   The run ids are those of config/experiments.csv's rev2 set. With
%   Inspection, each row also draws its inspection figures (D40) into
%   <row folder>/figures: Insp7b of the graph versions (row 44,
%   inspectGraphVersions.m), Insp5d of the gravity models and Insp6d of
%   D28's sign test (row 45, inspectGravityModels.m and
%   inspectSignRobustness.m), Insp3e of the station metrics by tau (row 46,
%   inspectStationMetricsTau.m) and Insp7a of the DomiRank variant (row 50,
%   inspectDomirankVariant.m); row 45 also redraws the baseline's Insp6c
%   with D28's sign test (inspectQuadrants.m) in the baseline's
%   figures/inspection, over the one makeOutputs.m draws at exact signs.
%
%   items = MAKEANALYSISOUTPUTS(___, Name=Value) sets
%     Folder      root folder of the outputs (default <setFolder>_outputs)
%     Rows        the rows to draw (default 44:50; 47-49 draw together)
%     Inspection  draw the inspection figures (default true): those of
%                 makeOutputs.m and makeConfigurationOutputs.m, and the
%                 rows' own above
%     Close       close each figure once saved (default true)
%
% OUTPUT
%   items  table, one row per item: row, item, files (the paths written,
%          separated by ";"), also written as <Folder>/items.csv
%
% See also MAKEOUTPUTS, MAKECONFIGURATIONOUTPUTS, COMPAREGRAPHVERSIONS,
%          SIGNROBUSTQUADRANTS, COMPARECONFIGURATIONS, TABLESENSITIVITY.

arguments
    setFolder (1,1) string = ""
    opts.Folder (1,1) string = ""
    opts.Rows (1,:) double = 44:50
    opts.Inspection (1,1) logical = true
    opts.Close (1,1) logical = true
end
if setFolder == ""
    setFolder = fullfile(necPaths(Add=false), "results", "rev2");
end
if opts.Folder == ""
    opts.Folder = setFolder + "_outputs";
end
local_mkdir(opts.Folder);
d = dir(setFolder);
ids = string({d([d.isdir]).name});
% (a run the runner superseded keeps its folder, as <id>__superseded_<time>)
ids = ids(~startsWith(ids, ".") & ids ~= "_work" & ~contains(ids, "__superseded"));
runDir = @(x) fullfile(setFolder, x);
items = table('Size', [0 3], 'VariableTypes', ["double", "string", "string"], ...
    'VariableNames', ["row", "item", "files"]);
Rb = loadRun(runDir("baseline"));
measures = string(Rb.scores.measures);

% Row 44: the baseline's items, and the attribution of the graph corrections
if ismember(44, opts.Rows)
    t = makeOutputs(Rb, Inspection=opts.Inspection, Close=opts.Close);
    items = local_add(items, 44, sprintf("Baseline, makeOutputs.m: %d items", height(t)), local_files(t));
    out = fullfile(opts.Folder, "row44_attribution");
    local_mkdir(out);
    A = compareGraphVersions(runDir(["graph21Jun", "graph24Oct", "graph27Oct", "baseline"]));
    files = strings(1, 0);
    for t = ["versions", "topk", "scores", "steps", "rankings"]
        files(end + 1) = fullfile(out, "Attribution_" + t + ".csv"); %#ok<AGROW>
        writetable(A.(t), files(end));
    end
    items = local_add(items, 44, "Attribution of the graph corrections, compareGraphVersions.m", files);
    if opts.Inspection
        f = inspectGraphVersions(A, Folder=fullfile(out, "figures"));
        local_close(f.figure, opts.Close);
        items = local_add(items, 44, "Inspection figure Insp7b, inspectGraphVersions.m", f.files);
    end
end

% Row 45: the gravity runs against the baseline, and the counts of D28
if ismember(45, opts.Rows)
    out = fullfile(opts.Folder, "row45_gravity");
    local_mkdir(out);
    grav = ids(startsWith(ids, "grav_"));
    C = compareConfigurations(runSet(runDir(["baseline", grav])));
    files = local_writeC(C, out, "Gravity");
    items = local_add(items, 45, "Gravity runs against the baseline, compareConfigurations.m", files);
    for m = measures
        s = tableSensitivity(C, Rb, Metric="RWBC", Measure=m, Folder=out, Name="TableGravity_" + m);
        items = local_add(items, 45, "Supplementary Table 4 layout, RWBC, " + m, s.files);
    end
    Q = signRobustQuadrants(Rb, runDir(grav(grav ~= "grav_power_1.50")));
    files = fullfile(out, ["Quadrants_signRobust_counts.csv", "Quadrants_signRobust_cases.csv", ...
        "Quadrants_exact_counts.csv"]);
    writetable(Q.counts, files(1));
    writetable(Q.cases, files(2));
    writetable(Rb.compare.quadrants.exact.counts, files(3));
    items = local_add(items, 45, "Quadrant counts of D28 as amended, signRobustQuadrants.m", files);
    if opts.Inspection
        % Insp5d and Insp6d, and the baseline's Insp6c redrawn with D28's sign
        % test in its own inspection folder (makeOutputs.m draws it at exact
        % signs)
        figs = [inspectGravityModels(C, Folder=fullfile(out, "figures")), ...
            inspectSignRobustness(C, Q, Folder=fullfile(out, "figures")), ...
            inspectQuadrants(Rb, SignRobust=Q, Folder=fullfile(runDir("baseline"), "figures", "inspection"))];
        for f = figs
            local_close(f.figure, opts.Close);
        end
        items = local_add(items, 45, "Inspection figures Insp5d, Insp6d and the baseline's Insp6c with D28's " + ...
            "sign test, inspectGravityModels.m, inspectSignRobustness.m and inspectQuadrants.m", [figs.files]);
    end
    clear C
end

% Row 46: the station metrics at each tau
if ismember(46, opts.Rows)
    out = fullfile(opts.Folder, "row46_stationMetrics");
    local_mkdir(out);
    S = runSet(runDir(["baseline", "tau1", "tau2", "tau4", "tau8"]));
    C = compareConfigurations(S);
    R0 = S([S.isBaseline]).R;
    names = string(R0.net.G.Nodes.Name);
    layerNames = string(R0.net.layers.name);
    T = table(names, VariableNames="station");
    T.systems = arrayfun(@(i) strjoin(layerNames(R0.net.member(i, :)), "; "), (1:numel(names)).');
    nm = necNames();
    sm = table();
    for i = 1:numel(S)
        Ri = S(i).R;
        if ~isequal(string(Ri.net.G.Nodes.Name), names)
            error("makeAnalysisOutputs:stations", "Run %s has other stations than the baseline.", S(i).id);
        end
        ru = C.runs(C.runs.id == S(i).id, :);
        r0 = C.runs(C.runs.isBaseline, :);
        for j = 1:height(nm.metrics)
            f = nm.metrics.name(j);
            x = Ri.metrics.connected.(f);
            T.(f + "_tau" + S(i).tau) = x;
            rk = C.rankings(C.rankings.id == S(i).id & C.rankings.metric == nm.metrics.abbrev(j), :);
            sm = [sm; table(S(i).id, S(i).tau, nm.metrics.abbrev(j), ...
                corr(x, R0.metrics.connected.(f), Type="Spearman", Rows="complete"), ...
                mean(rk.spearmanC0, "omitnan"), mean(rk.overlapC0, "omitnan"), ru.crossShare, ...
                ru.effIntact / r0.effIntact, ru.meanTripCost, VariableNames=["id", "tau", "metric", ...
                "spearmanCorridor", "spearmanLayersMean", "overlapLayersMean", "crossShare", ...
                "effIntactRel", "meanTripCost"])]; %#ok<AGROW>
        end
    end
    s = tableSensitivity(C, R0);
    mins = s.minutes;
    for tau = [1 2 4 8]
        mins.("tau" + tau + "Minutes") = tau * mins.minutesPerUnit;
    end
    files = fullfile(out, ["StationMetrics_byTau.csv", "StationMetrics_summary.csv", "StationMetrics_tauMinutes.csv"]);
    writetable(T, files(1));
    writetable(sm, files(2));
    writetable(mins, files(3));
    items = local_add(items, 46, "Station metrics by tau, with tau in minutes", files);
    if opts.Inspection
        f = inspectStationMetricsTau(sm, mins, T, Folder=fullfile(out, "figures"));
        local_close(f.figure, opts.Close);
        items = local_add(items, 46, "Inspection figure Insp3e, inspectStationMetricsTau.m", f.files);
    end
    clear S C R0 Ri
end

% Rows 47-49: the configurations of comments 3-4
if any(ismember([47 48 49], opts.Rows))
    S = runSet(runDir(["baseline", "tau1", "tau2", "tau4", "tau8", "largest_tau0", ...
        "joint_tau8_largest", "layer_tau0", "layer_tau2"]));
    for m = measures
        out = fullfile(opts.Folder, "row47_49_configurations", m);
        local_mkdir(out);
        t = makeConfigurationOutputs(S, Folder=out, Measure=m, ...
            Inspection=opts.Inspection && m == "efficiency", Close=opts.Close);
        items = local_add(items, 47, "Configurations of comments 3-4, makeConfigurationOutputs.m, " + m, local_files(t));
    end
    clear S
end

% Row 50: the DomiRank variant against the baseline
if ismember(50, opts.Rows)
    out = fullfile(opts.Folder, "row50_domirank");
    local_mkdir(out);
    C = compareConfigurations(runSet(runDir(["baseline", "domirank_weighted"])));
    files = local_writeC(C, out, "DomiRank");
    items = local_add(items, 50, "Weighted DomiRank against the baseline, compareConfigurations.m", files);
    for m = measures
        s = tableSensitivity(C, Rb, Metric="DomiRank", Measure=m, Folder=out, Name="TableDomiRankVariant_" + m);
        items = local_add(items, 50, "Supplementary Table 4 layout, DomiRank, " + m, s.files);
    end
    if opts.Inspection
        f = inspectDomirankVariant(C, Folder=fullfile(out, "figures"));
        local_close(f.figure, opts.Close);
        items = local_add(items, 50, "Inspection figure Insp7a, inspectDomirankVariant.m", f.files);
    end
end
writetable(items, fullfile(opts.Folder, "items.csv"));
end


function local_close(fig, doClose)
%LOCAL_CLOSE  Close a figure once saved, unless asked to keep it open.
if doClose
    close(fig);
end
end

function local_mkdir(f)
%LOCAL_MKDIR  Make a folder unless it exists.
if ~isfolder(f)
    mkdir(f);
end
end

function items = local_add(items, row, item, files)
%LOCAL_ADD  One row of the item table.
items = [items; table(row, string(item), strjoin(string(files(:)).', ";"), ...
    VariableNames=["row", "item", "files"])];
end

function f = local_files(t)
%LOCAL_FILES  The paths of an item table of makeOutputs.m or
%   makeConfigurationOutputs.m, as a string row.
f = t.files;
if iscell(f)
    f = cellfun(@(x) string(x(:)).', f, UniformOutput=false);
    f = [f{:}];
end
f = string(f(:)).';
end

function files = local_writeC(C, out, stem)
%LOCAL_WRITEC  The three tables of compareConfigurations.m as CSV.
files = fullfile(out, stem + ["_runs.csv", "_rankings.csv", "_scores.csv"]);
writetable(C.runs, files(1));
writetable(C.rankings, files(2));
writetable(C.scores, files(3));
end
