function C = compareConfigurations(runs, opts)
%COMPARECONFIGURATIONS  Rankings and scores of each configuration against the baseline.
%
%   C = COMPARECONFIGURATIONS(runs) compares every run of a run set
%   (runSet.m) with the set's baseline run, layer by layer and metric by
%   metric, with the statistics of Supplementary Table 4 (Rev1 Supplement
%   S4.2-S4.3, gravityResilienceSensitivity.m) and of the comment 3-4
%   outputs of the Rev2 Revision Plan (tracker row 34):
%
%   C.rankings  one row per run, layer and metric: id, label, the
%     configuration (tau, ridership, removal, gravity, isBaseline), system,
%     systemIndex, scale, N, metric and
%     spearmanC0, overlapC0   the run's connected ranking against the
%                 baseline's: Spearman correlation and top-K overlap
%                 (K = opts.K, default 10)
%     spearmanI0, overlapI0   the same for the isolated rankings
%     overlapC0Tie, overlapI0Tie   the overlaps with tied stations ordered
%                 at random independently in the two runs
%     spearmanIC, overlapIC, kappaIC   the run's isolated against its
%                 connected ranking, from its own top-k table
%                 (R.compare.topk), as Supplementary Table 2 reports them
%   Rankings are compared with topkDiagnostics.m on the values that
%   rankStations.m ranks (rounded to the run's cfg.ranking.significantDigits,
%   D20, with exact equality as the tie rule; under the rev1 preset, which
%   does not round, the values as computed, with topkDiagnostics's default
%   tolerance). The Spearman correlations and the within-run statistics are
%   those the run reports (R.compare.topk.reported): tie-aware under random
%   tie-breaking (D19), positional under node order. The overlaps with the
%   baseline order tied stations in node order in both runs (the rule the
%   author confirmed for the display items on 9 Nov 2026, D63): two
%   configurations draw the same permutations for the same tied block (one
%   seed and substream per layer, metric and lens, rankStations.m), so
%   identical scores give identical lists, whereas the independent
%   tie-breaks of the *Tie columns put a ranking's overlap with itself below
%   1 wherever a tied block straddles the cutoff.
%
%   C.scores    one row per run, measure, phase, layer and metric (id,
%     label, the configuration, measure, phase, system, systemIndex, scale,
%     metric): the scores of resilienceScores.m (rho_r in recovery, D_f in
%     failure) on the corridor (G_I, G_C) and the layer (S_I, S_C), the
%     differences dG = G_C - G_I and dS = S_C - S_I, and the baseline's
%     values of the same case (G_I0, G_C0, S_I0, S_C0, dG0, dS0; NaN where
%     the baseline lacks the measure or the metric), so that a change
%     against the baseline is one subtraction
%
%   C.runs      one row per run: id, label, tau, ridership, removal,
%     gravity, permutations, isBaseline; crossShare and crossShareRev1, the
%     share of the corridor's modeled trips between systems under the
%     reported rule and Rev1's (crossSystemShare.m, D21); corridorTrips;
%     meanTripCost, the trip-weighted mean station distance d_ij at the
%     run's tau; effIntact, the intact corridor efficiency
%     sum(1/d_ij)/(N0(N0 - 1)); accessIntact, A_G(0) where the run measured
%     accessibility (NaN otherwise); runMinutes; domirank, metrics (the
%     names, separated by spaces) and comparable, from runSet.m (tracker
%     row 40)
%
%   C = COMPARECONFIGURATIONS(runs, K=k) sets the list size of the overlaps.
%   k must be a list size of every run's own top-k tables (cfg.topk.k) and
%   smaller than the stations of every layer; otherwise the error
%   compareConfigurations:lists. C also holds K, baseline (the baseline's
%   run id) and reported (the baseline's R.compare.topk.reported). A set
%   without a baseline is the error compareConfigurations:baseline, a run
%   with other layers than the baseline the error
%   compareConfigurations:layers.
%
%   Isolated rankings and layer scores do not depend on tau or on the
%   connected ridership rule, and rankings do not depend on the removal
%   mode, so those columns equal the baseline's by construction in the
%   comment 3-4 configurations; they vary in the gravity runs (tracker
%   rows 35, 45), for which the same function serves. A run of some
%   metrics only (the RWBC-only rev1gravity runs, decision D43) has rows for
%   those metrics.
%
% See also RUNSET, TOPKDIAGNOSTICS, RESILIENCESCORES, TABLESENSITIVITY,
%          FIGURETRANSFERREMOVAL.

arguments
    runs struct
    opts.K (1,1) double {mustBeInteger, mustBePositive} = 10
end

% The baseline run and its layers; every run must have the same layers
nm = necNames();
M = nm.metrics;
b = find([runs.isBaseline], 1);
if isempty(b)
    error("compareConfigurations:baseline", "The run set has no baseline (runSet.m).");
end
B = runs(b).R;
L = B.net.layers;
K = height(L);
phases = ["recovery", "failure"];

rankRows = cell(numel(runs), 1);
scoreRows = cell(numel(runs), 1);
runRows = cell(numel(runs), 1);
for i = 1:numel(runs)
    R = runs(i).R;
    if ~isequal(R.net.layers.key, L.key)
        error("compareConfigurations:layers", "Run %s has other layers than the baseline.", runs(i).id);
    end
    id = runs(i).id;
    lab = runs(i).label;

    % --- Rankings ----------------------------------------------------------
    % The values as rankStations.m ranks them: rounded, with exact ties
    % (D20), or as computed under the rev1 preset
    digits = R.cfg.ranking.significantDigits;
    tkOpts = {"Subgraphs", R.net.S, "SystemNames", L.name, "Scale", L.scaleLabel, ...
        "RshpVarNames", L.rshpVar, "FixedK", opts.K, "PropShares", zeros(1, 0), ...
        "PositionDepth", "lists"};
    if isinf(digits)
        prep = @(v) v;
    else
        prep = @(v) round(v, digits, "significant");
        tkOpts = [tkOpts, {"TieTol", 0}]; %#ok<AGROW>
    end
    % The statistics the run reports (D19); the baseline's ranking against
    % the run's in each lens, then the run's own lens agreement at K
    rep = R.compare.topk.reported;
    parts = cell(height(M), 1);
    for j = 1:height(M)
        f = M.name(j);
        if ~any(string(R.metrics.names) == f) || ~any(string(B.metrics.names) == f)
            continue                   % a metric the run or the baseline lacks
        end
        sc = @(X, lens) arrayfun(@(k) prep(X.metrics.(lens)(k).(f)), (1:K)', "UniformOutput", false);
        [TC, FC] = topkDiagnostics(sc(B, "connectedInLayer"), sc(R, "connectedInLayer"), tkOpts{:}, "MetricName", M.abbrev(j));
        [TI, FI] = topkDiagnostics(sc(B, "isolated"), sc(R, "isolated"), tkOpts{:}, "MetricName", M.abbrev(j));
        TC = local_atK(TC, opts.K, K); TI = local_atK(TI, opts.K, K);
        FC = sortrows(FC, "systemIndex"); FI = sortrows(FI, "systemIndex");
        Tw = R.compare.topk.T(R.compare.topk.T.metric == M.abbrev(j), :);
        Tw = local_atK(Tw, opts.K, K);
        Fw = R.compare.topk.F(R.compare.topk.F.metric == M.abbrev(j), :);
        Fw = sortrows(Fw, "systemIndex");
        parts{j} = table(repmat(id, K, 1), repmat(lab, K, 1), L.name, (1:K)', L.scaleLabel, ...
            L.nStations, repmat(M.abbrev(j), K, 1), ...
            FC.(rep.F(1)), TC.overlap, FI.(rep.F(1)), TI.overlap, TC.overlapTie, TI.overlapTie, ...
            Fw.(rep.F(1)), Tw.(rep.T(1)), Tw.(rep.T(2)), ...
            VariableNames=["id", "label", "system", "systemIndex", "scale", "N", "metric", ...
            "spearmanC0", "overlapC0", "spearmanI0", "overlapI0", "overlapC0Tie", "overlapI0Tie", ...
            "spearmanIC", "overlapIC", "kappaIC"]);
    end
    rankRows{i} = local_config(vertcat(parts{:}), runs(i));

    % --- Scores ------------------------------------------------------------
    % FR columns: 1 G_C, 2 G_I, 3 S_C, 4 S_I (resilienceScores.m); the
    % baseline's values are NaN where it lacks the measure or the metric
    parts = {};
    haveR = string(R.scores.metrics);
    haveB = string(B.scores.metrics);
    for m = string(R.scores.measures)
        FR = R.scores.(m).FR;
        has0 = isfield(B.scores, m);
        if has0
            FR0 = B.scores.(m).FR;
        else
            FR0 = nan(size(FR));
        end
        for p = 1:2
            for j = 1:height(M)
                jr = find(haveR == M.name(j), 1);   % the metric's place in each run's FR
                if isempty(jr)
                    continue
                end
                jb = find(haveB == M.name(j), 1);
                g = @(A, col) A(:, col, jr, p);
                if has0 && ~isempty(jb)
                    g0 = @(A, col) A(:, col, jb, p);
                else
                    g0 = @(A, col) nan(K, 1);
                end
                t = table(repmat(id, K, 1), repmat(lab, K, 1), repmat(m, K, 1), repmat(phases(p), K, 1), ...
                    L.name, (1:K)', L.scaleLabel, repmat(M.abbrev(j), K, 1), ...
                    g(FR, 2), g(FR, 1), g(FR, 4), g(FR, 3), g0(FR0, 2), g0(FR0, 1), g0(FR0, 4), g0(FR0, 3), ...
                    VariableNames=["id", "label", "measure", "phase", "system", "systemIndex", ...
                    "scale", "metric", "G_I", "G_C", "S_I", "S_C", "G_I0", "G_C0", "S_I0", "S_C0"]);
                parts{end + 1, 1} = t; %#ok<AGROW>
            end
        end
    end
    S = vertcat(parts{:});
    S.dG = S.G_C - S.G_I;
    S.dS = S.S_C - S.S_I;
    S.dG0 = S.G_C0 - S.G_I0;
    S.dS0 = S.S_C0 - S.S_I0;
    scoreRows{i} = local_config(S, runs(i));

    % --- Run summary -------------------------------------------------------
    % Cross-system shares (D21), the corridor's trips and their mean cost at
    % the run's tau, the intact efficiency and accessibility, the run time
    cs = R.compare.crossSystem;
    rev1Share = NaN;
    if istable(cs.table) && any(cs.table.rule == "rev1")
        rev1Share = cs.table.crossShare(cs.table.rule == "rev1");
    end
    T = R.od.corridor.T;
    D = R.rep.D;
    N0 = size(D, 1);
    off = ~eye(N0, "logical") & isfinite(D) & D > 0;
    meanCost = sum(T(off) .* D(off)) / sum(T(off));
    effIntact = sum(1 ./ D(off)) / (N0 * (N0 - 1));
    acc0 = NaN;
    if isfield(R.compare, "decompositionInfo")
        acc0 = R.compare.decompositionInfo.baseline;
    end
    mins = NaN;
    if isfield(R, "timings") && isfield(R.timings, "total")
        mins = R.timings.total / 60;
    end
    runRows{i} = table(id, lab, runs(i).tau, runs(i).ridership, runs(i).removal, runs(i).gravity, ...
        runs(i).permutations, runs(i).isBaseline, cs.crossShare, rev1Share, sum(T(:)), meanCost, ...
        effIntact, acc0, mins, VariableNames=["id", "label", "tau", "ridership", "removal", ...
        "gravity", "permutations", "isBaseline", "crossShare", "crossShareRev1", "corridorTrips", ...
        "meanTripCost", "effIntact", "accessIntact", "runMinutes"]);
    % The run's DomiRank adjacency, metrics and comparability with the
    % baseline, as runSet.m records them (tracker row 40)
    runRows{i}.domirank = local_field(runs(i), "domirank", "");
    runRows{i}.metrics = strjoin(local_field(runs(i), "metrics", ""), " ");
    runRows{i}.comparable = local_field(runs(i), "comparable", true);
end
C = struct("runs", vertcat(runRows{:}), "rankings", vertcat(rankRows{:}), ...
    "scores", vertcat(scoreRows{:}), "K", opts.K, "baseline", runs(b).id, ...
    "reported", B.compare.topk.reported);
end


function T = local_atK(T, k, K)
%LOCAL_ATK  The fixed list of size k, one row per system in system order.
%   T is a top-k table of topkDiagnostics.m and K the number of systems; a
%   table without that list for every system is the error
%   compareConfigurations:lists.
T = T(T.listType == "fixed" & T.k == k, :);
T = sortrows(T, "systemIndex");
if height(T) ~= K
    error("compareConfigurations:lists", "Expected %d systems with a list of %d stations; found %d.", K, k, height(T));
end
end


function T = local_config(T, run)
%LOCAL_CONFIG  Add the configuration columns after the label.
%   T is a table with a label column and run an element of the run set;
%   tau, ridership, removal, gravity and isBaseline follow the label.
n = height(T);
T = addvars(T, repmat(run.tau, n, 1), repmat(run.ridership, n, 1), repmat(run.removal, n, 1), ...
    repmat(run.gravity, n, 1), repmat(run.isBaseline, n, 1), After="label", ...
    NewVariableNames=["tau", "ridership", "removal", "gravity", "isBaseline"]);
end


function v = local_field(run, name, default)
%LOCAL_FIELD  A field of one element of a run set, or a default.
%   v = LOCAL_FIELD(run, name, default) is run.(name), or default where the
%   run set (runSet.m) has no such field.
v = default;
if isfield(run, name)
    v = run.(name);
end
end
