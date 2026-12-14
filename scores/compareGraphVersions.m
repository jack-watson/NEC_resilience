function A = compareGraphVersions(runs, opts)
%COMPAREGRAPHVERSIONS  How each correction of the graph moves the headline statistics (tracker row 44).
%
%   A = COMPAREGRAPHVERSIONS(runs) takes runs of one configuration on
%   successive versions of the graph, in order, and gives each version's
%   headline statistics and the change at each step between consecutive
%   versions. In the rev2 set (tracker row 44) the versions are the 21 Jun
%   graph (Rev1's) with the Rev2 settings, then the 24 Oct, the 27 Oct and
%   the 4 Nov graph of the baseline: the runs graph21Jun, graph24Oct,
%   graph27Oct and baseline. The statistics, from compareConfigurations.m
%   applied to each run on its own:
%     overlapIC, kappaIC, spearmanIC   the run's isolated against its
%       connected ranking (top-K overlap, kappa and Spearman correlation
%       from its own top-k table, as Supplementary Table 2 reports them),
%       the mean over the layers
%     G_I, G_C, dG, S_I, S_C, dS   the scores by measure and phase (rho_r
%       in recovery, D_f in failure) on the corridor and on the layer under
%       the isolated and the connected order, and their differences, the
%       mean over the layers; nGain and nLoss, the cases whose corridor
%       difference dG is above or below zero
%   Every statistic is computed within its run, so the stations need not
%   be matched across the versions. A.rankings also compares the rankings
%   of consecutive versions on the stations both graphs hold, matched by
%   node name: the 24 Oct corrections merged or renamed 32 stations of the
%   21 Jun graph into 14, which that step leaves out of the comparison.
%
%   A = COMPAREGRAPHVERSIONS(runs, K=k) sets the list size of the overlaps
%   (default 10).
%
% INPUT
%   runs   the runs in version order: run folders or ids as loadRun.m takes
%          them (string array), or run states (cell array or struct array);
%          each must pass runSet.m's baseline rule (tau 0, summed
%          ridership, whole-station removal, the gravity model power 1.5,
%          the preset's DomiRank adjacency and the six metrics)
%
% OUTPUT
%   A  struct:
%     versions   one row per run: version (1, 2, ...), id, graphFile, N0
%                (stations), crossShare, effIntact, accessIntact, meanTripCost
%                (compareConfigurations.m's C.runs)
%     topk       one row per version and metric: overlapIC, kappaIC and
%                spearmanIC, the means over the layers
%     scores     one row per version, measure, phase and metric ("All" for
%                the six metrics pooled): the means of G_I, G_C, dG, S_I,
%                S_C and dS over the cases, nCases, nGain, nLoss
%     steps      one row per step and statistic: step ("<id> -> <id>"),
%                measure and phase ("" for the top-k statistics), metric,
%                statistic, before, after, change
%     rankings   one row per step, lens ("connected", "isolated") and
%                metric: nMatched, the stations matched over the layers, and
%                spearman, the mean over the layers of the Spearman
%                correlation of the two versions' values on the matched
%                stations (values rounded as rankStations.m ranks them)
%     K          the list size
%
%   Error: compareGraphVersions:runs (fewer than two runs).
%
% EXAMPLE (tracker row 44)
%   A = compareGraphVersions("rev2/" + ["graph21Jun", "graph24Oct", "graph27Oct", "baseline"]);
%   A.steps(A.steps.statistic == "overlapIC" & A.steps.metric == "RWBC", :)
%
% See also COMPARECONFIGURATIONS, RUNSET, MAKEANALYSISOUTPUTS.

arguments
    runs
    opts.K (1,1) double {mustBeInteger, mustBePositive} = 10
end
if isstring(runs) || ischar(runs)
    runs = cellstr(string(runs));
elseif isstruct(runs)
    runs = num2cell(runs);
end
n = numel(runs);
if n < 2
    error("compareGraphVersions:runs", "Two or more runs are needed, one per version of the graph.");
end
nm = necNames();
metricNames = nm.metrics.name.';
abbrev = nm.metrics.abbrev.';
[versions, topk, scores] = deal(table());
keep = cell(1, n);
for i = 1:n
    Ri = runs{i};
    if ~isstruct(Ri)
        Ri = loadRun(Ri);
    end
    S = runSet({Ri});
    C = compareConfigurations(S, K=opts.K);
    id = string(S(1).id);
    ru = C.runs;
    versions = [versions; table(i, id, string(Ri.cfg.graphFile), double(Ri.net.N0), ru.crossShare, ...
        ru.effIntact, ru.accessIntact, ru.meanTripCost, VariableNames=["version", "id", "graphFile", "N0", ...
        "crossShare", "effIntact", "accessIntact", "meanTripCost"])]; %#ok<AGROW>
    rk = C.rankings;
    for a = abbrev
        u = rk.metric == a;
        topk = [topk; table(i, id, a, mean(rk.overlapIC(u), "omitnan"), mean(rk.kappaIC(u), "omitnan"), ...
            mean(rk.spearmanIC(u), "omitnan"), VariableNames=["version", "id", "metric", "overlapIC", ...
            "kappaIC", "spearmanIC"])]; %#ok<AGROW>
    end
    sc = C.scores;
    for m = unique(sc.measure, "stable").'
        for p = ["recovery", "failure"]
            for a = ["All", abbrev]
                u = sc.measure == m & sc.phase == p;
                if a ~= "All"
                    u = u & sc.metric == a;
                end
                scores = [scores; table(i, id, m, p, a, mean(sc.G_I(u), "omitnan"), mean(sc.G_C(u), "omitnan"), ...
                    mean(sc.dG(u), "omitnan"), mean(sc.S_I(u), "omitnan"), mean(sc.S_C(u), "omitnan"), ...
                    mean(sc.dS(u), "omitnan"), nnz(u), nnz(u & sc.dG > 0), nnz(u & sc.dG < 0), ...
                    VariableNames=["version", "id", "measure", "phase", "metric", "G_I", "G_C", "dG", ...
                    "S_I", "S_C", "dS", "nCases", "nGain", "nLoss"])]; %#ok<AGROW>
            end
        end
    end
    % What the ranking comparison needs, rounded as rankStations.m ranks
    digits = Ri.cfg.ranking.significantDigits;
    v = struct("names", string(Ri.net.G.Nodes.Name), "layers", string(Ri.net.layers.name), ...
        "member", Ri.net.member, "stationIdx", {Ri.net.stationIdx}, "connected", struct(), "isolated", struct());
    for f = metricNames
        v.connected.(f) = local_round(Ri.metrics.connected.(f), digits);
        v.isolated.(f) = arrayfun(@(s) local_round(s.(f), digits), Ri.metrics.isolated, UniformOutput=false);
    end
    keep{i} = v;
    clear Ri S C
end

% The steps: each statistic before and after
steps = table();
for i = 1:n - 1
    step = versions.id(i) + " -> " + versions.id(i + 1);
    a = topk(topk.version == i, :);
    b = topk(topk.version == i + 1, :);
    for s = ["overlapIC", "kappaIC", "spearmanIC"]
        steps = [steps; table(repmat(step, height(a), 1), strings(height(a), 1), strings(height(a), 1), ...
            a.metric, repmat(s, height(a), 1), a.(s), b.(s), b.(s) - a.(s), VariableNames=["step", ...
            "measure", "phase", "metric", "statistic", "before", "after", "change"])]; %#ok<AGROW>
    end
    a = scores(scores.version == i, :);
    b = scores(scores.version == i + 1, :);
    [~, ia, ib] = intersect(a(:, ["measure", "phase", "metric"]), b(:, ["measure", "phase", "metric"]), "stable");
    for s = ["G_I", "G_C", "dG", "S_I", "S_C", "dS"]
        steps = [steps; table(repmat(step, numel(ia), 1), a.measure(ia), a.phase(ia), a.metric(ia), ...
            repmat(s, numel(ia), 1), a.(s)(ia), b.(s)(ib), b.(s)(ib) - a.(s)(ia), VariableNames=["step", ...
            "measure", "phase", "metric", "statistic", "before", "after", "change"])]; %#ok<AGROW>
    end
end

% Rankings of consecutive versions on the stations both hold (by name)
rankings = table();
for i = 1:n - 1
    step = versions.id(i) + " -> " + versions.id(i + 1);
    a = keep{i};
    b = keep{i + 1};
    for lens = ["connected", "isolated"]
        for j = 1:numel(metricNames)
            f = metricNames(j);
            rho = nan(numel(a.layers), 1);
            nMatch = 0;
            for k = 1:numel(a.layers)
                kb = find(b.layers == a.layers(k), 1);
                if isempty(kb)
                    continue
                end
                if lens == "connected"
                    ga = find(a.member(:, k));
                    gb = find(b.member(:, kb));
                    xa = a.connected.(f)(ga);
                    xb = b.connected.(f)(gb);
                else
                    ga = a.stationIdx{k};
                    gb = b.stationIdx{kb};
                    xa = a.isolated.(f){k};
                    xb = b.isolated.(f){kb};
                end
                [~, ia, ib] = intersect(a.names(ga), b.names(gb), "stable");
                nMatch = nMatch + numel(ia);
                if numel(ia) > 2
                    rho(k) = corr(xa(ia), xb(ib), Type="Spearman", Rows="complete");
                end
            end
            rankings = [rankings; table(step, lens, abbrev(j), nMatch, mean(rho, "omitnan"), ...
                VariableNames=["step", "lens", "metric", "nMatched", "spearman"])]; %#ok<AGROW>
        end
    end
end
A = struct("versions", versions, "topk", topk, "scores", scores, "steps", steps, ...
    "rankings", rankings, "K", opts.K);
end


function x = local_round(x, digits)
%LOCAL_ROUND  Values rounded to significant digits as rankStations.m ranks
%   them (D20); Inf or empty digits leave them as they are.
x = double(x(:));
if ~isempty(digits) && isfinite(digits)
    x = round(x, digits, "significant");
end
end
