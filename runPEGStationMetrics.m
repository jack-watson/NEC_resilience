%% runPEGStationMetrics.m  Station-level metrics on the platform-expanded graph
%
% Rev2 (comment 3): computes station-to-station distances and
% the six connected-lens importance metrics (degree, closeness,
% betweenness, RWBC, single-node efficiency loss, DomiRank) on the
% platform-expanded L-space graph (PEG) for each transfer penalty
%     tau in {0, 1, 2, 4, 8}  (hop-equivalents of the [1, 2] edge costs),
% with the gravity-model OD recomputed on the tau-penalized distances.
% It also recomputes the Rev1 reference metrics on the single-layer graph
% G, which tests/testPEGStationMetrics.m compares with the tau = 0 PEG.
% The metrics take the defaults of pegStationCentrality.m and
% rev1ConnectedMetrics.m, Rev1's settings (e.g. DomiRank on the weighted
% adjacency by the Euler recursion), not those of a necConfig preset. The
% script stays until the experiment runner replaces it (tracker row 46).
%
% Run it from the repository root, or with run() from anywhere: it puts
% the code folders on the path itself (necPaths). corr needs the
% Statistics and Machine Learning Toolbox; with the Parallel Computing
% Toolbox it uses the current parallel pool, or opens the default one.
%
% Graph: the configured graph, necConfig("rev2").graphFile (tracker row
% 19), or the graph file in a variable graphFile set before running, e.g.
%     graphFile = necConfig("rev1").graphFile; runPEGStationMetrics
%
% Output (one file): results/PEG_station_metrics_graph<graph tag>_<run
% date>.mat, the graph tag being the date in the graph file's name, e.g.
% 04Nov2026 (from 5 Nov 2026; the run of 24 Oct, on the Rev1 graph, is
% PEG_station_metrics_24Oct2026.mat), with
%   graphFile      graph file read (absolute path), and graphSha256, its
%                  SHA-256
%   taus           1-by-5 transfer penalties
%   stationNames   N-by-1 station names (G order)
%   metricNames    the six metric names (field names of M)
%   M              1-by-5 struct array of station metrics, one per tau
%                  (fields: the six metrics, D = station distances,
%                  OD = gravity trips, alive)
%   info           1-by-5 struct array (pegStationCentrality.m: tau,
%                  timings, E0, the state graph's size and the gravity,
%                  RWBC, betweenness and DomiRank diagnostics)
%   pegSummary     1-by-5 struct array (buildPEG counts and validation)
%   rev1           Rev1 metrics on G with rail-segment weights
%   rev1Info       their information (rev1ConnectedMetrics.m: gravity
%                  model, RWBC, DomiRank, timings)
%   rev1AsRunEff   efficiencyDelta exactly as Rev1 ran it (haversine
%                  weights; see rev1ConnectedMetrics.m)
%   summary        table: Spearman rank correlation of each metric with
%                  its tau = 0 value, corridor efficiency relative to
%                  tau = 0, cross-system trip share
%
% Run time (24 Oct 2026 run): about 15 minutes per tau on one worker,
% roughly 9 minutes for the gravity OD plus RWBC and 6 minutes for the
% 1,659 station removals of the efficiency loss. With a parallel pool of
% at least 7 workers the five tau values and the two Rev1 references run
% side by side, and the whole script takes about 16 minutes.

%% 0. Configuration -------------------------------------------------------
root        = necPaths();                           % NEC code folders on the path; the repository root (tracker row 18)
if ~exist("graphFile", "var")
    graphFile = necConfig("rev2").graphFile;        % the configured graph, from the repository root (tracker row 19)
end
taus        = [0 1 2 4 8];                          % transfer penalties
useParallel = true;      % parfeval over tau if Parallel Computing Toolbox is available
outDir      = fullfile(root, "results");
graphTag    = string(regexp(graphFile, "BosWash_graph_(\w+)\.mat", "tokens", "once"));   % e.g. 04Nov2026
if isempty(graphTag), [~, graphTag] = fileparts(graphFile); end
outFile     = fullfile(outDir, "PEG_station_metrics_graph" + graphTag + "_" + ...
    string(datetime("now", "Format", "ddMMMyyyy")) + ".mat");

%% 1. Data, as in NEC_main.m Section 1 (bosWashMain.m Sections 1, 2 and 4) --
net = loadNetwork(graphFile);                    % graph, weights and layers (tracker row 18)
graphSha256 = fileSha256(net.file);              % identifies the graph version in the results
fprintf("Graph: %s\n", net.file);
Ghav = net.Ghav;                                 % rescaled haversine; kept for the as-run Rev1 efficiency loss
G = net.G;                                       % Rev1: rail-segment lengths in [1, 2]
S = net.S;                                       % the 15 layers (isolated-lens subgraphs), splitByLayers
stationNames = string(G.Nodes.Name);
metricNames  = ["degree", "closeness", "betweenness", "rwbc", "efficiencyDelta", "domirank"];
nT = numel(taus);

%% 2. Rev1 reference and PEG metrics for each tau ---------------------------
% With a pool, the two Rev1 references and the five tau values run as
% parallel tasks (parfeval); otherwise one after another. M, info and
% pegSummary grow by one element per tau: their fields come from
% pegMetricsAtTau.m, so they are not preallocated (SAGROW)
tStart = tic;
canPar = useParallel && license("test", "Distrib_Computing_Toolbox");
if canPar
    pool = gcp();                                % opens the default pool if none
    fRef = parfeval(pool, @rev1ConnectedMetrics, 2, G);
    fAsRun = parfeval(pool, @rev1ConnectedMetrics, 2, G, ...
        "Metrics", "efficiencyDelta", "EfficiencyGraph", Ghav);
    fTau = parallel.FevalFuture.empty;
    for t = 1:nT
        fTau(t) = parfeval(pool, @pegMetricsAtTau, 3, G, S, taus(t));
    end
    [rev1, rev1Info] = fetchOutputs(fRef);
    rev1AsRun = fetchOutputs(fAsRun);
    for t = 1:nT
        [M(t), info(t), pegSummary(t)] = fetchOutputs(fTau(t)); %#ok<SAGROW>
    end
else
    [rev1, rev1Info] = rev1ConnectedMetrics(G);
    rev1AsRun = rev1ConnectedMetrics(G, Metrics="efficiencyDelta", EfficiencyGraph=Ghav);
    for t = 1:nT
        [M(t), info(t), pegSummary(t)] = pegMetricsAtTau(G, S, taus(t)); %#ok<SAGROW>
    end
end
rev1AsRunEff = rev1AsRun.efficiencyDelta;
fprintf("Computed Rev1 reference and %d tau values in %.1f min\n", nT, toc(tStart) / 60);

%% 3. Summary: how much each metric's ranking moves with tau --------------
% Spearman rank correlation of each tau's station values with tau = 0;
% corridor efficiency of the intact network relative to tau = 0; share of
% gravity trips between stations that share no system (cross-system).
% Layer membership of the stations, and the pairs that share a layer
N = numel(stationNames);
memb = false(N, numel(S));
for k = 1:numel(S)
    memb(ismember(stationNames, string(S{k}.Nodes.Name)), k) = true;
end
shareSys = (double(memb) * double(memb).') > 0;    % station pairs with a common system
summary = table(taus.', 'VariableNames', "tau");
% Spearman correlation with the tau = 0 values (M(1)), metric by metric
for name = metricNames
    rho = nan(nT, 1);
    for t = 1:nT
        rho(t) = corr(M(t).(name), M(1).(name), "Type", "Spearman", "Rows", "complete");
    end
    summary.("spearman_" + name) = rho;
end
% Intact efficiency relative to tau = 0, and the cross-system trip share
summary.efficiencyRatio = arrayfun(@(t) info(t).E0 / info(1).E0, 1:nT).';
summary.crossSystemTripShare = arrayfun(@(t) sum(M(t).OD(~shareSys), "all") / ...
    sum(M(t).OD, "all"), 1:nT).';
disp(summary)

%% 4. Save -----------------------------------------------------------------
% One MAT-file (v7.3) in results/, with the graph file as read
if ~isfolder(outDir), mkdir(outDir); end
graphFile = net.file;                            % as read (absolute path)
save(outFile, "graphFile", "graphSha256", "taus", "stationNames", "metricNames", "M", "info", "pegSummary", ...
    "rev1", "rev1Info", "rev1AsRunEff", "summary", "-v7.3");
fprintf("Saved %s\n", outFile);
