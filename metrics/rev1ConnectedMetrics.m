function [R, info] = rev1ConnectedMetrics(G, opts)
%REV1CONNECTEDMETRICS  Rev1 connected-lens station metrics on the station graph G.
%
%   [R, info] = REV1CONNECTEDMETRICS(G) recomputes the six connected-lens
%   (NoN) importance metrics exactly as bosWashMain.m (Sections 3-4) does,
%   using the Rev1 functions on the single-layer graph G. It is the
%   reference against which the station-level PEG functions are checked at
%   tau = 0: runPEGStationMetrics.m stores it, and
%   tests/testPEGStationMetrics.m compares the PEG metrics with it.
%
%     degree           centrality(G, 'degree')
%     closeness        centrality(G, 'closeness', Cost = w)
%     betweenness      centrality(G, 'betweenness', Cost = w)
%     rwbc             rwbc(G, T) with T from gravityMdl(G, true, ...)
%     efficiencyDelta  1 - calcNodeRmImportance(.)/networkEfficiency(.)
%     domirank         domirank(G, 'Analytical', false), the DomiRank
%                      port's domirank.domirank since tracker row 31
%
%   [R, info] = REV1CONNECTEDMETRICS(G, EfficiencyGraph=Ge) computes
%   efficiencyDelta on Ge instead of G. In bosWashMain.m, params.G is
%   stored (line 58) BEFORE G's weights are switched to rail-segment
%   lengths (line 75) and is never updated, so the Rev1 connected-lens
%   efficiency loss (line 105) was computed with the haversine weights of
%   initBosWashGraph.m (since Rev2 row 18 loadNetwork.m, field Ghav), while
%   every other metric used segment lengths. Passing Ge = loadNetwork(path).Ghav
%   reproduces that as-run value.
%
%   The notes "line NNN" in the code give the line of Rev1's bosWashMain.m
%   that each statement reproduces.
%
% INPUTS
%   G     station graph prepared as in bosWashMain.m Sections 1-2:
%         G = loadNetwork(path).G (haversine loader weights replaced by
%         rescale(G.Edges.segment_km, 1, 2))
% NAME-VALUE OPTIONS
%   Metrics          [all six] names of the metrics to compute; other names
%                    are ignored
%   EfficiencyGraph  [G] graph used for efficiencyDelta (see above)
%
% OUTPUTS
%   R     struct with one N-by-1 field per computed metric, and with rwbc
%         OD, the N-by-N gravity trips
%   info  struct: timings, seconds per metric (betweenness, rwbc,
%         efficiencyDelta, domirank); gravity and rwbc, the info structs of
%         gravityMdl and rwbc (with rwbc); domirank, the DomiRank solve's
%         converged flag and sigma (with domirank)
%
% See also PEGSTATIONCENTRALITY, RUNPEGSTATIONMETRICS, RWBC, GRAVITYMDL,
%          CALCNODERMIMPORTANCE, NETWORKEFFICIENCY, domirank.domirank.

arguments
    G (1,1) graph
    opts.Metrics (1,:) string = ["degree", "closeness", "betweenness", ...
        "rwbc", "efficiencyDelta", "domirank"]
    opts.EfficiencyGraph = []
end
% The requested metrics; R and info are filled metric by metric.
want = @(name) any(opts.Metrics == name);
N = numnodes(G);
R = struct();
info = struct("timings", struct());

% Degree, closeness and betweenness: MATLAB's centrality() on G's costs.
if want("degree")
    R.degree = centrality(G, "degree");                                  % line 107
end
if want("closeness")
    R.closeness = centrality(G, "closeness", Cost = G.Edges.Weight);    % line 106
end
if want("betweenness")
    t0 = tic;
    R.betweenness = centrality(G, "betweenness", Cost = G.Edges.Weight);% line 97
    info.timings.betweenness = toc(t0);
end
% RWBC on the doubly constrained gravity trips of G (power law, alpha 1.5).
if want("rwbc")
    t0 = tic;
    % Line 81 calls gravityMdl(G, true, true); the edge assignment (third
    % argument) does not change the OD matrix, so it is skipped here.
    [T, ~, ginfo] = gravityMdl(G, true, false);
    [R.rwbc, rinfo] = rwbc(G, T, false);                                % line 83
    R.OD = T;
    info.gravity = ginfo;
    info.rwbc = rinfo;
    info.timings.rwbc = toc(t0);
end
% Efficiency loss on Ge (G unless EfficiencyGraph is given), with the
% intact graph's denominator N*(N-1).
if want("efficiencyDelta")
    t0 = tic;
    Ge = opts.EfficiencyGraph;
    if isempty(Ge)
        Ge = G;
    end
    % networkEfficiency.m's parameters, as bosWashMain.m set them;
    % isWeighted is not read (tracker row 39).
    params = struct();
    params.G = Ge;
    params.numNodes = N;
    params.isWeighted = true;
    params.resOpts.weightByRshpTF = false;                              % line 92
    R.efficiencyDelta = 1 - (calcNodeRmImportance(Ge, params, @networkEfficiency) ...
        ./ networkEfficiency(ones(N, 1), params));                      % line 105
    info.timings.efficiencyDelta = toc(t0);
end
% DomiRank: Rev1's call, the port on G's weighted adjacency with the
% Euler recursion and automatic sigma.
if want("domirank")
    t0 = tic;
    [conv, R.domirank, dinfo] = domirank.domirank(G, "Analytical", false);   % line 101
    info.domirank = struct("converged", conv, "sigma", dinfo.sigma);
    info.timings.domirank = toc(t0);
end
end
