function [M, info, pegSummary] = pegMetricsAtTau(G, S, tau, opts)
%PEGMETRICSATTAU  Build the PEG at one transfer penalty and compute station metrics.
%
%   [M, info, pegSummary] = PEGMETRICSATTAU(G, S, tau) builds the
%   platform-expanded graph of G with the layers S at transfer penalty tau
%   (buildPEG.m with its default options: connectors cost the G cost plus
%   tau, excluded within-layer edges kept) and returns the station-level
%   metrics of pegStationCentrality.m with its default options: all six
%   metrics, the RWBC trips from the gravity model on the tau-penalized
%   station distances (recomputed for each tau) and Rev1's DomiRank
%   settings. It is the unit of work of runPEGStationMetrics.m, one tau per
%   call, and can run on a parallel worker (parfeval). It stays until the
%   experiment runner replaces runPEGStationMetrics.m (tracker row 46).
%
%   [M, info, pegSummary] = PEGMETRICSATTAU(G, S, tau, CentralityArgs=args)
%   passes the name-value pairs in the cell args to pegStationCentrality.m.
%
%   buildPEG.m warns at tau = 0 that MATLAB's centrality() and weighted
%   adjacency() cannot handle H's zero-cost transfers; the peg* functions
%   can, so the warning is turned off for the build and on after it (on,
%   whatever its state before).
%
% INPUTS
%   G    station graph with the analysis costs: net.G of loadNetwork.m,
%        costs rescale(segment_km, 1, 2) (bosWashMain.m Sections 1-2)
%   S    K-by-1 cell of layer subgraphs of G, net.S (splitByLayers.m)
%   tau  nonnegative scalar transfer penalty, in units of the G costs
%        (hop-equivalents)
% NAME-VALUE OPTIONS
%   CentralityArgs  [{}] cell of name-value pairs for pegStationCentrality
%                   (e.g. {"Metrics", ["degree", "closeness"]}); Verbose is
%                   always false
%
% OUTPUTS
%   M           pegStationCentrality's metrics struct: the metrics, D and
%               alive, and OD when RWBC is computed
%   info        pegStationCentrality's info (timings, gravity, DomiRank, E0)
%   pegSummary  struct: tau, and buildPEG's counts and validation
%
% See also RUNPEGSTATIONMETRICS, BUILDPEG, PEGSTATIONCENTRALITY.

arguments
    G (1,1) graph
    S cell
    tau (1,1) double {mustBeNonnegative}
    opts.CentralityArgs cell = {}
end
% The PEG at tau, the zero-cost-transfer warning off for the build.
warning("off", "buildPEG:zeroTau");     % tau = 0 is handled by the peg* functions
[H, peg] = buildPEG(G, tau, Layers=S, Verbose=false);
warning("on", "buildPEG:zeroTau");
% The station metrics on the PEG, then the PEG's counts and checks.
[M, info] = pegStationCentrality(H, peg, opts.CentralityArgs{:}, Verbose=false);
pegSummary = struct("tau", tau, "counts", peg.counts, "validation", peg.validation);
end
