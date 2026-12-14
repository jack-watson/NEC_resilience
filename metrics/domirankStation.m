function [score, dg] = domirankStation(g, settings)
%DOMIRANKSTATION  DomiRank of one network under the NEC settings, with its diagnostics.
%
%   [score, dg] = DOMIRANKSTATION(g, settings) computes DomiRank
%   centrality (Engsig et al. 2024) on the graph g, which is the corridor
%   graph G, a layer subgraph S{k}, or the station graph merged from the
%   platform-expanded graph (pegStationCentrality.m, D7). It uses the
%   DomiRank port in external/DomiRank (package +domirank). The settings
%   are cfg.domirank (necConfig.m):
%     adjacency    "weighted": the edge weights of g, as Rev1 ran it; for G
%                  and S{k} these are the costs rescale(segment_km, 1, 2) |
%                  "binary": 1 for every pair of linked stations (D22)
%     solver       "iterative": the Euler recursion of Rev1, with dt,
%                  epsilon, maxIter and checkStep | "analytical": the sparse
%                  solve of (I + sigma*A)*Gamma = sigma*A*1, the steady state
%                  of DomiRank's dynamics (D34)
%     bound        top of the sigma grid: "lambdaMin", the paper's
%                  convergence bound 1/|lambda_min| of A, as Rev1 (D34) |
%                  "lambdaMax", 1/lambda_max, the bound of the authors'
%                  Python code; the two agree for bipartite networks
%     gridIntervals, gridStart, gridSafety   the sigma grid: gridIntervals + 1
%                  values from gridStart to gridSafety times the bound (101
%                  values from sigma = 1e-6 to 0.9999 times the bound)
%     sampling, objective   the objective of the sigma search: the stations
%                  are removed in descending DomiRank order, the size of the
%                  largest component relative to the intact one is evaluated
%                  every `sampling` removals (0: every removal below 100
%                  stations, every floor(N/100) otherwise), and "sum" adds
%                  those values, as the authors' code does ("auc": the
%                  trapezoidal area, with search "port" only). The sigma with
%                  the smallest objective is chosen; of tied minima the
%                  largest sigma. The objective scores the same kind of
%                  quantity as the giant-component stress test (D22).
%     search       how ties are decided in the search: "port", as the port
%                  and the authors' code (domirank.optimal_sigma): the attack
%                  follows the raw scores, ties in node order, and the
%                  objective is a floating-point sum | "rounded" (D37): the
%                  attack follows the scores rounded to 12 significant
%                  digits, as rankings are under D20, so stations whose
%                  scores differ only by floating-point noise are removed in
%                  node order, and the objective is compared as whole
%                  station counts (the sum of the largest-component sizes),
%                  so equal objectives tie exactly. Grid, solves, sampling
%                  and choice are the port's.
%   Fields missing from settings take the Rev1 values: weighted, iterative,
%   lambdaMin, 100, 1e-6, 0.9999, 0, "sum", "port", and dt 0.1, epsilon
%   1e-5, maxIter 1000, checkStep 10. The search and the final solve use the
%   same solver. With the Rev1 settings the scores and the port's info
%   struct equal those of Rev1's call domirank(g, "Analytical", false) bit
%   for bit (decision D32, tier 1): the search is the one that call makes.
%
%   score = DOMIRANKSTATION(g) takes the Rev1 value of every setting.
%
%   Errors: domirankStation:setting for an unknown setting or value, and
%   for search "rounded" with objective "auc"; under search "rounded",
%   domirankStation:spectrum when the adjacency has no negative eigenvalue
%   and domirankStation:search when no sigma of the grid gives finite
%   scores. Under search "port" the port raises its own errors.
%
% OUTPUTS
%   score  numnodes(g)-by-1 DomiRank scores (not rounded)
%   dg     diagnostics of the network, the fields of one row of the DomiRank
%          table of stationMetrics.m:
%            nStations, nLinks, nComponents    size of g; linked station pairs
%            adjacency, solver, bound, search  the settings used
%            lambdaMin, lambdaMax, bipartite   spectrum of A (bipartite: the
%                                              spectrum is symmetric)
%            sigmaBound    1/|lambda_min|, the paper's bound
%            gridTop       the largest sigma searched
%            sigma, share  the chosen sigma, and sigma/sigmaBound
%            gridIndex, gridPoints, atGridTop  position of sigma in the grid
%            tiedMinima    grid values that share the smallest objective
%            objective     the search objective at sigma
%            gridSolved    grid values whose solve the port reports converged
%            converged, iterations, residual, message   the final solve: the
%                          port's flag (analytical: a small residual); Euler
%                          steps (1 for the analytical solve); the mean
%                          absolute residual of (I + sigma*A)*Gamma = sigma*A*1
%            deviation     largest |score - exact| over the largest |exact|,
%                          exact the analytical solution at the same sigma
%                          (0 for the analytical solver)
%            seconds       run time
%          and three fields that are not in the table: info, the port's info
%          struct (with autoSigma and optimalSigmaInfo as an automatic-sigma
%          call sets them; under "rounded" optimalSigmaInfo also holds the
%          counts); grid and objectiveCurve, the sigma values searched and
%          their objective.
%
% EXAMPLE
%   cfg = necConfig("rev2");            % binary, analytical, rounded
%   net = loadNetwork(cfg);
%   [d, dg] = domirankStation(net.G, cfg.domirank);
%
% See also STATIONMETRICS, PEGSTATIONCENTRALITY, NECCONFIG,
%          domirank.domirank, domirank.optimal_sigma, domirank.find_eigenvalue.

arguments
    g (1,1) graph
    settings (1,1) struct = struct()
end

% Settings, with Rev1's values for missing fields (checked).
s = local_settings(settings);
t0 = tic;                              % run time, dg.seconds

% --- Adjacency --------------------------------------------------------------
if s.adjacency == "weighted"
    A = adjacency(g, "weighted");      % what the port reads from a weighted graph
else
    A = spones(adjacency(g));          % one per linked pair (D22)
end
A = sparse(double(A));                 % one numeric class for both rules

% --- Automatic sigma, then the scores at that sigma ---------------------------
% The arguments are those domirank.domirank passes to its own search when
% called without a sigma, so that the Rev1 settings reproduce Rev1's call.
analytical = s.solver == "analytical";
solve = {'Analytical', analytical, 'Theta', 1, 'Dt', s.dt, 'Epsilon', s.epsilon, ...
    'MaxIter', s.maxIter, 'CheckStep', s.checkStep};
if s.search == "port"
    [sigma, objectiveCurve, sinfo] = domirank.optimal_sigma(A, solve{:}, ...
        'Sampling', s.sampling, 'IterationNo', s.gridIntervals, 'StartVal', s.gridStart, ...
        'SigmaSafety', s.gridSafety, 'UseParallel', false, 'Directed', false, ...
        'Objective', char(s.objective), 'LegacyPythonEigenvalue', s.bound == "lambdaMax", ...
        'LegacyPythonAttack', false);
    tied = nnz(objectiveCurve == min(objectiveCurve));   % minima of the grid
else
    [sigma, objectiveCurve, sinfo] = local_roundedSearch(A, s, solve);
    tied = nnz(sinfo.counts == min(sinfo.counts));       % ties in stations
end
% The final solve at the chosen sigma.
[converged, score, info] = domirank.domirank(A, solve{:}, 'Sigma', sigma);
info.autoSigma = true;                 % as the automatic-sigma call records them
info.optimalSigmaInfo = sinfo;

% --- Diagnostics -------------------------------------------------------------
% The two ends of A's spectrum: the search found one, the other is
% computed here.
if s.bound == "lambdaMin"
    lambdaMin = sinfo.lambdaMin;
    lambdaMax = -domirank.find_eigenvalue(A, 'LegacyPythonMode', true);
else
    lambdaMin = domirank.find_eigenvalue(A);
    lambdaMax = -sinfo.lambdaMin;      % the legacy search stores -lambda_max
end
% Deviation of the Euler scores from the exact solution at the same sigma,
% relative to its largest value (0 for the analytical solve).
if analytical
    deviation = 0;
else
    exact = (speye(size(A, 1)) + sigma .* A) \ (sigma .* (A * ones(size(A, 1), 1)));
    deviation = max(abs(score - exact)) / max(abs(exact));
end

% The diagnostics, in the column order of stationMetrics.m's DomiRank
% table, then info, grid and objectiveCurve.
dg = struct();
dg.nStations = numnodes(g);
dg.nLinks = nnz(triu(A, 1));
dg.nComponents = max([0, conncomp(g)]);   % 0 for a graph without nodes
dg.adjacency = s.adjacency;
dg.solver = s.solver;
dg.bound = s.bound;
dg.search = s.search;
dg.lambdaMin = lambdaMin;
dg.lambdaMax = lambdaMax;
dg.bipartite = abs(lambdaMin + lambdaMax) <= 1e-9 * max(1, abs(lambdaMax));
dg.sigmaBound = 1 / (-lambdaMin);
dg.gridTop = sinfo.sigmaUpper;
dg.sigma = sigma;
dg.share = sigma / dg.sigmaBound;
dg.gridIndex = sinfo.bestIndex;
dg.gridPoints = numel(sinfo.sigmaGrid);
dg.atGridTop = sinfo.bestIndex == numel(sinfo.sigmaGrid);
dg.tiedMinima = tied;
dg.objective = sinfo.minimumObjective;
dg.gridSolved = nnz(sinfo.converged);
dg.converged = converged;
dg.iterations = info.iterations;
dg.residual = info.residual;
dg.deviation = deviation;
dg.message = string(info.message);
dg.seconds = toc(t0);
dg.info = info;
dg.grid = sinfo.sigmaGrid;
dg.objectiveCurve = objectiveCurve;
end


function [sigma, objective, sinfo] = local_roundedSearch(A, s, solve)
%LOCAL_ROUNDEDSEARCH  The port's sigma search (domirank.optimal_sigma) with
%   the two tie rules of search "rounded" (D37): the attack follows the
%   scores rounded to 12 significant digits, and the objective is compared
%   as whole station counts, so equal objectives tie exactly. The grid, the
%   solves, the attack sampling and the choice of the largest of the tied
%   sigmas are the port's; sinfo has the fields of the port's search info,
%   with the counts and the intact component's size added.
%   A is the adjacency, s the settings (local_settings), solve the solver's
%   name-value pairs; sigma is the chosen value and objective the
%   objective over the grid (counts / c0), as the port's objectiveCurve.
lambdaMin = domirank.find_eigenvalue(A, 'LegacyPythonMode', s.bound == "lambdaMax");
% lambdaMin is -lambda_max under bound "lambdaMax" (the port's legacy
% mode); a value >= 0 leaves sigma without a bound.
if lambdaMin >= 0
    error("domirankStation:spectrum", "The adjacency has no negative eigenvalue, so sigma has no bound.");
end
% The port's grid: gridIntervals + 1 values from gridStart to gridSafety
% times the bound.
sigmaUpper = s.gridSafety / (-lambdaMin);
grid = linspace(s.gridStart, sigmaUpper, s.gridIntervals + 1).';
c0 = domirank.get_component_size(A);   % size of the intact largest component
counts = inf(size(grid));
solved = false(size(grid));
% For each sigma: the scores, the attack in descending order of the scores
% rounded to 12 significant digits (ties in node order), and the sum of the
% largest-component sizes along it, in stations (lcc is a share of c0).
% Non-finite scores leave the count at Inf.
for i = 1:numel(grid)
    [solved(i), x] = domirank.domirank(A, solve{:}, 'Sigma', grid(i));
    if any(~isfinite(x))
        continue
    end
    attack = domirank.generate_attack(round(x, 12, "significant"));
    lcc = domirank.network_attack_sampled(A, attack, 'Sampling', s.sampling, 'IncludeFinal', true);
    counts(i) = sum(round(lcc .* c0));   % largest-component sizes in stations
end
if ~any(isfinite(counts))
    error("domirankStation:search", "No sigma of the grid gave finite scores.");
end
best = find(counts == min(counts), 1, "last");   % the port's rule: the largest tied sigma
sigma = grid(best);
objective = counts ./ c0;              % as the port reports it: shares of c0
% The fields of the port's search info, with the counts and c0 added.
sinfo = struct("sigmaGrid", grid, "lambdaMin", lambdaMin, "sigmaUpper", sigmaUpper, ...
    "bestIndex", best, "minimumObjective", objective(best), "converged", solved, ...
    "useParallel", false, "objective", 'sum', "sigmaFraction", sigma / (1 / (-lambdaMin)), ...
    "legacyPythonEigenvalue", s.bound == "lambdaMax", "legacyPythonAttack", false, ...
    "search", 'rounded', "counts", counts, "componentSize", c0);
end


function s = local_settings(in)
%LOCAL_SETTINGS  The settings with Rev1's values for missing fields, checked.
%   s = LOCAL_SETTINGS(in) returns every setting, the fields of in over
%   Rev1's values, text values as strings; an unknown field or value is
%   the error domirankStation:setting.
s = struct("adjacency", "weighted", "solver", "iterative", "bound", "lambdaMin", ...
    "gridIntervals", 100, "gridStart", 1e-6, "gridSafety", 0.9999, "sampling", 0, ...
    "objective", "sum", "search", "port", "dt", 0.1, "epsilon", 1e-5, "maxIter", 1000, ...
    "checkStep", 10);
% The caller's fields over the defaults; an unknown field is an error.
for f = string(fieldnames(in)).'
    if ~isfield(s, f)
        error("domirankStation:setting", "Unknown DomiRank setting ""%s"".", f);
    end
    s.(f) = in.(f);
end
% Text settings as strings, each one of its allowed values.
for f = ["adjacency", "solver", "bound", "objective", "search"]
    s.(f) = string(s.(f));
end
allowed = struct("adjacency", ["weighted", "binary"], "solver", ["iterative", "analytical"], ...
    "bound", ["lambdaMin", "lambdaMax"], "objective", ["sum", "auc"], "search", ["port", "rounded"]);
for f = string(fieldnames(allowed)).'
    if ~isscalar(s.(f)) || ~ismember(s.(f), allowed.(f))
        error("domirankStation:setting", "DomiRank %s ""%s"" is not one of: %s.", f, ...
            strjoin(string(s.(f)), " "), strjoin(allowed.(f), ", "));
    end
end
% Search "rounded" compares whole station counts: only the sum objective.
if s.search == "rounded" && s.objective ~= "sum"
    error("domirankStation:setting", "DomiRank search ""rounded"" counts stations, so its objective is ""sum"".");
end
end
