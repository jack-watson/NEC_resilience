function [sigmaStar, objectiveValues, info] = optimal_sigma(G, varargin)
%OPTIMAL_SIGMA  Search sigma values for the most destructive attack order.
%
%   [SIGMASTAR, OBJECTIVE, INFO] = domirank.optimal_sigma(G) searches
%   IterationNo+1 equally spaced values of sigma from StartVal to
%   SigmaSafety/(-lambdaMin), both included (linspace), lambdaMin being
%   the minimum adjacency eigenvalue of G (domirank.find_eigenvalue). Each
%   DomiRank vector (domirank.domirank) is converted to a descending attack
%   order (domirank.generate_attack) and scored by the sampled
%   largest-connected-component curve of that attack
%   (domirank.network_attack_sampled with IncludeFinal true). The most
%   destructive order has the smallest objective; SIGMASTAR is its sigma,
%   the largest of tied minima, as in the Python code. G is a graph or
%   square adjacency matrix (domirank.to_adjacency) that must be
%   undirected and symmetric.
%
%   [...] = domirank.optimal_sigma(G, Name, Value, ...) sets the options:
%     Analytical  - DomiRank by sparse solve (true, default) or by Euler
%                   recursion (false).
%     EndVal      - the negative eigenvalue that bounds the grid, used in
%                   place of lambdaMin (default []: computed).
%     StartVal    - first sigma of the grid (default 1e-6).
%     IterationNo - number of grid intervals (default 100: 101 values).
%     Theta, Dt, Epsilon, MaxIter, CheckStep - passed to domirank.domirank
%                   (defaults 1, 0.1, 1e-5, 100 and 10; MaxIter is 1000 in
%                   domirank.domirank).
%     Sampling    - sampling of the attack curves (default 0: automatic;
%                   see domirank.network_attack_sampled).
%     SigmaSafety - top of the grid as a fraction of 1/(-lambdaMin), in
%                   (0,1) (default 0.9999).
%     UseParallel - evaluate the grid with parfor when Parallel Computing
%                   Toolbox is licensed and installed (default false).
%     Directed    - [] to infer (default), otherwise logical scalar; a
%                   directed network is an error.
%     Strong      - strong connectivity in the attack curves (default
%                   false; no effect, as directed networks are rejected).
%     Objective   - 'sum' (default), the sum of the sampled curve as in the
%                   Python code, or 'auc', its trapezoidal area over the
%                   fraction removed.
%     LegacyPythonEigenvalue - bound the grid with -lambdaMax, as the
%                   uploaded Python helper does (default false).
%     LegacyPythonAttack - Python attack sampling (default false).
%
%   Outputs:
%     SIGMASTAR - the chosen sigma.
%     OBJECTIVE - (IterationNo+1)-by-1 objective of each sigma of the grid;
%                 Inf where the DomiRank scores are not finite.
%     INFO      - struct with fields
%                   sigmaGrid         (IterationNo+1)-by-1 sigma values
%                   lambdaMin         the eigenvalue that bounds the grid
%                                     (-lambdaMax in legacy mode; EndVal
%                                     when given)
%                   sigmaUpper        SigmaSafety/(-lambdaMin), the top
%                   bestIndex         index of SIGMASTAR in sigmaGrid
%                   minimumObjective  the smallest objective
%                   converged         (IterationNo+1)-by-1 logical, the
%                                     CONVERGED output of domirank.domirank
%                   useParallel       whether parfor was used
%                   objective         'sum' or 'auc', in lower case
%                   sigmaFraction     SIGMASTAR as a fraction of
%                                     1/(-lambdaMin)
%                   legacyPythonEigenvalue, legacyPythonAttack  the options
%
%   Errors: domirank:DirectedOptimalSigma for a directed or non-symmetric
%   network; domirank:NoNegativeEigenvalue when lambdaMin (or EndVal) is
%   not negative, as for a network without links;
%   domirank:InvalidSigmaRange when StartVal exceeds the top of the grid;
%   domirank:SigmaSearchFailed when no sigma gives a finite objective.
%
%   See also domirank.domirank, domirank.find_eigenvalue,
%   domirank.generate_attack, domirank.network_attack_sampled.

p = inputParser;
p.FunctionName = 'domirank.optimal_sigma';
addParameter(p, 'Analytical', true, @(x) islogical(x) && isscalar(x));
addParameter(p, 'EndVal', [], @(x) isempty(x) || (isnumeric(x) && isscalar(x) && isfinite(x)));
addParameter(p, 'StartVal', 1e-6, @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x >= 0);
addParameter(p, 'IterationNo', 100, @(x) isnumeric(x) && isscalar(x) && x >= 1 && x == floor(x));
addParameter(p, 'Theta', 1, @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0);
addParameter(p, 'Dt', 0.1, @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0);
addParameter(p, 'Epsilon', 1e-5, @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0);
addParameter(p, 'MaxIter', 100, @(x) isnumeric(x) && isscalar(x) && x >= 1 && x == floor(x));
addParameter(p, 'CheckStep', 10, @(x) isnumeric(x) && isscalar(x) && x >= 1 && x == floor(x));
addParameter(p, 'Sampling', 0, @(x) isnumeric(x) && isscalar(x) && x >= 0 && x == floor(x));
addParameter(p, 'SigmaSafety', 0.9999, @(x) isnumeric(x) && isscalar(x) && x > 0 && x < 1);
addParameter(p, 'UseParallel', false, @(x) islogical(x) && isscalar(x));
addParameter(p, 'Directed', [], @(x) isempty(x) || (islogical(x) && isscalar(x)) || (isnumeric(x) && isscalar(x) && isfinite(x) && ismember(x, [0 1])));
addParameter(p, 'Strong', false, @(x) islogical(x) && isscalar(x));
addParameter(p, 'Objective', 'sum', @(x) (ischar(x) || (isstring(x) && isscalar(x))) && any(strcmpi(x, {'sum','auc'})));
addParameter(p, 'LegacyPythonEigenvalue', false, @(x) islogical(x) && isscalar(x));
addParameter(p, 'LegacyPythonAttack', false, @(x) islogical(x) && isscalar(x));
parse(p, varargin{:});
opts = p.Results;

% The scalar spectral bound needs an undirected, symmetric network.
[A, meta] = domirank.to_adjacency(G, 'Directed', opts.Directed);
if meta.directed || ~meta.isSymmetric
    error('domirank:DirectedOptimalSigma', ...
        ['Automatic optimal-sigma search uses the symmetric-network spectral bound. ' ...
         'Supply Sigma directly for directed/non-symmetric networks.']);
end

% The eigenvalue that bounds the grid: lambdaMin (-lambdaMax in legacy
% mode) unless EndVal gives it.
if isempty(opts.EndVal)
    lambdaMin = domirank.find_eigenvalue(A, ...
        'LegacyPythonMode', opts.LegacyPythonEigenvalue);
else
    lambdaMin = opts.EndVal;
end
if lambdaMin >= 0
    error('domirank:NoNegativeEigenvalue', ...
        'EndVal/lambdaMin must be negative to define a positive convergence interval.');
end

% The grid: IterationNo+1 values from StartVal to SigmaSafety/(-lambdaMin).
sigmaUpper = opts.SigmaSafety / (-lambdaMin);
if opts.StartVal > sigmaUpper
    error('domirank:InvalidSigmaRange', 'StartVal exceeds the upper sigma boundary.');
end
sigmaGrid = linspace(opts.StartVal, sigmaUpper, opts.IterationNo + 1).';
objectiveValues = Inf(size(sigmaGrid));
converged = false(size(sigmaGrid));

% The objective of each sigma (score_sigma), with parfor if asked and
% available.
useParallel = opts.UseParallel && has_parallel_toolbox();
if useParallel
    parfor i = 1:numel(sigmaGrid)
        [objectiveValues(i), converged(i)] = score_sigma(A, sigmaGrid(i), opts);
    end
else
    for i = 1:numel(sigmaGrid)
        [objectiveValues(i), converged(i)] = score_sigma(A, sigmaGrid(i), opts);
    end
end

% The smallest finite objective and its sigma.
finiteMask = isfinite(objectiveValues);
if ~any(finiteMask)
    error('domirank:SigmaSearchFailed', 'No sigma candidate produced a finite attack objective.');
end
minimumValue = min(objectiveValues(finiteMask));
minIndices = find(objectiveValues == minimumValue);
bestIndex = minIndices(end); % match Python: choose final tied minimum
sigmaStar = sigmaGrid(bestIndex);

info = struct();
info.sigmaGrid = sigmaGrid;
info.lambdaMin = lambdaMin;
info.sigmaUpper = sigmaUpper;
info.bestIndex = bestIndex;
info.minimumObjective = minimumValue;
info.converged = converged;
info.useParallel = useParallel;
info.objective = lower(opts.Objective);
info.sigmaFraction = sigmaStar / (1 / (-lambdaMin));
info.legacyPythonEigenvalue = opts.LegacyPythonEigenvalue;
info.legacyPythonAttack = opts.LegacyPythonAttack;
end

function [objective, didConverge] = score_sigma(A, sigma, opts)
%SCORE_SIGMA  Attack objective of the DomiRank order at one sigma.
%   [OBJECTIVE, DIDCONVERGE] = SCORE_SIGMA(A, SIGMA, OPTS) computes DomiRank
%   of the adjacency matrix A at SIGMA with the solver options in OPTS (the
%   parsed options of optimal_sigma), attacks A in descending score order
%   and returns the objective (OPTS.Objective) of the largest-component
%   curve and the CONVERGED flag of the solve. Non-finite scores give
%   OBJECTIVE = Inf.
[didConverge, scores] = domirank.domirank(A, ...
    'Analytical', opts.Analytical, ...
    'Sigma', sigma, ...
    'Theta', opts.Theta, ...
    'Dt', opts.Dt, ...
    'Epsilon', opts.Epsilon, ...
    'MaxIter', opts.MaxIter, ...
    'CheckStep', opts.CheckStep);
if any(~isfinite(scores))
    objective = Inf;
    return;
end
attack = domirank.generate_attack(scores);
[lcc, ~, fraction] = domirank.network_attack_sampled(A, attack, ...
    'Sampling', opts.Sampling, ...
    'Strong', opts.Strong, ...
    'IncludeFinal', true, ...
    'LegacyPythonMode', opts.LegacyPythonAttack);
if strcmpi(opts.Objective, 'auc')
    objective = trapz(fraction, lcc);
else
    objective = sum(lcc);
end
end

function tf = has_parallel_toolbox()
%HAS_PARALLEL_TOOLBOX  True if Parallel Computing Toolbox is available.
%   TF = HAS_PARALLEL_TOOLBOX() is true when the toolbox is licensed and
%   installed (ver('parallel') is not empty), false if the check errors.
try
    tf = license('test', 'Distrib_Computing_Toolbox') && ~isempty(ver('parallel'));
catch
    tf = false;
end
end
