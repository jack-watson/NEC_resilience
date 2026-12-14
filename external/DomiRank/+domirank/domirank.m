function [converged, Gamma, info] = domirank(G, varargin)
%DOMIRANK  Compute DomiRank Centrality analytically or iteratively.
%
%   [CONVERGED, GAMMA, INFO] = domirank.domirank(G, 'Sigma', SIGMA)
%   returns the DomiRank scores GAMMA of the nodes of G at the competition
%   parameter SIGMA. The analytical calculation (the default) solves
%       (I + sigma*A)*Gamma = sigma*theta*A*ones(N,1)
%   without explicitly forming a matrix inverse (sparse backslash). The
%   iterative calculation applies the explicit Euler recursion
%       Gamma = Gamma + (sigma*A*(theta*ones(N,1) - Gamma) - Gamma)*Dt
%   from Gamma = ones(N,1)/N.
%
%   [CONVERGED, GAMMA, INFO] = domirank.domirank(G), or with Sigma empty,
%   first chooses SIGMA with domirank.optimal_sigma. The search receives
%   Analytical, Theta, Dt, Epsilon, MaxIter, CheckStep, Sampling,
%   IterationNo, UseParallel, OptimalObjective (as Objective),
%   LegacyPythonEigenvalue, LegacyPythonAttack and the Directed flag
%   resolved for G; its other options keep their defaults.
%
%   [...] = domirank.domirank(G, Name, Value, ...) sets the options below.
%
%   Required input:
%     G - graph, digraph, or square adjacency matrix with N nodes; edge
%         weights are used (domirank.to_adjacency).
%
%   Name-value options:
%     Analytical  - true (sparse linear solve, default) or false (Euler
%                   recursion).
%     Sigma       - nonnegative competition parameter (default []: search
%                   for the optimal value using domirank.optimal_sigma).
%     Theta       - domination threshold/rescaling parameter (default 1).
%     Dt          - Euler time step (default 0.1).
%     Epsilon     - iterative convergence tolerance (default 1e-5): the
%                   recursion has converged when the mean absolute update,
%                   norm(delta,1)/N, falls below Dt*Epsilon.
%     MaxIter     - maximum Euler iterations (default 1000).
%     CheckStep   - diagnostic interval (default 10): the convergence and
%                   divergence checks run every CheckStep iterations and at
%                   the first.
%     Directed    - [] to infer (default), otherwise logical scalar; see
%                   domirank.to_adjacency.
%     Sampling    - attack sampling used only when Sigma is empty (default
%                   0: automatic; see domirank.network_attack_sampled).
%     IterationNo - sigma-grid intervals used only when Sigma is empty
%                   (default 100).
%     UseParallel - parallel sigma search when Sigma is empty (default
%                   false).
%     OptimalObjective - 'sum' (Python-compatible, default) or 'auc'.
%     LegacyPythonEigenvalue - use -lambdaMax in automatic search (default
%                   false).
%     LegacyPythonAttack - reproduce Python attack sampling in search
%                   (default false).
%     DivergenceThreshold - the recursion stops as diverged when an iterate
%                   has a non-finite entry or one larger in magnitude than
%                   this value (default 1e12).
%
%   Outputs:
%     CONVERGED - logical scalar. Analytical: true when GAMMA is finite and
%                 INFO.residual is at most max(1e-10, 100*eps(max(1,
%                 norm(b,1)))), b the right-hand side. Iterative: true when
%                 the update criterion is met within MaxIter iterations;
%                 false when the limit is reached or the recursion diverges
%                 (DivergenceThreshold, or the largest absolute update
%                 increasing over three consecutive checks to more than 1).
%     GAMMA     - N-by-1 double, the DomiRank scores (after divergence, the
%                 last iterate).
%     INFO      - struct with fields
%                   method       'analytical' or 'iterative'
%                   sigma        the sigma used
%                   theta        the Theta used
%                   iterations   Euler iterations performed (1 for the
%                                analytical calculation)
%                   change       mean absolute update at the last check (0
%                                for the analytical calculation; Inf when
%                                DivergenceThreshold stops the recursion)
%                   residual     mean absolute residual of the linear
%                                system (Inf for a non-finite solve; NaN
%                                when the recursion stops as diverged)
%                   directed     whether A was treated as directed
%                   autoSigma    true when Sigma was empty
%                   optimalSigmaInfo  INFO of domirank.optimal_sigma, or []
%                   message      '' or a description of the outcome
%   For a G without nodes, CONVERGED is true, GAMMA is empty and INFO.sigma
%   is 0.
%
%   Errors: those of inputParser for an invalid option, of
%   domirank.to_adjacency for an invalid G, and of domirank.optimal_sigma
%   when SIGMA is searched.
%
%   See also domirank.optimal_sigma, domirank.find_eigenvalue,
%   domirank.generate_attack, domirank.to_adjacency.

p = inputParser;
p.FunctionName = 'domirank.domirank';
addParameter(p, 'Analytical', true, @(x) islogical(x) && isscalar(x));
addParameter(p, 'Sigma', [], @(x) isempty(x) || (isnumeric(x) && isscalar(x) && isfinite(x) && x >= 0));
addParameter(p, 'Theta', 1, @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0);
addParameter(p, 'Dt', 0.1, @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0);
addParameter(p, 'Epsilon', 1e-5, @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0);
addParameter(p, 'MaxIter', 1000, @(x) isnumeric(x) && isscalar(x) && x >= 1 && x == floor(x));
addParameter(p, 'CheckStep', 10, @(x) isnumeric(x) && isscalar(x) && x >= 1 && x == floor(x));
addParameter(p, 'Directed', [], @(x) isempty(x) || (islogical(x) && isscalar(x)) || (isnumeric(x) && isscalar(x) && isfinite(x) && ismember(x, [0 1])));
addParameter(p, 'Sampling', 0, @(x) isnumeric(x) && isscalar(x) && x >= 0 && x == floor(x));
addParameter(p, 'IterationNo', 100, @(x) isnumeric(x) && isscalar(x) && x >= 1 && x == floor(x));
addParameter(p, 'UseParallel', false, @(x) islogical(x) && isscalar(x));
addParameter(p, 'OptimalObjective', 'sum', @(x) (ischar(x) || (isstring(x) && isscalar(x))) && any(strcmpi(x, {'sum','auc'})));
addParameter(p, 'LegacyPythonEigenvalue', false, @(x) islogical(x) && isscalar(x));
addParameter(p, 'LegacyPythonAttack', false, @(x) islogical(x) && isscalar(x));
addParameter(p, 'DivergenceThreshold', 1e12, @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0);
parse(p, varargin{:});
opts = p.Results;

[A, meta] = domirank.to_adjacency(G, 'Directed', opts.Directed);
N = size(A,1);
Gamma = zeros(N,1);
converged = true;

info = struct();
info.method = ternary(opts.Analytical, 'analytical', 'iterative');
info.sigma = opts.Sigma;
info.theta = opts.Theta;
info.iterations = 0;
info.change = NaN;
info.residual = NaN;
info.directed = meta.directed;
info.autoSigma = isempty(opts.Sigma);
info.optimalSigmaInfo = [];
info.message = '';

if N == 0
    info.sigma = 0;
    info.change = 0;
    info.residual = 0;
    return;
end

% Automatic sigma: the attack-optimal value of domirank.optimal_sigma.
sigma = opts.Sigma;
if isempty(sigma)
    [sigma, ~, sigmaInfo] = domirank.optimal_sigma(A, ...
        'Analytical', opts.Analytical, ...
        'Theta', opts.Theta, ...
        'Dt', opts.Dt, ...
        'Epsilon', opts.Epsilon, ...
        'MaxIter', opts.MaxIter, ...
        'CheckStep', opts.CheckStep, ...
        'Sampling', opts.Sampling, ...
        'IterationNo', opts.IterationNo, ...
        'UseParallel', opts.UseParallel, ...
        'Directed', meta.directed, ...
        'Objective', opts.OptimalObjective, ...
        'LegacyPythonEigenvalue', opts.LegacyPythonEigenvalue, ...
        'LegacyPythonAttack', opts.LegacyPythonAttack);
    info.optimalSigmaInfo = sigmaInfo;
end
info.sigma = sigma;

% Analytical calculation: the sparse solve, accepted when it is finite and
% its mean absolute residual is small.
one = ones(N,1);
if opts.Analytical
    M = speye(N) + sigma .* A;
    b = sigma .* opts.Theta .* (A * one);
    Gamma = M \ b;
    if all(isfinite(Gamma))
        info.residual = norm(M * Gamma - b, 1) / max(N, 1);
        converged = info.residual <= max(1e-10, 100 * eps(max(1, norm(b,1))));
        if ~converged
            info.message = 'Linear solve completed, but the scaled residual is larger than expected.';
        end
    else
        converged = false;
        info.residual = Inf;
        info.message = 'Linear solve produced non-finite values; sigma may be at or beyond a singularity.';
    end
    info.iterations = 1;
    info.change = 0;
    return;
end

% Iterative calculation: explicit Euler steps from the uniform vector.
Gamma = one ./ N;
recentChanges = NaN(3,1);
recentIndex = 0;
converged = false;
for k = 1:opts.MaxIter
    delta = (sigma .* (A * (opts.Theta .* one - Gamma)) - Gamma) .* opts.Dt;
    GammaNext = Gamma + delta;

    % A non-finite or oversized iterate ends the recursion as diverged.
    if any(~isfinite(GammaNext)) || norm(GammaNext, inf) > opts.DivergenceThreshold
        Gamma = GammaNext;
        info.iterations = k;
        info.change = Inf;
        info.message = 'Iterative solution diverged or exceeded DivergenceThreshold.';
        return;
    end

    Gamma = GammaNext;
    % Checks, every CheckStep iterations and at the first: convergence by
    % the mean absolute update; probable divergence when the largest
    % absolute update increased over the last three checks and exceeds 1.
    if mod(k, opts.CheckStep) == 0 || k == 1
        avgChange = norm(delta, 1) / N;
        info.change = avgChange;
        if avgChange < opts.Dt * opts.Epsilon
            converged = true;
            info.iterations = k;
            info.message = 'Converged by mean L1 update criterion.';
            break;
        end

        recentIndex = recentIndex + 1;
        recentChanges(mod(recentIndex-1,3)+1) = norm(delta, inf);
        if recentIndex >= 3
            ordered = recentChanges(mod((recentIndex-3:recentIndex-1),3)+1);
            if ordered(3) > ordered(2) && ordered(2) > ordered(1) && ordered(3) > 1
                info.iterations = k;
                info.message = 'Iterative updates increased over three checks; probable divergence.';
                return;
            end
        end
    end
end

% Without convergence or divergence, the loop ran all MaxIter iterations.
if info.iterations == 0
    info.iterations = opts.MaxIter;
end
if ~converged && isempty(info.message)
    info.message = 'Maximum iteration count reached before convergence.';
end

% Residual of the stationary equation at the final iterate.
M = speye(N) + sigma .* A;
b = sigma .* opts.Theta .* (A * one);
info.residual = norm(M * Gamma - b, 1) / N;
end

function value = ternary(condition, ifTrue, ifFalse)
%TERNARY  IFTRUE if CONDITION is true, otherwise IFFALSE.
%   VALUE = TERNARY(CONDITION, IFTRUE, IFFALSE) takes a logical scalar
%   CONDITION and two values of any type (here the names of the methods).
if condition
    value = ifTrue;
else
    value = ifFalse;
end
end
