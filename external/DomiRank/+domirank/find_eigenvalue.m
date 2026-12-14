function [lambdaMin, info] = find_eigenvalue(G, varargin)
%FIND_EIGENVALUE  Find the spectral boundary used by DomiRank.
%
%   LAMBDA_MIN = domirank.find_eigenvalue(G) returns the minimum (most
%   negative) eigenvalue of a symmetric adjacency matrix, as required by
%   the convergence interval 0 < sigma < 1/(-lambdaMin). G is a graph,
%   digraph, or square adjacency matrix with N nodes
%   (domirank.to_adjacency). For N <= FullThreshold, eig computes every
%   eigenvalue of the full matrix; for larger N, eigs computes the one
%   needed ('smallestreal'; 'largestreal' in legacy mode).
%
%   Set 'LegacyPythonMode' to true to reproduce the uploaded Python helper,
%   which returns -lambdaMax rather than lambdaMin, lambdaMax being the
%   largest real eigenvalue. The two agree for bipartite graphs, whose
%   spectra are symmetric about zero.
%
%   [LAMBDA_MIN, INFO] = domirank.find_eigenvalue(G, Name, Value, ...)
%   also returns INFO. Name-value options:
%     Tolerance        - eigs convergence tolerance (default 1e-10).
%     MaxIterations    - eigs maximum iterations (default 1000).
%     FullThreshold    - largest N for which eig is used (default 256).
%     LegacyPythonMode - return -lambdaMax (default false).
%
%   Output INFO, a struct:
%     legacyPythonMode - the LegacyPythonMode used
%     flag             - convergence flag of eigs, 0 when it converged
%                        (always 0 when eig is used)
%     method           - 'empty', 'full eig, minimum eigenvalue', 'full eig,
%                        legacy -lambdaMax', 'eigs, minimum eigenvalue' or
%                        'eigs, legacy -lambdaMax'
%     isSymmetric      - whether the adjacency matrix is symmetric
%     lambdaMax        - the largest real eigenvalue (NaN when eigs computes
%                        only lambdaMin)
%   For a G without nodes, LAMBDA_MIN is 0.
%
%   Errors: domirank:NonSymmetricSpectralBound for a non-symmetric
%   adjacency matrix. Warning: domirank:EigsNoConvergence when eigs returns
%   a nonzero flag.
%
%   See also domirank.optimal_sigma, domirank.domirank, eig, eigs.

p = inputParser;
p.FunctionName = 'domirank.find_eigenvalue';
addParameter(p, 'Tolerance', 1e-10, @(x) isnumeric(x) && isscalar(x) && x > 0);
addParameter(p, 'MaxIterations', 1000, @(x) isnumeric(x) && isscalar(x) && x >= 1 && x == floor(x));
addParameter(p, 'FullThreshold', 256, @(x) isnumeric(x) && isscalar(x) && x >= 1 && x == floor(x));
addParameter(p, 'LegacyPythonMode', false, @(x) islogical(x) && isscalar(x));
parse(p, varargin{:});
opts = p.Results;

[A, meta] = domirank.to_adjacency(G);
N = size(A,1);
info = struct('legacyPythonMode', opts.LegacyPythonMode, 'flag', 0, ...
    'method', '', 'isSymmetric', meta.isSymmetric, 'lambdaMax', NaN);

if N == 0
    lambdaMin = 0;
    info.method = 'empty';
    return;
end
if ~meta.isSymmetric
    error('domirank:NonSymmetricSpectralBound', ...
        ['The paper''s scalar convergence bound requires a symmetric adjacency matrix. ' ...
         'Supply Sigma directly for directed/non-symmetric networks.']);
end

% Small networks: every eigenvalue from eig on the full matrix.
if N <= opts.FullThreshold
    vals = eig(full(A));
    vals = real(vals);
    info.lambdaMax = max(vals);
    if opts.LegacyPythonMode
        lambdaMin = -info.lambdaMax;
        info.method = 'full eig, legacy -lambdaMax';
    else
        lambdaMin = min(vals);
        info.method = 'full eig, minimum eigenvalue';
    end
    return;
end

% NEC (tracker row 31): no issym or isreal fields. They apply only when
% the first input of eigs is a function handle; for a matrix, eigs ignores
% them and warns (R2025a), so leaving them out changes no result.
eigsOpts = struct('tol', opts.Tolerance, 'maxit', opts.MaxIterations, 'disp', 0);
% Larger networks: one eigenvalue from eigs on the sparse matrix; the catch
% branches use the older names 'la' and 'sa'.
if opts.LegacyPythonMode
    try
        [~, D, flag] = eigs(A, 1, 'largestreal', eigsOpts);
    catch
        [~, D, flag] = eigs(A, 1, 'la', eigsOpts);
    end
    info.lambdaMax = real(D(1,1));
    lambdaMin = -info.lambdaMax;
    info.method = 'eigs, legacy -lambdaMax';
else
    try
        [~, D, flag] = eigs(A, 1, 'smallestreal', eigsOpts);
    catch
        [~, D, flag] = eigs(A, 1, 'sa', eigsOpts);
    end
    lambdaMin = real(D(1,1));
    info.method = 'eigs, minimum eigenvalue';
end
info.flag = flag;
if flag ~= 0
    warning('domirank:EigsNoConvergence', ...
        'eigs did not report full convergence (flag = %d).', flag);
end
end
