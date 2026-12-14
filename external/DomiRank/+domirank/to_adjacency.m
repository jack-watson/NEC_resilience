function [A, meta] = to_adjacency(G, varargin)
%TO_ADJACENCY  Convert graph-like input to a validated sparse adjacency matrix.
%
%   [A, META] = domirank.to_adjacency(G) accepts a graph, digraph, or
%   numeric/logical square matrix. A is returned as sparse double, N-by-N.
%   For a graph or digraph, A is adjacency(G, 'weighted'), the edge
%   weights (ones when G has no weights), or adjacency(G) when that call
%   errors; a matrix is taken as given.
%
%   [A, META] = domirank.to_adjacency(G, Name, Value, ...) sets the
%   options:
%     Directed             - [] to infer (default); otherwise logical scalar
%                            (or 0/1) that sets META.directed. Inferred: a
%                            digraph is directed, a graph is not, and a
%                            matrix is when it is not symmetric.
%     AllowNegativeWeights - accept negative entries (default false).
%
%   Output META, a struct:
%     directed    - logical scalar, as above
%     nodeNames   - N-by-1 string: the node names of a graph or digraph
%                   that has them, otherwise the indices 1:N as text
%     inputType   - class(G)
%     n           - N
%     isSymmetric - issymmetric(A)
%
%   Errors: domirank:InvalidInput for another input type;
%   domirank:InvalidAdjacency for a matrix that is not square, or for a
%   non-finite or complex entry (graph weights included);
%   domirank:NegativeWeights for a negative entry unless
%   AllowNegativeWeights is true.
%
%   See also domirank.domirank, adjacency, issymmetric.

p = inputParser;
p.FunctionName = 'domirank.to_adjacency';
addParameter(p, 'Directed', [], @(x) isempty(x) || (islogical(x) && isscalar(x)) || (isnumeric(x) && isscalar(x) && isfinite(x) && ismember(x, [0 1])));
addParameter(p, 'AllowNegativeWeights', false, @(x) islogical(x) && isscalar(x));
parse(p, varargin{:});
opts = p.Results;

meta = struct('directed', false, 'nodeNames', strings(0,1), ...
    'inputType', class(G), 'n', 0, 'isSymmetric', true);

if isa(G, 'graph') || isa(G, 'digraph')
    try
        A = adjacency(G, 'weighted');
    catch
        A = adjacency(G);
    end
    meta.directed = isa(G, 'digraph');
    if any(strcmp('Name', G.Nodes.Properties.VariableNames))
        meta.nodeNames = string(G.Nodes.Name);
    else
        meta.nodeNames = string((1:numnodes(G)).');
    end
elseif isnumeric(G) || islogical(G)
    A = G;
    if ~ismatrix(A) || size(A,1) ~= size(A,2)
        error('domirank:InvalidAdjacency', 'Adjacency input must be a square matrix.');
    end
    meta.nodeNames = string((1:size(A,1)).');
else
    error('domirank:InvalidInput', ...
        'Input must be a graph, digraph, or numeric/logical adjacency matrix.');
end

% Sparse double with finite, real and, by default, nonnegative entries.
A = sparse(double(A));
if ~isreal(A) || any(~isfinite(nonzeros(A)))
    error('domirank:InvalidAdjacency', 'Adjacency values must be finite and real.');
end
if ~opts.AllowNegativeWeights && any(nonzeros(A) < 0)
    error('domirank:NegativeWeights', ...
        'Negative edge weights are not supported by default.');
end

% Size, symmetry and direction: the Directed option, otherwise digraph
% versus graph, otherwise the symmetry of a matrix.
meta.n = size(A,1);
meta.isSymmetric = issymmetric(A);
if ~isempty(opts.Directed)
    meta.directed = logical(opts.Directed);
elseif ~(isa(G, 'graph') || isa(G, 'digraph'))
    meta.directed = ~meta.isSymmetric;
end
end
