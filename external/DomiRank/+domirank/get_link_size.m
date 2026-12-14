function linkMass = get_link_size(G, varargin)
%GET_LINK_SIZE  Sum of adjacency entries over active nodes.
%
%   LINKMASS = domirank.get_link_size(G) returns the sum of the entries of
%   the adjacency matrix of G, a graph, digraph, or square adjacency matrix
%   with N nodes (domirank.to_adjacency), as a full double scalar.
%
%   LINKMASS = domirank.get_link_size(G, 'ActiveMask', MASK) sums only the
%   entries between the nodes MASK selects, a logical vector of N entries
%   (numeric: nonzero selects; default []: all nodes).
%
%   This matches the sparse-array behavior of the Python repository. For an
%   undirected unweighted adjacency matrix, each edge is counted twice. The
%   normalization in attack curves makes that convention immaterial.
%
%   Errors: domirank:InvalidActiveMask when MASK does not have N entries.
%
%   See also domirank.network_attack_sampled, domirank.get_component_size.

p = inputParser;
p.FunctionName = 'domirank.get_link_size';
addParameter(p, 'ActiveMask', [], @(x) isempty(x) || islogical(x) || isnumeric(x));
parse(p, varargin{:});
[A, ~] = domirank.to_adjacency(G);
N = size(A,1);
if isempty(p.Results.ActiveMask)
    active = true(N,1);
else
    active = logical(p.Results.ActiveMask(:));
    if numel(active) ~= N
        error('domirank:InvalidActiveMask', 'ActiveMask must have one entry per node.');
    end
end
A = A(active, active);
linkMass = full(sum(A(:)));
end
