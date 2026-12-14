function componentSize = get_component_size(G, varargin)
%GET_COMPONENT_SIZE  Size of the largest connected component.
%
%   COMPONENTSIZE = domirank.get_component_size(G) returns the number of
%   nodes, a double scalar, in the largest connected component of G, a
%   graph, digraph, or square adjacency matrix with N nodes
%   (domirank.to_adjacency). Only which nodes are linked matters: weights
%   become ones and self-loops are dropped. An undirected network is read
%   from the upper triangle of its adjacency matrix.
%
%   COMPONENTSIZE = domirank.get_component_size(G, Name, Value, ...) sets
%   the options:
%     Strong     - for directed graphs, use strong rather than weak
%                  connectivity (default false).
%     Directed   - [] to infer (default), otherwise logical scalar; see
%                  domirank.to_adjacency.
%     ActiveMask - logical vector selecting surviving nodes, N entries
%                  (numeric: nonzero selects; default []: all nodes). The
%                  component is then one of the subgraph they induce; with
%                  no surviving node, COMPONENTSIZE is 0.
%
%   Errors: domirank:InvalidActiveMask when ActiveMask does not have N
%   entries.
%
%   See also domirank.network_attack_sampled, domirank.get_link_size,
%   domirank.get_largest_component.

p = inputParser;
p.FunctionName = 'domirank.get_component_size';
addParameter(p, 'Strong', false, @(x) islogical(x) && isscalar(x));
addParameter(p, 'Directed', [], @(x) isempty(x) || (islogical(x) && isscalar(x)) || (isnumeric(x) && isscalar(x) && isfinite(x) && ismember(x, [0 1])));
addParameter(p, 'ActiveMask', [], @(x) isempty(x) || islogical(x) || isnumeric(x));
parse(p, varargin{:});
opts = p.Results;

[A, meta] = domirank.to_adjacency(G, 'Directed', opts.Directed);
N = size(A,1);
if isempty(opts.ActiveMask)
    active = true(N,1);
else
    active = logical(opts.ActiveMask(:));
    if numel(active) ~= N
        error('domirank:InvalidActiveMask', 'ActiveMask must have one entry per node.');
    end
end

if ~any(active)
    componentSize = 0;
    return;
end
% The subgraph of the active nodes, binary and without self-loops.
A = A(active, active);
n = size(A,1);
A = spones(A);
A(1:n+1:end) = 0;

% Weak (default) or strong components of a directed network; an undirected
% one is built from the upper triangle.
if meta.directed
    H = digraph(A);
    if opts.Strong
        bins = conncomp(H, 'Type', 'strong');
    else
        bins = conncomp(H, 'Type', 'weak');
    end
else
    H = graph(A, 'upper');
    bins = conncomp(H);
end
counts = accumarray(bins(:), 1);
componentSize = max(counts);
end
