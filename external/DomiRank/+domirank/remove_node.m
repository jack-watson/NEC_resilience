function Gout = remove_node(G, removedNode)
%REMOVE_NODE  Remove nodes from graph input or zero matrix rows and columns.
%
%   GOUT = domirank.remove_node(G, NODES) removes the nodes NODES from G.
%   For graph/digraph inputs, nodes are removed and the graph shrinks
%   (rmnode, which also accepts node names); later nodes are renumbered.
%   For adjacency matrices, dimensions are preserved and affected rows and
%   columns are zeroed, matching the Python sparse-array behavior: GOUT is
%   the sparse double matrix of domirank.to_adjacency with the rows and
%   columns NODES, integers in 1:N, set to zero. An empty NODES returns G
%   unchanged.
%
%   Errors: domirank:InvalidNodeIndex for a matrix index that is not an
%   integer in 1:N; otherwise those of rmnode and domirank.to_adjacency.
%
%   See also domirank.network_attack_sampled, rmnode.

nodes = removedNode(:);
if isempty(nodes)
    Gout = G;
    return;
end
if isa(G, 'graph') || isa(G, 'digraph')
    Gout = rmnode(G, nodes);
    return;
end
[A, ~] = domirank.to_adjacency(G);
N = size(A,1);
if any(nodes < 1 | nodes > N | nodes ~= floor(nodes))
    error('domirank:InvalidNodeIndex', 'Removed node indices must be integers in 1:N.');
end
A(nodes,:) = 0;
A(:,nodes) = 0;
Gout = A;
end
