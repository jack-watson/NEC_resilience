function [Gout, nodeMap] = relabel_nodes(G)
%RELABEL_NODES  Return MATLAB's one-based node map.
%
%   [GOUT, NODEMAP] = domirank.relabel_nodes(G) returns the graph or
%   digraph G as GOUT and the N-by-2 table NODEMAP with variables NodeIndex
%   (1:N) and OriginalName (string: the node names of G, or the indices as
%   text when G has no names).
%
%   MATLAB graph algorithms already address nodes internally as 1:N, so no
%   structural relabeling is needed. GOUT is the unchanged graph and
%   NODEMAP records the correspondence between internal indices and the
%   original node names.
%
%   Errors: domirank:GraphRequired when G is not a graph or digraph.
%
%   See also domirank.generate_attack, domirank.to_adjacency.

if ~(isa(G, 'graph') || isa(G, 'digraph'))
    error('domirank:GraphRequired', 'Input must be a graph or digraph.');
end
N = numnodes(G);
if any(strcmp('Name', G.Nodes.Properties.VariableNames))
    originalName = string(G.Nodes.Name);
else
    originalName = string((1:N).');
end
nodeMap = table((1:N).', originalName, ...
    'VariableNames', {'NodeIndex', 'OriginalName'});
Gout = G;
end
