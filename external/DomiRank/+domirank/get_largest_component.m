function [Gcomponent, nodeIndices] = get_largest_component(G, varargin)
%GET_LARGEST_COMPONENT  Return the largest connected induced subgraph.
%
%   [GCOMPONENT, NODEINDICES] = domirank.get_largest_component(G) returns
%   the subgraph of G induced by its largest connected component and the
%   indices in G of its nodes, an ascending column vector. G must be a
%   graph or digraph; a digraph uses weak connectivity. Of equally large
%   components, the one conncomp numbers first is returned. For a G
%   without nodes, GCOMPONENT is G and NODEINDICES is empty.
%
%   [...] = domirank.get_largest_component(G, 'Strong', true) uses strong
%   connectivity for a digraph (default false).
%
%   Errors: domirank:GraphRequired when G is not a graph or digraph.
%
%   See also domirank.get_component_size, conncomp, subgraph.

p = inputParser;
p.FunctionName = 'domirank.get_largest_component';
addParameter(p, 'Strong', false, @(x) islogical(x) && isscalar(x));
parse(p, varargin{:});

if ~(isa(G, 'graph') || isa(G, 'digraph'))
    error('domirank:GraphRequired', 'Input must be a graph or digraph.');
end
if numnodes(G) == 0
    Gcomponent = G;
    nodeIndices = zeros(0,1);
    return;
end
if isa(G, 'digraph')
    if p.Results.Strong
        bins = conncomp(G, 'Type', 'strong');
    else
        bins = conncomp(G, 'Type', 'weak');
    end
else
    bins = conncomp(G);
end
counts = accumarray(bins(:),1);
[~, largestBin] = max(counts);
nodeIndices = find(bins(:) == largestBin);
Gcomponent = subgraph(G, nodeIndices);
end
