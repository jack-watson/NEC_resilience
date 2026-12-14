function Eout = collapseDuplicateEdgesKeepFirst(E)
%COLLAPSEDUPLICATEEDGESKEEPFIRST  Keep the first of repeated undirected edges.
%
%   Eout = COLLAPSEDUPLICATEEDGESKEEPFIRST(E) returns the rows of the edge
%   table E whose pair of end nodes, taken in either order, does not occur
%   in an earlier row, in their original order: each undirected edge is
%   kept once, with the variables of its first row. graphFromIndvEdgeTables
%   calls it under MergeDuplicateEdges=true.
%
%   The rule is deliberately conservative. If repeated subsystem edge rows
%   hold different system-specific values, use it only when keeping the
%   first row is acceptable.
%
% INPUT
%   E     edge table with the two-column variable EndNodes (node names, or
%         numeric node identifiers, compared as text)
%
% OUTPUT
%   Eout  the rows of E that are kept
%
% See also GRAPHFROMINDVEDGETABLES.

% End nodes of each row in sorted order, so that A-B and B-A match.
EN = string(E.EndNodes);
ENs = sort(EN, 2);

% The first row of each pair, in row order.
[~, ia] = unique(ENs, "rows", "stable");
Eout = E(ia,:);

end