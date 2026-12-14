function edgeTable = edgeTableWithNodeAttr(G, attrNames)
%EDGETABLEWITHNODEATTR  Edge table of a graph with node attributes at both ends.
%
%   edgeTable = EDGETABLEWITHNODEATTR(G, attrNames) returns G.Edges with,
%   for every node variable a named in attrNames, two more variables a_u
%   and a_v: the value of G.Nodes.a at the first and at the second end node
%   of each edge. graphFromIndvEdgeTables rebuilds a graph and its node
%   attributes from such tables, e.g. from EDGETABLEWITHNODEATTR(S{i},
%   ["lat", "lon", "system"]) for every layer i. The edge tables of 19 May
%   2026 (data folder edge_tables_19May2026) have this form for lat, lon
%   and system, with the system lists joined as unNestTableCellStrs joins
%   them.
%
% INPUT
%   G          graph; its EndNodes are node names or, if the nodes have no
%              names, node indices
%   attrNames  string array of names of node variables of G
%
% OUTPUT
%   edgeTable  G.Edges with <a>_u and <a>_v appended for each name, in the
%              order of attrNames; a cell node variable gives cell columns
%
% See also GRAPHFROMINDVEDGETABLES, UNNESTTABLECELLSTRS.

edgeTable = G.Edges;
% Get endpoint node identifiers from the edge table
u = edgeTable.EndNodes(:,1);
v = edgeTable.EndNodes(:,2);

% Convert endpoint identifiers to row indices in G.Nodes
% If the graph has named nodes, EndNodes contains names.
% If not, EndNodes already contains numeric node indices.
if isnumeric(u)
    uIdx = u;
    vIdx = v;
else
    uIdx = findnode(G, u);
    vIdx = findnode(G, v);
end

% Append <a>_u and <a>_v, the attribute at each end, for each name
for i = 1:numel(attrNames)
    attri = G.Nodes.(attrNames(i));
    edgeTable.(attrNames(i) + "_u") = attri(uIdx);
    edgeTable.(attrNames(i) + "_v") = attri(vIdx);
end

end