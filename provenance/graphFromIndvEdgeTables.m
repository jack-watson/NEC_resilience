function Gprime = graphFromIndvEdgeTables(edgeTablesIndv, varargin)
%GRAPHFROMINDVEDGETABLES  Reconstruct a graph from subsystem edge tables.
%
%   Gprime = GRAPHFROMINDVEDGETABLES(edgeTablesIndv) rebuilds one graph from
%   the edge tables of the subsystems (rail layers), e.g. the tables made by
%   edgeTableWithNodeAttr(S{i}, ["lat", "lon", "system"]):
%     - cells that hold no table or an empty table are skipped; with none
%       left, Gprime is an empty graph;
%     - the tables are stacked in order, each row tagged with sourceTable,
%       the position of its table among the tables kept;
%     - the nodes are the end-node names (EndNodes as text, so numeric
%       identifiers become names), in order of first appearance in the
%       first column of EndNodes and then in the second;
%     - each node attribute <attr> is rebuilt from the <attr>_u and <attr>_v
%       values at every edge end that touches the node (collapseNodeAttr;
%       the system and scale lists are merged);
%     - every edge row is kept, so an edge that appears in several tables
%       becomes parallel edges of Gprime unless MergeDuplicateEdges is true.
%
%   Gprime = GRAPHFROMINDVEDGETABLES(edgeTablesIndv, Name, Value, ...) sets
%   options (parseOpts; names are not case sensitive; default in brackets):
%     NodeAttrNames            [detected] string array of the node
%                              attributes to rebuild; by default every
%                              <attr> with columns <attr>_u and <attr>_v
%     MergeDuplicateEdges      [false] keep only the first row of each
%                              undirected edge
%                              (collapseDuplicateEdgesKeepFirst). False by
%                              default, because duplicate subsystem edge
%                              rows may hold different system-specific
%                              calculated attributes.
%     KeepEndpointAttrColumns  [false] keep the <attr>_u and <attr>_v
%                              columns in the edge table; false removes
%                              them once Gprime.Nodes is rebuilt
%
%   Only attributes present as <attr>_u/<attr>_v columns can be recovered:
%   if scale_u and scale_v were never added to the edge tables,
%   Gprime.Nodes.scale cannot be reconstructed.
%
% INPUT
%   edgeTablesIndv  K-by-1 cell of edge tables with the variable EndNodes;
%                   their variables must be compatible for vertcat, as they
%                   are when the tables are made in one loop
%
% OUTPUT
%   Gprime  graph: Gprime.Nodes holds Name and the rebuilt attributes;
%           Gprime.Edges the edge variables of the tables and sourceTable
%
%   A stacked table without EndNodes is an error (without an identifier),
%   as are malformed options (parseOpts).
%
% See also EDGETABLEWITHNODEATTR, UNNESTTABLECELLSTRS, COLLAPSENODEATTR,
%          COLLAPSEDUPLICATEEDGESKEEPFIRST, PARSEOPTS.

arguments
    edgeTablesIndv (:,1) cell
end

arguments (Repeating)
    varargin
end

opts = parseOpts(varargin{:});

% Keep only non-empty tables.
isGood = cellfun(@(T) istable(T) && height(T) > 0, edgeTablesIndv);
edgeTablesIndv = edgeTablesIndv(isGood);

if isempty(edgeTablesIndv)
    Gprime = graph;
    return
end

% Add source table index so later diagnostics can identify provenance
% (k counts the tables kept).
for k = 1:numel(edgeTablesIndv)
    edgeTablesIndv{k}.sourceTable = repmat(k, height(edgeTablesIndv{k}), 1);
end

% Concatenate edge tables. This assumes the individual tables have compatible
% variables, as they will if produced in the same loop.
Eall = vertcat(edgeTablesIndv{:});

if ~ismember("EndNodes", string(Eall.Properties.VariableNames))
    error("Input edge tables must contain an EndNodes variable.");
end

% Normalize EndNodes to string names. This handles named graph nodes and also
% numeric EndNodes by treating the numeric identifiers as node names.
Eall.EndNodes = string(Eall.EndNodes);
u = Eall.EndNodes(:,1);
v = Eall.EndNodes(:,2);

nodeNames = unique([u; v], "stable");
Nodes = table(nodeNames, 'VariableNames', {'Name'});

% Detect node attributes from paired <attr>_u and <attr>_v columns.
varNames = string(Eall.Properties.VariableNames);

if isempty(opts.NodeAttrNames)
    uVars = varNames(endsWith(varNames, "_u"));
    attrCandidates = regexprep(uVars, "_u$", "");
    hasV = ismember(attrCandidates + "_v", varNames);
    nodeAttrNames = attrCandidates(hasV);
else
    nodeAttrNames = opts.NodeAttrNames;
end

% Rebuild node attributes.
for a = 1:numel(nodeAttrNames)
    attr = nodeAttrNames(a);
    colU = Eall.(char(attr + "_u"));
    colV = Eall.(char(attr + "_v"));

    % Values observed at each node, one per edge end that touches it
    valsByNode = cell(numel(nodeNames), 1);
    for i = 1:numel(nodeNames)
        valsByNode{i} = {};
    end

    for r = 1:height(Eall)
        iu = find(nodeNames == u(r), 1);
        iv = find(nodeNames == v(r), 1);

        valsByNode{iu}{end+1,1} = getTableValue(colU, r);
        valsByNode{iv}{end+1,1} = getTableValue(colV, r);
    end

    Nodes.(char(attr)) = collapseNodeAttr(valsByNode, attr);
end

% Remove endpoint node-attribute columns from edge variables unless requested.
E = Eall;

if ~opts.KeepEndpointAttrColumns
    dropVars = strings(0,1);
    for a = 1:numel(nodeAttrNames)
        dropVars(end+1,1) = nodeAttrNames(a) + "_u"; %#ok<AGROW>
        dropVars(end+1,1) = nodeAttrNames(a) + "_v"; %#ok<AGROW>
    end
    dropVars = dropVars(ismember(dropVars, string(E.Properties.VariableNames)));
    if ~isempty(dropVars)
        E = removevars(E, cellstr(dropVars));
    end
end

% Optionally collapse repeated undirected edges.
if opts.MergeDuplicateEdges
    E = collapseDuplicateEdgesKeepFirst(E);
end

% Construct graph.
Gprime = graph(E, Nodes);

end
