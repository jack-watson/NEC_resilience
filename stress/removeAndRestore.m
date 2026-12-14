function Gstates = removeAndRestore(G, B)
%REMOVEANDRESTORE  Graph states as named nodes are removed one by one, then restored.
%
%   Gstates = REMOVEANDRESTORE(G, B) removes the nodes named in B from the
%   graph G one at a time, in the order of B, then adds them back in the
%   same order, and returns the graph after every step. A restored node
%   gets back each edge of G that joins it to a node present at that
%   moment, with its weight when G.Edges has a Weight variable, so an edge
%   between two nodes of B returns with the second of them to be restored.
%   After the last restoration the graph has the nodes and edges of G
%   again. This is the engine of Rev1's stress tests (seqFailRecovNEC.m),
%   which the rev1 preset runs to reproduce Rev1 bit for bit (decision
%   D32, tier 1).
%
%   A removal keeps the other nodes in their order (rmnode); a restored
%   node is appended to the node table. The states after restorations
%   therefore list the nodes in another order than G, and sums over them
%   can differ in the last bits from sums in G's order, which the state
%   engine of runStressTests.m keeps (tier 2).
%
% INPUT
%   G        graph with named nodes (G.Nodes.Name): the corridor graph or a
%            layer subgraph. A digraph is accepted, but an edge that ends
%            at a restored node comes back reversed.
%   B        cell array of the N node names (char), in removal order; a
%            string array also works
%
% OUTPUT
%   Gstates  1-by-(2N+1) cell array of graph objects, for k = 1, ..., N:
%              Gstates{1}        G
%              Gstates{k+1}      after the removal of B{1}, ..., B{k}
%              Gstates{N+1+k}    after the restoration of B{1}, ..., B{k}
%            Of the edge variables of G only Weight is restored.
%
%   A name not in G gives a warning at its removal and leaves that state
%   unchanged; its restoration then adds a node of that name, without
%   edges.
%
% See also SEQFAILRECOVNEC, RUNSTRESSTESTS, RMNODE, ADDNODE, ADDEDGE.

% The edges of G as pairs of node names, and whether they carry weights:
% the restorations rebuild each node's edges from them
G0 = G;
origE   = G0.Edges; % table with EndNodes (and maybe Weight, etc.)
origEN  = origE.EndNodes; % E×2 cell array (string or cellstr)
if isstring(origEN)
    origEN = cellstr(origEN);
end
hasW    = ismember('Weight', origE.Properties.VariableNames);

% State 1 is G; one state follows each removal and each restoration
N = numel(B);
Gstates = cell(1, 2*N + 1);
step = 1;
Gstates{step} = G; % step 0: original

% 1. Remove the nodes one at a time, in the order of B
for k = 1:N
    name = B{k};
    idx  = findnode(G, name);
    if idx==0
        warning('Node "%s" not found; skipping removal.', name);
    else
        G = rmnode(G, idx);
    end
    step = step + 1;
    Gstates{step} = G;
end

% 2. Restore them in the same order: addnode appends the node, then each
%    edge of G between it and a node present now is added back
for k = 1:N
    name = B{k};
    G = addnode(G, {name});

    % Edges of G whose first end node is the restored one, if the other
    % end is present (with the edge's weight when G has weights)
    rows1 = find(strcmp(origEN(:,1), name));
    for r = rows1'
        other = origEN{r,2};
        if findnode(G, other)~=0
            if hasW
                w = origE.Weight(r);
                G = addedge(G, name, other, w);
            else
                G = addedge(G, name, other);
            end
        end
    end

    % Edges whose second end node is the restored one; they are added
    % from it to the other end, so a digraph gets them reversed
    rows2 = find(strcmp(origEN(:,2), name));
    for r = rows2'
        other = origEN{r,1};
        if findnode(G, other)~=0
            if hasW
                w = origE.Weight(r);
                G = addedge(G, name, other, w);
            else
                G = addedge(G, name, other);
            end
        end
    end

    step = step + 1;
    Gstates{step} = G;
end
end