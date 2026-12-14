function attackStrategy = generate_attack(centrality, varargin)
%GENERATE_ATTACK  Sort node indices by descending centrality.
%
%   ATTACK = domirank.generate_attack(CENTRALITY) returns one-based node
%   indices: the N-by-1 vector of 1:N ordered by descending CENTRALITY, N
%   finite scores read as CENTRALITY(:). Ties are resolved by ascending
%   node index, matching Python's stable ordering after conversion from
%   zero- to one-based indexing.
%
%   ATTACK = ...('NodeMap', MAP) returns mapped node identifiers, the
%   elements of MAP in that order. MAP may be a numeric, string,
%   categorical, or cell array with N elements, or a table with N rows,
%   which are reordered (default []: return the indices).
%
%   Errors: domirank:InvalidCentrality for a non-finite score;
%   domirank:InvalidNodeMap when MAP does not have N elements (rows).
%
%   See also domirank.domirank, domirank.network_attack_sampled.

p = inputParser;
p.FunctionName = 'domirank.generate_attack';
addParameter(p, 'NodeMap', [], @(x) isempty(x) || numel(x) > 0);
parse(p, varargin{:});

scores = centrality(:);
N = numel(scores);
if any(~isfinite(scores))
    error('domirank:InvalidCentrality', 'Centrality values must be finite.');
end
nodeIndex = (1:N).';
% Descending score; ties by ascending node index.
[~, order] = sortrows([-scores, nodeIndex], [1 2]);

nodeMap = p.Results.NodeMap;
if isempty(nodeMap)
    attackStrategy = nodeIndex(order);
else
    if height_if_table(nodeMap) ~= N
        error('domirank:InvalidNodeMap', 'NodeMap must contain one value per centrality score.');
    end
    if istable(nodeMap)
        attackStrategy = nodeMap(order,:);
    else
        attackStrategy = nodeMap(order);
    end
end
end

function n = height_if_table(x)
%HEIGHT_IF_TABLE  Number of rows of a table, otherwise number of elements.
%   N = HEIGHT_IF_TABLE(X) is height(X) for a table X, numel(X) otherwise.
if istable(x)
    n = height(x);
else
    n = numel(x);
end
end
