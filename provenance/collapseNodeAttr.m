function out = collapseNodeAttr(valsByNode, attrName)
%COLLAPSENODEATTR  One node attribute from the values observed at edge ends.
%
%   out = COLLAPSENODEATTR(valsByNode, attrName) merges, for every node i,
%   the values valsByNode{i} of the attribute attrName read at the edge
%   ends that touch node i (graphFromIndvEdgeTables), and returns the
%   attribute as one column of n values:
%     - empty-like observations (isEmptyLike) are dropped; a node left
%       without any gets the value missing;
%     - for the list-valued attributes "system" and "scale", the labels of
%       all observations, split at commas (toStringList), are kept once
%       each, in order of first appearance, as a string column (e.g. system
%       = ["MNR"; "WMATA"]);
%     - for any other attribute, distinct values (isequaln) are kept once
%       each: a single value as itself, several as a cell column.
%   The column is double if every node has one numeric scalar, logical if
%   every node has one logical scalar, string if every node has one string
%   scalar or a char vector, and otherwise an n-by-1 cell of the merged
%   values, as for a multi-system attribute such as system. A node without
%   observations therefore makes the column a cell.
%
% INPUT
%   valsByNode  n-by-1 cell; valsByNode{i} is a cell column of the values
%               observed at node i
%   attrName    name of the attribute (text)
%
% See also GRAPHFROMINDVEDGETABLES, ISEMPTYLIKE, TOSTRINGLIST.

n = numel(valsByNode);
attrName = string(attrName);

% Merge the observations of each node.
merged = cell(n,1);

for i = 1:n
    vals = valsByNode{i};

    % Remove empty / missing-ish observations.
    vals = vals(~cellfun(@isEmptyLike, vals));

    if isempty(vals)
        merged{i} = missing;
        continue
    end

    % Special handling for list-like node attributes created by
    % unNestTableCellStrs, especially system and scale.
    if any(attrName == ["system", "scale"])
        s = strings(0,1);
        for j = 1:numel(vals)
            s = [s; toStringList(vals{j})]; %#ok<AGROW>
        end
        merged{i} = unique(s, "stable");
        continue
    end

    % Otherwise keep unique equivalent values.
    uniqVals = {};
    for j = 1:numel(vals)
        if ~any(cellfun(@(x) isequaln(x, vals{j}), uniqVals))
            uniqVals{end+1,1} = vals{j}; %#ok<AGROW>
        end
    end

    if isscalar(uniqVals)
        merged{i} = uniqVals{1};
    else
        merged{i} = uniqVals;
    end
end

% If all values are scalar numeric, return a numeric column.
if all(cellfun(@(x) isnumeric(x) && isscalar(x), merged))
    out = nan(n,1);
    for i = 1:n
        out(i) = merged{i};
    end
    return
end

% If all values are scalar logical, return a logical column.
if all(cellfun(@(x) islogical(x) && isscalar(x), merged))
    out = false(n,1);
    for i = 1:n
        out(i) = merged{i};
    end
    return
end

% If all values are scalar string/char, return a string column.
if all(cellfun(@(x) (isstring(x) && isscalar(x)) || ischar(x), merged))
    out = strings(n,1);
    for i = 1:n
        out(i) = string(merged{i});
    end
    return
end

% Otherwise keep as cell column, which is appropriate for multi-membership
% attributes such as system.
out = merged;

end
