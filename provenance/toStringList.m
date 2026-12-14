function s = toStringList(x)
%TOSTRINGLIST  String column of the labels in a nested or comma-joined value.
%
%   s = TOSTRINGLIST(x) returns the labels held in x as a string column. A
%   cell array is flattened, element by element and recursively. Any other
%   value is converted with string and each element is split at commas,
%   which undoes the joining of list-valued attributes by
%   unNestTableCellStrs ("NJT, PATH" becomes ["NJT"; "PATH"]); labels are
%   stripped of leading and trailing white space, and missing or empty
%   labels are dropped. collapseNodeAttr uses it for the list-valued
%   attributes system and scale.
%
% See also COLLAPSENODEATTR, UNNESTTABLECELLSTRS.

% A cell: the labels of its elements, in order.
if iscell(x)
    s = strings(0,1);
    for i = 1:numel(x)
        s = [s; toStringList(x{i})]; %#ok<AGROW>
    end
    return
end

% Any other value: its elements as strings.
s = string(x(:));

% Undo comma-joining created by unNestTableCellStrs for list-valued attributes.
s2 = strings(0,1);
for i = 1:numel(s)
    parts = split(s(i), ",");
    parts = strip(parts);
    parts = parts(strlength(parts) > 0);
    s2 = [s2; parts]; %#ok<AGROW>
end

s = s2;

end
