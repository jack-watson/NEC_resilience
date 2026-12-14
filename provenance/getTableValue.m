function val = getTableValue(col, r)
%GETTABLEVALUE  Row r of a table variable, unwrapped from a cell variable.
%
%   val = GETTABLEVALUE(col, r) returns col{r} when the table variable col
%   is a cell array, and the row col(r,:) otherwise. graphFromIndvEdgeTables
%   reads the endpoint attribute columns <attr>_u and <attr>_v with it.
%
% See also GRAPHFROMINDVEDGETABLES.

% A cell variable: the content of cell r; otherwise row r.
if iscell(col)
    val = col{r};
else
    val = col(r,:);
end

end