function tf = isEmptyLike(x)
%ISEMPTYLIKE  True for an empty value, or for text that is missing or empty.
%
%   tf = ISEMPTYLIKE(x) is true if x is empty (isempty), if x is a string
%   array whose elements are all missing or of length zero, or if x is a
%   char array whose text has length zero; false otherwise, e.g. for a
%   numeric NaN. collapseNodeAttr drops such observations before it merges
%   the values observed at a node.
%
%   The char test is never true for a non-empty char row vector, whose
%   text has at least one character; for a char matrix of several rows tf
%   is a column, one value per row.
%
% See also COLLAPSENODEATTR, ISMISSING, STRLENGTH.

% Empty arrays of any class.
tf = isempty(x);

% Strings: every element missing or "".
if ~tf && isstring(x)
    tf = all(ismissing(x) | strlength(x) == 0);
end

% Char: text of length zero.
if ~tf && ischar(x)
    tf = strlength(string(x)) == 0;
end

end
