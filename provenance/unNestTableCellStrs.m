function edgeTableOut = unNestTableCellStrs(edgeTable, varNames)
%UNNESTTABLECELLSTRS  Nested cell entries of table variables as strings.
%
%   edgeTableOut = UNNESTTABLECELLSTRS(edgeTable, varNames) converts, row by
%   row, the entries of the cell variables varNames of the table edgeTable:
%   an entry that is a cell of several elements becomes one string with the
%   elements joined by ", " (e.g. {'NJT'; 'PATH'} becomes "NJT, PATH"), a
%   cell of one element becomes that element as a string (an empty cell an
%   empty string array), and a char vector becomes a string. Other entries
%   are unchanged, and the variables stay cell arrays. This puts list-valued
%   node attributes, such as the system_u and system_v columns of
%   edgeTableWithNodeAttr, in a form that a CSV file can hold;
%   toStringList undoes the joining.
%
% INPUT
%   edgeTable  table
%   varNames   string array of names of cell variables of edgeTable
%
% See also EDGETABLEWITHNODEATTR, TOSTRINGLIST, GRAPHFROMINDVEDGETABLES.

edgeTableOut = edgeTable;

% Convert entry i of each listed variable.
for i = 1:height(edgeTable)
    for j = 1:numel(varNames)
        varj = varNames(j);
        if iscell(edgeTable.(varj){i})
            % A nested cell: its elements joined, or its one element
            if numel(edgeTable.(varj){i}) > 1
                edgeTableOut.(varj){i} = strjoin(string(edgeTable.(varj){i}), ", ");
            else
                edgeTableOut.(varj){i} = string(edgeTable.(varj){i});
            end
        elseif ischar(edgeTable.(varj){i})
            % A char vector: as a string
            edgeTableOut.(varj){i} = string(edgeTable.(varj){i});
        end
    end
end


end