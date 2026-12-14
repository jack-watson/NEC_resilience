function files = writeTableFiles(T, D, folder, name, note, opts)
%WRITETABLEFILES  A table as CSV (full precision), display CSV and LaTeX rows.
%
%   files = WRITETABLEFILES(T, D, folder, name) writes
%     <folder>/<name>.csv          T, every column at full precision
%     <folder>/<name>_display.csv  D, the values as printed (strings)
%     <folder>/<name>.tex          the rows of D for a tabular, one line
%                                  each, "a & b & ... \\", with %, & and _
%                                  escaped outside $...$, after two comment
%                                  lines: "<name> rows (<name>)" and D's
%                                  column names, separated by " | "
%   creating the folder if needed, and returns the three paths as a 3-by-1
%   string array. With folder "" it writes nothing and returns an empty
%   string array.
%
%   files = WRITETABLEFILES(T, D, folder, name, note) puts note in the
%   first comment line instead.
%
%   files = WRITETABLEFILES(___, Breaks=b) puts \midrule before the rows
%   listed in b (row numbers of D), e.g. between the phases of a table.
%
% See also TABLEDOMIRANK, TABLEQUADRANTCOUNTS, TABLESENSITIVITY,
%          TABLESYSTEMLEVEL, TABLEWEIGHTEDMEANS.

arguments
    T table
    D table
    folder (1,1) string
    name (1,1) string
    note (1,1) string = ""
    opts.Breaks (1,:) double = []
end

% Nothing is written without a folder
files = strings(0, 1);
if folder == ""
    return
end
% The two CSV files: T at full precision, D as printed
if ~isfolder(folder), mkdir(folder); end
files = fullfile(folder, name + [".csv"; "_display.csv"; ".tex"]);
writetable(T, files(1));
writetable(D, files(2));
% The rows of D for a tabular, cells escaped outside math, with
% \midrule before the rows listed in Breaks
cells = arrayfun(@local_escape, string(D{:, :}));
rows = join(cells, " & ", 2) + " \\";
out = strings(0, 1);
for i = 1:numel(rows)
    if ismember(i, opts.Breaks)
        out(end + 1, 1) = "\midrule"; %#ok<AGROW>
    end
    out(end + 1, 1) = rows(i); %#ok<AGROW>
end
% Comment lines: the note, or "<name> rows (<name>)" without one, then
% the column names
head = "% " + name + " rows (" + name + ")";
if note ~= ""
    head = "% " + note;
end
writelines([head; "% columns: " + strjoin(string(D.Properties.VariableNames), " | "); out], files(3));
end


function s = local_escape(s)
%LOCAL_ESCAPE  Escape %, & and _ for LaTeX outside $...$ (math stays as written).
%   s is a string scalar, split at its $ signs: the odd pieces lie
%   outside math and are escaped.
parts = split(s, "$");
for i = 1:2:numel(parts)
    parts(i) = replace(parts(i), ["%", "&", "_"], ["\%", "\&", "\_"]);
end
s = join(parts, "$");
end
