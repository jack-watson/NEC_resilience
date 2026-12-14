function files = saveFigureFiles(fig, folder, name)
%SAVEFIGUREFILES  Save a figure as a MATLAB figure file and a 300-dpi PNG.
%
%   files = SAVEFIGUREFILES(fig, folder, name) writes <folder>/<name>.fig
%   (savefig) and <folder>/<name>.png (exportgraphics at 300 dpi), creating
%   the folder if needed, and returns the two paths; files of these names
%   are replaced. With folder "" it writes nothing and returns an empty
%   string array. The PNG is cropped to the figure's contents, except for
%   a figure drawn at print size (marked by necTypeset.m, decision D65),
%   which keeps its own size, so that the PNG prints at that size.
%
% INPUT
%   fig     the figure (matlab.ui.Figure)
%   folder  output folder, string scalar; "" saves nothing
%   name    file name without extension, string scalar
%
% OUTPUT
%   files   2-by-1 string array, the .fig and the .png path; 0-by-1 with
%           folder ""
%
% See also MAKEOUTPUTS, SAVEFIG, EXPORTGRAPHICS.

arguments
    fig (1,1) matlab.ui.Figure
    folder (1,1) string
    name (1,1) string
end

% Nothing is saved without a folder
files = strings(0, 1);
if folder == ""
    return
end
% The folder if needed, then the two files
if ~isfolder(folder)
    mkdir(folder);
end
files = [fullfile(folder, name + ".fig"); fullfile(folder, name + ".png")];
savefig(fig, files(1));
if isappdata(fig, "necPrint")
    exportgraphics(fig, files(2), Resolution=300, Padding="figure");
else
    exportgraphics(fig, files(2), Resolution=300);
end
end
