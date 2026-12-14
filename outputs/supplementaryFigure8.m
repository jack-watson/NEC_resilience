function out = supplementaryFigure8(R, opts)
%SUPPLEMENTARYFIGURE8  Supplementary Fig. 8: station counts by scale and system.
%
%   out = SUPPLEMENTARYFIGURE8(R) draws the nested donut chart of
%   plotScaleSystemDonut.m for the corridor graph R.net.G: stations by the
%   set of scales they serve (inner ring) and by system (outer ring). Under
%   necConfig's outputs.donut = "rev1" the counts come from the scale and
%   system fields, as in Rev1, which leaves out stations whose scale entry
%   is a one-element cell; under "layers" they come from the layer lists
%   (R.net.layers and R.net.member), each station once (tracker row 22). A
%   run saved before the setting existed is drawn as in Rev1; any other
%   value is the error supplementaryFigure8:donut.
%
%   out = SUPPLEMENTARYFIGURE8(R, Folder=folder) also saves the figure as
%   <folder>/FigS8_stationDonut.fig and .png (saveFigureFiles.m);
%   Name=name replaces the file name FigS8_stationDonut. Print=true draws
%   the chart of the layer lists at print size in the style of the display
%   items (decision D65; necTypeset.m): 183 by 115 mm, the labels in Arial
%   bold (7 pt in the inner ring, 6 pt elsewhere), and the regional ramp in
%   the green of the other figures and of the artwork, in place of Rev1's
%   purple.
%
% INPUT
%   R    run state (NEC_main.m, loadRun.m): cfg and net
%
% OUTPUT  out, a struct:
%   figure  the figure
%   data    donut, the counting rule drawn ("rev1" or "layers")
%   files   the two paths written (empty without Folder)
%
% See also PLOTSCALESYSTEMDONUT, LOADNETWORK, NECCONFIG, SAVEFIGUREFILES.

arguments
    R (1,1) struct
    opts.Folder (1,1) string = ""
    opts.Name (1,1) string = "FigS8_stationDonut"
    opts.Print (1,1) logical = false
end

% The counting rule; a run saved before outputs.donut existed is drawn
% as in Rev1
donut = "rev1";
if isfield(R.cfg, "outputs") && isfield(R.cfg.outputs, "donut")
    donut = R.cfg.outputs.donut;
end
% The donut chart, counted from the scale and system fields (Rev1) or
% from the layer lists
fig = figure("Name", "Boston-Washington viz: donut");
print = opts.Print && donut == "layers";
st = necStyle();
switch donut
    case "rev1"
        plotScaleSystemDonut(R.net.G, fig)
    case "layers"
        if print
            % At print size (D65): the regional ramp in the green of the
            % other figures, dark to light
            set(fig, "Color", "w", "Units", "centimeters", "Position", [2 2 st.print.double / 10, 11.5]);
            g = st.scaleColors(2, :);
            plotScaleSystemDonut(R.net.G, fig, [], R.net, struct("regional", [0.55 * g; g + 0.6 * (1 - g)]))
            local_print(fig, st.print);
        else
            plotScaleSystemDonut(R.net.G, fig, [], R.net)
        end
    otherwise
        error("supplementaryFigure8:donut", "Unknown outputs.donut ""%s"".", donut);
end
% The figure, its rule and the files written
out = struct("figure", fig, "data", struct("donut", donut), ...
    "files", saveFigureFiles(fig, opts.Folder, opts.Name));
end


function local_print(fig, P)
%LOCAL_PRINT  The donut at print size (D65): the plot box filling the
%   figure under its title; each label's LaTeX bold (\textbf, \mathbf) as
%   Arial bold words; then the print type (necTypeset.m), with the inner
%   ring's labels at the size of axis labels; and a label of the outer
%   ring that meets another, or comes within 2 points of it, moved out
%   along its slice's radius until it is clear (at most to 0.93 of the
%   ring's radius).
ax = findall(fig, "Type", "axes");
ax.Units = "normalized";
ax.Position = [0.01, 0.01, 0.98, 0.91];
inner = gobjects(0);
for h = [findall(ax, "Type", "text"); ax.Title].'
    s = string(h.String);
    s = regexprep(s, '^\$\\textbf\{(.*)\}\$$', '$1');
    s = regexprep(s, '^\$\\mathbf\{(.*)\}\$$', '$1');
    s = replace(s, ["\textrm{ }", "\%", "\&"], [" ", "%", "&"]);
    s = regexprep(s, ' {2,}', ' ');
    if h.FontSize >= 14 && h ~= ax.Title
        inner(end + 1) = h; %#ok<AGROW>
    end
    set(h, "String", s, "Interpreter", "none", "FontWeight", "bold");
end
necTypeset(fig);
set(inner, "FontSize", P.text);
% Labels of the outer ring (centred, between radii 0.35 and 1) that meet
% or come within m (2 points, in data units of the equal axes): the
% second of a pair moves out along its radius
t = findall(ax, "Type", "text");
t = t(~ismember(t, inner) & string(get(t, "HorizontalAlignment")) == "center");
ax.Units = "points";
m = 2 / min(ax.Position(3) / diff(ax.XLim), ax.Position(4) / diff(ax.YLim));
ax.Units = "normalized";
for pass = 1:20
    moved = false;
    for i = 1:numel(t)
        for j = i + 1:numel(t)
            a = t(i).Extent; b = t(j).Extent;
            if a(1) < b(1) + b(3) + m && b(1) < a(1) + a(3) + m && a(2) < b(2) + b(4) + m && b(2) < a(2) + a(4) + m
                p = t(j).Position(1:2);
                r = norm(p);
                if r < 0.93
                    t(j).Position(1:2) = p * min(0.93, r + 0.03) / r;
                    moved = true;
                end
            end
        end
    end
    if ~moved, break, end
end
end
