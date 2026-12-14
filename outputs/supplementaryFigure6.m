function out = supplementaryFigure6(C, opts)
%SUPPLEMENTARYFIGURE6  Supplementary Fig. 6: RWBC rankings under the 22 gravity models.
%
%   out = SUPPLEMENTARYFIGURE6(C) draws, from the comparison of the gravity
%   set (compareConfigurations.m on the baseline and the 22 gravity runs,
%   tracker row 45), four panels against the gravity parameter theta, for
%   the RWBC rankings (the one metric whose ranking uses the gravity
%   model); lines are
%   means over the 15 systems, shaded bands the systems' interquartile
%   range, power-law models in one colour and exponential in another
%   (Rev1 Supplement S4.2; Rev1 drew the means with
%   gravityResilienceSensitivity.m):
%     a  the run's isolated against its connected ranking: Spearman r_s
%     b  each ranking against the baseline's: r_s of the connected
%        (solid) and the isolated (dashed) rankings
%     c  the run's isolated against its connected top-10 list: overlap
%     d  each top-10 list against the baseline's: overlap of the connected
%        (solid) and the isolated (dashed) lists (tied stations in node
%        order in both runs, D63)
%   The baseline's gravity model (power law, theta = 1.5) is marked by a
%   dotted vertical line, named in panel a's legend; its second run
%   (grav_power_1.50) is left out.
%
%   out = SUPPLEMENTARYFIGURE6(C, Name=Value) sets
%     Metric  metric label (default "RWBC")
%     Folder  save the figure as <Folder>/<Name>.fig and .png
%             (saveFigureFiles.m; default "", nothing saved)
%     Name    file name (default "SuppFig6_gravityRankings")
%     Print   true to draw it at print size in the style of the display
%             items (decision D65; necPrintFigure.m): 183 by 130 mm
%             (default false)
%
% OUTPUT  out, a struct:
%   figure  the figure
%   data    table, one row per run and panel quantity: id, model, theta,
%           quantity, mean, q25 and q75 over the systems
%   files   the paths written (empty without Folder)
%
% See also COMPARECONFIGURATIONS, SUPPLEMENTARYTABLE4, SUPPLEMENTARYFIGURE7,
%          MAKEDISPLAYITEMS.

arguments
    C (1,1) struct
    opts.Metric (1,1) string = "RWBC"
    opts.Folder (1,1) string = ""
    opts.Name (1,1) string = "SuppFig6_gravityRankings"
    opts.Print (1,1) logical = false
end

% The runs, one per model, with their form and parameter
[runs, form, theta] = local_runs(C.runs);
rk = C.rankings(C.rankings.metric == opts.Metric, :);
qty = ["spearmanIC", "spearmanC0", "spearmanI0", "overlapIC", "overlapC0", "overlapI0"];
data = table();
for i = 1:height(runs)
    r = rk(rk.id == runs.id(i), :);
    for q = qty
        x = r.(q);
        s = 1 + 99 * startsWith(q, "overlap");      % overlaps in percent
        data = [data; table(runs.id(i), form(i), theta(i), q, s * mean(x, "omitnan"), ...
            s * prctile(x, 25), s * prctile(x, 75), VariableNames=["id", "model", "theta", ...
            "quantity", "mean", "q25", "q75"])]; %#ok<AGROW>
    end
end

% The four panels
st = necStyle();
cols = [st.metricColors(1, :); st.metricColors(2, :)];
models = ["power", "exponential"];
fig = figure("Color", "w", "Units", "centimeters", "Position", [2 2 22 16], ...
    "Name", "Supplementary Fig. 6");
tl = tiledlayout(fig, 2, 2, "TileSpacing", "compact", "Padding", "compact");
panels = {"spearmanIC", ["spearmanC0", "spearmanI0"], "overlapIC", ["overlapC0", "overlapI0"]};
ylab = ["$r_s$, isolated with connected ranking", "$r_s$ with the baseline's ranking", ...
    "Isolated--connected top-10 overlap (\%)", "Top-10 overlap with the baseline (\%)"];
styles = ["-", "--"];
hm = gobjects(1, 2);
for p = 1:4
    ax = nexttile(tl); hold(ax, "on")
    for f = 1:2
        for j = 1:numel(panels{p})
            d = sortrows(data(data.model == models(f) & data.quantity == panels{p}(j), :), "theta");
            fill(ax, [d.theta; flipud(d.theta)], [d.q25; flipud(d.q75)], cols(f, :), ...
                "FaceAlpha", 0.10, "EdgeColor", "none");
            hl = plot(ax, d.theta, d.mean, styles(j), "Color", cols(f, :), "LineWidth", 1.3, ...
                "Marker", "o", "MarkerSize", 3.5, "MarkerFaceColor", cols(f, :));
            if j == 1
                hm(f) = hl;
            end
        end
    end
    hb = xline(ax, 1.5, ":", "Color", [0.3 0.3 0.3]);
    set(ax, "XLim", [0.4, 3.1], "XTick", 0.5:0.5:3, "Box", "off", "YGrid", "on", "XGrid", "on", ...
        "GridColor", [0.88 0.88 0.88], "GridAlpha", 1, "FontSize", 9)
    xlabel(ax, "$\theta$", "Interpreter", "latex")
    ylabel(ax, ylab(p), "Interpreter", "latex")
    text(ax, -0.12, 1.02, char('a' + p - 1), "Units", "normalized", "FontWeight", "bold", "FontSize", 11, ...
        "VerticalAlignment", "bottom")
    if p == 1
        % (at print size, one row along the top, above the bands)
        if opts.Print
            legend(ax, [hm, hb], ["Power law", "Exponential", "Baseline model"], "Location", "north", ...
                "NumColumns", 3, "FontSize", 8, "Box", "off");
        else
            legend(ax, [hm, hb], ["Power law", "Exponential", "Baseline model"], "Location", "best", ...
                "FontSize", 8, "Box", "off");
        end
    elseif p == 2 || p == 4
        hs = [plot(ax, nan, nan, "-k"), plot(ax, nan, nan, "--k")];
        legend(ax, hs, ["Connected", "Isolated"], "Location", "best", "FontSize", 8, "Box", "off");
    end
end
if opts.Print
    necPrintFigure(fig, [st.print.double, 130]);
end
out = struct("figure", fig, "data", data, "files", saveFigureFiles(fig, opts.Folder, opts.Name));
end


function [runs, form, theta] = local_runs(runs)
%LOCAL_RUNS  The runs of the gravity set, one per model (the baseline kept,
%   its model's other run left out), with each run's form and parameter
%   from its gravity label "<form> <parameter>".
parts = split(runs.gravity, " ");
form = parts(:, 1);
theta = str2double(parts(:, 2));
base = runs.isBaseline;
dup = ~base & form == form(base) & theta == theta(base);
runs = runs(~dup, :);
form = form(~dup);
theta = theta(~dup);
end
