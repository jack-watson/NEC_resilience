function out = figure4a(R, opts)
%FIGURE4A  Fig. 4a: connected minus isolated RWBC curves, by scale (fan charts).
%
%   out = FIGURE4A(R) draws, in four panels, the difference between the
%   connected-order and the isolated-order RWBC curves of each layer,
%   q_{S^k_C}(t) - q_{S^k_I}(t) (top) and q_{G^k_C}(t) - q_{G^k_I}(t)
%   (bottom), for the urban layers (left) and the regional layers with
%   Amtrak (right): percentile envelopes over the layers of each scale
%   (fanChart.m; percentiles 5-95, with a colour bar under each top panel
%   that keys each band by the central percentile range it spans), the
%   scale means and, on the right, Amtrak's curve. Each difference curve
%   is first resampled to 1,000 points on [0, 1], so that layers of
%   different sizes align, with the turnaround t_{f-r} at 0.5; the time
%   axis is this normalized time, ticked in quarters. The curves are
%   R.curves.<measure>.rwbc (runStressTests.m).
%
%   out = FIGURE4A(R, Measure=m, Folder=folder) draws performance measure
%   m (default: the first of the run) and saves the figure as
%   <folder>/Fig4a_curveDifferences.fig and .png; Name=name names the files
%   instead (default "Fig4a_curveDifferences"). Print=true draws the Rev2
%   panel at print size in the style of the display items (decision D65;
%   necStyle().print, necTypeset.m): 183 by 84 mm, Arial words and LaTeX
%   math; the rev1 preset ignores it.
%
%   No Rev1 code produced the published panel: bosWashMain.m Section 15
%   (Rev1 commit ba8caa6) stops on undefined variables, which its archive
%   copy of 26 July 2026 defines in a later section ("16. Composite
%   resilience plots (indv vs non)", EDiff through EDqUrbSsAvg). This
%   function takes those definitions and Section 15's drawing code. A run
%   of the rev1 preset keeps the axis labels of the published panel, R as
%   in its caption, where Section 15 wrote rho (tracker row 22), and its
%   time axis without ticks; any other run labels performance q(t) as the
%   text writes it, ticks the time axis, keys the colour bars by central
%   percentile range and names RWBC in the legend's title, with the
%   labels of necNames.m (audit D2). The colour bars and their labels
%   were rearranged by hand in the published composite; for the Rev2
%   presets the figure is laid out in code instead, at the size of its
%   region in Fig. 4 (36 by 17 cm; compositeFigure.m), with the legend in
%   the empty upper left of the lower-left panel (tracker row 55).
%
% OUTPUT  out, a struct:
%   figure  the figure
%   data    measure; xlq, the 1-by-1000 resampling points; EDq, 15-by-2
%           cell of the resampled differences ({k,1} corridor, {k,2}
%           layer); EDqUrbSsAvg, EDqUrbGsAvg, EDqComSsAvg and EDqComGsAvg,
%           the means over the urban and the regional layers (Ss layer,
%           Gs corridor)
%   files   the paths written
%
% See also FIGURE4B, FANCHART, RUNSTRESSTESTS, SAVEFIGUREFILES.

arguments
    R (1,1) struct
    opts.Measure (1,1) string = string(R.curves.measures(1))
    opts.Folder (1,1) string = ""
    opts.Name (1,1) string = "Fig4a_curveDifferences"
    opts.Print (1,1) logical = false
end

% The RWBC curves of the measure: {k,1} the corridor's and {k,2} the
% layer's, row 1 under the connected order and row 2 under the isolated
st = necStyle();
scaleCols = st.scaleColors;
E_arr_rwbc = R.curves.(opts.Measure).rwbc;
rev1 = isfield(R, "cfg") && isfield(R.cfg, "preset") && R.cfg.preset == "rev1";

% Labels: Rev1's for the rev1 preset; otherwise performance q(t), the
% normalized time axis, the colour bars' central percentile ranges and the
% ranking (necNames.m, audit D2)
if rev1
    ylab = ["$R(S_{C}) - R(S_{I})$", "$R(G_{C}) - R(G_{I})$"];
    xlab = "Step";
    cbLabel = "Percentile";
    lgTitle = "";
else
    nm = necNames();
    ylab = nm.display.qDiff;
    xlab = nm.display.time;
    cbLabel = nm.display.percentileRange;
    lgTitle = nm.display.rankings;
end

% Definitions of the archive copy (bosWashMain.m of 26 July 2026, Section
% 16): connected minus isolated, resampled to 1,000 points on [0, 1], and
% the means over the regional (1-8) and the urban (10-15) layers
EDiff = cellfun(@(x) x(1,:) - x(2,:), E_arr_rwbc, 'UniformOutput', false);
xlin = cellfun(@(x) linspace(0, 1, numel(x)), EDiff, 'UniformOutput', false);
xlq = linspace(0,1,1000);
EDq = cellfun(@(x,y) interp1(x, y, xlq), xlin, EDiff, "UniformOutput", false);
EDqUrb = EDq(10:15,:);
EDqCom = EDq(1:8,:);
EDqComGsAvg = mean(vertcat(EDqCom{:,1}),1);
EDqComSsAvg = mean(vertcat(EDqCom{:,2}),1);
EDqUrbGsAvg = mean(vertcat(EDqUrb{:,1}),1);
EDqUrbSsAvg = mean(vertcat(EDqUrb{:,2}),1);

% Section 15: composite resilience plot, quad separated. Four panels with
% the zero line, the turnaround t_{f-r} and common y limits; y labels on
% the left, x labels below
fig = figure("Name", "NoN vs. Indv resilience difference, quad");
for kk = 1:4; subplot(2,2,kk); hold on
    yline(0, '-k', Alpha=0.3);
    xline(0.5, '-k',"$t_{f \textrm{-} r}$", Interpreter="latex", FontSize=14, Alpha=0.3)
    ylim([-0.5, 0.6])
end
sp1 = subplot(2,2,1); ylabel(ylab(1), Interpreter="latex", FontSize=14);
sp2 = subplot(2,2,2);
sp3 = subplot(2,2,3); ylabel(ylab(2), Interpreter="latex", FontSize=14); xlabel(xlab, Interpreter="latex", FontSize=14)
sp4 = subplot(2,2,4); xlabel(xlab, Interpreter="latex", FontSize=14);

% Urban layers, layer scope (top left): fan, scale mean and the colour
% bar of the percentiles
subplot(2,2,1); hold on
[~, ~, cmapr] = fanChart(xlq, (vertcat(EDqUrb{:,2}))', 'mean');
plot(xlq, EDqUrbSsAvg, "-", Color=st.fan.urbanMean, LineWidth=2)
colormap(gca, flipud(cmapr)); cbr = colorbar; clim([5,95]); cbr.Ticks = (10:10:90)';
cbr.Location = "southoutside"; cbr.Label.Interpreter = "latex"; cbr.Label.String = cbLabel;
cbr.TickLabelInterpreter = "tex"; cbr.Label.FontSize = 11;

% Urban layers, corridor scope (bottom left)
subplot(2,2,3); hold on
fanChart(xlq, (vertcat(EDqUrb{:,1}))', 'mean');
plot(xlq, EDqUrbGsAvg, "-", Color=st.fan.urbanMean, LineWidth=2)

% Regional layers, layer scope (top right): green fan, Amtrak's curve,
% scale mean and colour bar
subplot(2,2,2); hold on
[~, ~, cmapg] = fanChart(xlq, (vertcat(EDqCom{:,2}))', 'mean', [], 'alpha', 0.2, 'colormap', {'shadesOfColor', st.fan.regionalBase});
plot(xlq, EDq{9,2}, "-", Color=st.fan.intercity, LineWidth=2)
plot(xlq, EDqComSsAvg, "-", Color=st.fan.regionalMean, LineWidth=2)
colormap(gca, flipud(cmapg)); cbg = colorbar; clim([5,95]); cbg.Ticks = (10:10:90)';
cbg.Location = "southoutside"; cbg.Label.Interpreter = "latex"; cbg.Label.String = cbLabel;
cbg.TickLabelInterpreter = "tex"; cbg.Label.FontSize = 11;

% Regional layers, corridor scope (bottom right)
subplot(2,2,4); hold on
fanChart(xlq, (vertcat(EDqCom{:,1}))', 'mean', [], 'alpha', 0.2, 'colormap', {'shadesOfColor', st.fan.regionalBase});
plot(xlq, EDq{9,1}, "-", Color=st.fan.intercity, LineWidth=2)
plot(xlq, EDqComGsAvg, "-", Color=st.fan.regionalMean, LineWidth=2)

% Ticks, and a legend of the scales from proxy markers outside the axes.
% The time axis: no ticks for the rev1 preset; otherwise quarters of the
% normalized time on every panel, labelled on the lower panels only
if rev1
    sp1.XTick = []; sp2.XTick = []; sp3.XTick = []; sp4.XTick = [];
else
    set([sp1 sp2 sp3 sp4], "XLim", [0 1], "XTick", 0:0.25:1);
    sp1.XTickLabel = []; sp2.XTickLabel = [];
end
sp1.YTick = [-0.3, 0, 0.3]; sp3.YTick = [-0.3, 0, 0.3]; sp4.YTick = []; sp2.YTick = [];
subplot(sp1); ph1 = scatter(1000, 1000, MarkerFaceColor=scaleCols(1,:), MarkerEdgeColor=scaleCols(1,:), MarkerFaceAlpha=0.4, MarkerEdgeAlpha=0.4);
ph2 = scatter(1000, 1000, MarkerFaceColor=scaleCols(2,:), MarkerEdgeColor=scaleCols(2,:), MarkerFaceAlpha=0.4, MarkerEdgeAlpha=0.4);
ph3 = scatter(1000, 1000, MarkerFaceColor=scaleCols(3,:), MarkerEdgeColor=scaleCols(3,:), MarkerFaceAlpha=0.4, MarkerEdgeAlpha=0.4);
lg = legend([ph1, ph2, ph3], ["Urban", "Regional", "Intercity"], Interpreter="latex", FontSize=14);
if lgTitle ~= ""
    lg.Title.String = lgTitle;
    lg.Title.Interpreter = "latex";
    lg.Title.FontWeight = "normal";
end

% Rev2 (tracker row 55): the figure at the size of its region in Fig. 4
% (36 by 17 cm), the panels and colour bars placed without the empty band
% that subplot leaves under the colour bars, and the legend in the empty
% upper left of the lower-left panel, clear of the curves. The Rev1 preset
% keeps the layout above
if ~rev1 && opts.Print
    % At print size (D65): two columns of 183 mm with 7-pt text, the
    % colour bars slim under the upper panels, lines scaled to the size
    local_print(fig, [sp1 sp2 sp3 sp4], [cbr cbg], lg, st.print);
elseif ~rev1
    fig.Units = "centimeters";
    fig.Position = [2 2 36 17];
    left = [0.07, 0.55];
    w = 0.42;
    sp1.InnerPosition = [left(1), 0.64, w, 0.33];
    sp2.InnerPosition = [left(2), 0.64, w, 0.33];
    sp3.InnerPosition = [left(1), 0.08, w, 0.36];
    sp4.InnerPosition = [left(2), 0.08, w, 0.36];
    cbr.Position = [left(1), 0.555, w, 0.03];
    cbg.Position = [left(2), 0.555, w, 0.03];
    lg.Units = "normalized";
    lg.Position(1:2) = [left(1) + 0.006, 0.44 - 0.008 - lg.Position(4)];
end

% The resampled curves and means, and the files written
data = struct("measure", opts.Measure, "xlq", xlq, "EDq", {EDq}, ...
    "EDqUrbSsAvg", EDqUrbSsAvg, "EDqUrbGsAvg", EDqUrbGsAvg, ...
    "EDqComSsAvg", EDqComSsAvg, "EDqComGsAvg", EDqComGsAvg);
out = struct("figure", fig, "data", data, "files", saveFigureFiles(fig, opts.Folder, opts.Name));
end


function local_print(fig, sp, cb, lg, P)
%LOCAL_PRINT  Fig. 4a at print size (D65): 183 by 84 mm; panels, colour
%   bars and legend placed in centimetres, with 9.5 mm under the lower
%   panels for their tick labels and the time axis' label, and 6 mm
%   between the columns, so that the end ticks' labels 1 and 0 stand
%   apart; means and Amtrak's curve at 1 pt, the turnaround's label at
%   the size of notes; then the print type.
fig.Units = "centimeters";
fig.Position = [2 2 P.double / 10, 8.4];
left = [1.1, 9.925];
w = 8.225;
set([sp cb], "Units", "centimeters");
sp(1).InnerPosition = [left(1), 5.35, w, 2.75];
sp(2).InnerPosition = [left(2), 5.35, w, 2.75];
sp(3).InnerPosition = [left(1), 0.95, w, 3.15];
sp(4).InnerPosition = [left(2), 0.95, w, 3.15];
cb(1).Position = [left(1), 5.02, w, 0.13];
cb(2).Position = [left(2), 5.02, w, 0.13];
for ax = sp
    for h = findobj(ax, "Type", "line").'
        if h.LineWidth >= 2, h.LineWidth = 1; end
    end
    for h = findobj(ax, "Type", "constantline").'
        h.LineWidth = P.hair;
        h.FontSize = P.small * P.mathScale;
    end
end
% The legend in the empty upper left of the lower-left panel, with its
% title, drawn by necLegend.m once the type is set
h = lg.PlotChildren;
s = string(lg.String);
t = join(string(lg.Title.String), " ");
delete(lg);
necTypeset(fig);
necLegend(h, s, Axes=sp(3), Location="northwest", Margin=3, Title=t);
end
