function out = diagnosticFigures(R, opts)
%DIAGNOSTICFIGURES  Rev1's descriptive and diagnostic figures, not in the paper.
%
%   out = DIAGNOSTICFIGURES(R) draws the figures of bosWashMain.m that no
%   display item uses (Rev1's miscPlotsTF figures and the per-layer figures
%   of Section 7), for the performance measure m, named:
%     map_basic, map_efficiency, map_betweenness, map_ridership, map_rwbc
%                     corridor maps (plotBosWash.m, Section 5), the
%                     stations coloured by the efficiency loss on their
%                     removal (basic, and efficiency with plotBosWash's
%                     top-10 labels), betweenness (with its top-10
%                     labels), ridership and RWBC
%     map_<layer>     the 15 layer maps, <layer> the layer's code
%                     (necNames().layers.short): every station in one
%                     colour, without node labels
%     lambdaR_<m>     lambda_r of five metrics by layer (Section 8): RWBC,
%                     betweenness, degree, closeness and efficiency loss
%     degreeDistributions  degree histograms of G and of each layer
%                     (Section 12)
%     curves_<layer>_<m>  the RWBC failure and recovery curves of each
%                     layer, one figure per layer (Section 7)
%   and, with Alluvial=true, the alluvial diagrams of the top-10 lists of
%   every layer and metric (alluvTopk.m; Rev1's Figure 4, alluvTF): 90
%   figures, alluvial_<layer>_<metric>, <metric> the field name of
%   necNames().metrics.name. Under random tie-breaking (D19) they draw the
%   first distinct order of each lens. lambda_r is read in the column
%   order of a run of all six metrics.
%
%   out = DIAGNOSTICFIGURES(R, Name=Value) sets
%     Measure   performance measure m of the curves and of lambda_r
%               (default: the run's first, R.curves.measures(1))
%     Alluvial  also draw the alluvial diagrams (default false)
%     Folder    save each figure as <Folder>/Diag_<name>.fig and .png
%               (saveFigureFiles.m; default "", nothing saved)
%     Close     close each figure once saved (default false)
%
% OUTPUT
%   out  struct array, one element per figure: name (as above), figure
%        (its handle, deleted once closed) and files (the paths written)
%
% See also MAKEOUTPUTS, PLOTBOSWASH, ALLUVTOPK, FIGURE4B, SAVEFIGUREFILES.

arguments
    R (1,1) struct
    opts.Measure (1,1) string = string(R.curves.measures(1))
    opts.Alluvial (1,1) logical = false
    opts.Folder (1,1) string = ""
    opts.Close (1,1) logical = false
end

% Styles, names, the graphs and the station values of the corridor maps:
% RWBC, the efficiency loss on removal rescaled to [0, 1], betweenness
st = necStyle();
nm = necNames();
sysNames = nm.layers.name.';
layerScale = nm.layers.scale.';
rshpVarNames = nm.layers.rshpVar.';
S = R.net.S;
G = R.net.G;
G.Nodes.rwbc = R.metrics.connected.rwbc;
nodeRmEff = rescale(1 - R.metrics.efficiencyRemoval.P, 0, 1);
bc = R.metrics.connected.betweenness;
Ccol = st.corridor;
textSz = st.textSize;
out = struct("name", {}, "figure", {}, "files", {});
% Save, record and, under Close, close one figure (local_keep)
keep = @(out, name, fig) local_keep(out, name, fig, opts.Folder, opts.Close);

% --- Section 5: corridor and layer maps --------------------------------------
% Corridor maps: the turbo colour map, markers sized by the value
params = struct();
params.graphPlot.colorMap = @turbo;
params.graphPlot.markerSize = "proportional";
params.graphPlot.nodeVar = "none";
params.graphPlot.textColor = false;
f = figure("Name", "Boston-Washington viz: basic");
plotBosWash(G, nodeRmEff, params, f); out = keep(out, "map_basic", f);
f = figure("Name", "Boston-Washington viz: efficiency");
params.graphPlot.nodeVar = "efficiency";
plotBosWash(G, nodeRmEff, params, f); out = keep(out, "map_efficiency", f);
f = figure("Name", "Boston-Washington viz: betweenness");
params.graphPlot.nodeVar = "betweenness";
plotBosWash(G, bc, params, f); out = keep(out, "map_betweenness", f);
f = figure("Name", "Boston-Washington viz: ridership");
params.graphPlot.nodeVar = "none";
plotBosWash(G, G.Nodes.rshp, params, f); out = keep(out, "map_ridership", f);
f = figure("Name", "Boston-Washington viz: ridership-weighted betweenness centrality");
plotBosWash(G, G.Nodes.rwbc, params, f); out = keep(out, "map_rwbc", f);
% Layer maps: nodeVar names the layer's ridership column, which
% plotBosWash.m does not use, and the values are all equal, so every
% station has one colour (as Rev1 drew them); node labels removed
for i = 1:numel(S)
    pSi = struct("graphPlot", params.graphPlot);
    pSi.graphPlot.nodeVar = rshpVarNames(i);
    f = plotBosWash(S{i}, ones(height(S{i}.Nodes),1), pSi);
    f.Children(2).Children.NodeLabel = [];
    out = keep(out, "map_" + nm.layers.short(i), f);
end

% --- Section 8: lambda_r by layer --------------------------------------------
lam = R.scores.(opts.Measure).lambdaR;   % columns: degree, closeness, efficiency, betweenness, RWBC, DomiRank
% Rev1's names of the five columns drawn (not DomiRank, column 6)
rRdc = lam(:,1); rRcc = lam(:,2); rRed = lam(:,3); rRbc = lam(:,4); rRrwbc = lam(:,5);
% The layers in Rev1's order (Amtrak, regional, urban) as LaTeX categories
eOrd = nm.order.rev1;
sysCats = categorical("$\quad$" + sysNames(eOrd));
sysCats = reordercats(sysCats, "$\quad$" + sysNames(eOrd));
q = st.quadColors;
% Bars of five metrics, coloured by the scale ramps: Amtrak (row 1),
% regional (rows 2-9), urban (rows 10-15)
f = figure;
rRbar = barh(sysCats, [rRrwbc(eOrd), rRbc(eOrd), rRdc(eOrd), rRcc(eOrd), rRed(eOrd)], Interpreter="latex", FaceAlpha=0.8); hold on
set(rRbar, "FaceColor", "flat")
for ii = 1:5; rRbar(ii).CData(10:15,:) = q.urban(ii,:).*ones(6,3); end
for ii = 1:5; rRbar(ii).CData(2:9,:) = q.regional(ii,:).*ones(8,3); end
for ii = 1:5; rRbar(ii).CData(1,:) = q.intercity(ii,:); end
set(rRbar, "FaceAlpha", 0.7, "EdgeAlpha", 0.2)
% The line lambda_r = 1, no y ticks, every second x tick, the x label
xline(1, "-", "$\bf{\beta}_{r}$", Interpreter="latex", Alpha=0.3, LabelVerticalAlignment="top", FontSize=14)
rRbar(1).Parent.YTick = [];
rRbar(5).FontSize = 12; box off
ax = rRbar.Parent; xt = ax.XTick;
xt(2:2:numel(xt)) = []; ax.XTick = xt;
xlabel("$\lambda_{r} (G,S)$", Interpreter="latex", FontSize=20)
out = keep(out, "lambdaR_" + opts.Measure, f);

% --- Section 12: degree distributions ----------------------------------------
% The corridor's histogram in the first tile, each layer's after it,
% all on the corridor's x range
f = figure("Name", "Degree distributions");
sp1 = subplot(4,4,1); hold on
histogram(degree(G), 15)
ylabel("Counts"); xlabel("Degree"); title("Northeast Corridor")
xlim([0,10])
for i = 1:numel(S)
    subplot(4,4,1+i); hold on
    histogram(degree(S{i}), BinEdges=-0.5:10.5)
    title(sysNames(i))
    xlim(sp1.XLim)
end
out = keep(out, "degreeDistributions", f);

% --- Section 7: curves of each layer, one figure per layer -------------------
% Corridor curves (gold) and layer curves (scale colour), connected solid
% and isolated dotted, with t_0, t_{f-r} and t_r; the legend on the last
% layer's figure
E_arr_rwbc = R.curves.(opts.Measure).rwbc;
for i = 1:numel(S)
    scaleTF = layerScale(i) == ["Urban", "Commuter", "National"];
    scaleColi = st.scaleColors(scaleTF,:);
    GfrPlt = E_arr_rwbc{i,1}; SfrPlt = E_arr_rwbc{i,2};
    % Where the step labels sit (Rev1: at the top for four layers, in the
    % middle for the others)
    if any(sysNames(i) == ["NYC Subway", "Metro-North", "NJ Transit", "SEPTA Regional"])
        LblVAi = "top"; LblHAi = "left";
    else
        LblVAi = "middle"; LblHAi = "left";
    end
    f = figure;
    plt1 = plot(GfrPlt(1,:), '-', LineWidth=3, Color=Ccol); hold on
    plt2 = plot(GfrPlt(2,:), ':', LineWidth=3, Color=Ccol);
    plt3 = plot(SfrPlt(1,:), "-", LineWidth=3, Color=scaleColi);
    plt4 = plot(SfrPlt(2,:), ":", LineWidth=3, Color=scaleColi);
    xline((numel(GfrPlt(1,:))+1)/2, "-k", "$t_{f \textrm{-} r}$", Interpreter="latex", ...
        FontSize=textSz, LabelVerticalAlignment=LblVAi, LabelHorizontalAlignment=LblHAi)
    xline(1, "-k", "$t_{0}$", Interpreter="latex", FontSize=textSz, LabelVerticalAlignment=LblVAi, LabelHorizontalAlignment=LblHAi)
    xline(numel(GfrPlt(1,:)), "-k", "$t_{r}$", Interpreter="latex", FontSize=textSz, ...
        LabelVerticalAlignment=LblVAi, LabelHorizontalAlignment="right")
    title(sysNames(i), Interpreter="latex", FontSize=textSz)
    ax = gca; ax.Box = "off";
    set(ax,'TickLength',[0.01 0]); ax.XTick = [0, ax.XTick(end)/2, ax.XTick(end)]; ax.YTick = [0, 0.5, 1];
    xlabel("Step ($t$)", Interpreter="latex", FontSize=textSz); ylabel("$\rho_{\textrm{inst}}$", Interpreter="latex", FontSize=textSz+4)
    if i == numel(S)
        legend([plt1, plt2, plt3, plt4], ...
            ["$G^{\sigma}_{C}(t)$", "$G^{\sigma}_{I}(t)$", "$S^{\sigma}_{C}(t)$", "$S^{\sigma}_{I}(t)$"], ...
            Interpreter="latex", FontSize=textSz)
    end
    out = keep(out, "curves_" + nm.layers.short(i) + "_" + opts.Measure, f);
end

% --- Section 7: alluvial diagrams of the top-10 lists (Rev1 Figure 4) --------
if opts.Alluvial
    % Rev1's settings and titles; the patches take the ramp of the layer's
    % scale; one figure per layer and metric
    alluvOpts = struct; alluvOpts.textLabels = false; alluvOpts.rankFontSize = 13;
    alluvOpts.outputFigs = true;
    titles = dictionary(["betweenness", "rwbc", "domirank", "degree", "closeness", "efficiencyDelta"], ...
        ["Betweenness", "Passenger-Weighted Betweenness", "Domirank", "Degree", "Closeness", "$\delta$ Efficiency"]);
    for i = 1:numel(S)
        scaleTF = layerScale(i) == ["Urban", "Commuter", "National"];
        alluvOpts.patchColors = st.alluvialPatches{scaleTF};
        names = S{i}.Nodes.Name;
        for h = ["betweenness", "rwbc", "domirank", "degree", "closeness", "efficiencyDelta"]
            f = figure;
            alluvTopk(names(R.orders.(h).isolated{i}(:, 1)), names(R.orders.(h).connected{i}(:, 1)), 10, alluvOpts);   % first order drawn (D19)
            title(sysNames(i) + ", " + titles(h), Interpreter="latex")
            if h == "rwbc"
                f.Position = [ 772, -26, 767, 1100];  % renders RWBC alluvial plots in size/aspect shown in paper
            end
            out = keep(out, "alluvial_" + nm.layers.short(i) + "_" + h, f);
        end
    end
end
end


function out = local_keep(out, name, fig, folder, closeTF)
%LOCAL_KEEP  Save one diagnostic figure, record it, and close it if asked.
%   out is the struct array of figures so far, name the figure's name, fig
%   its handle, folder the output folder ("" saves nothing) and closeTF
%   whether to close it. The files are <folder>/Diag_<name>.fig and .png.
%   Returns out with one element added.
files = saveFigureFiles(fig, folder, "Diag_" + name);
out(end + 1) = struct("name", name, "figure", fig, "files", files);
if closeTF
    close(fig)
end
end
