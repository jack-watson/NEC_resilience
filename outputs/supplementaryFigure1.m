function out = supplementaryFigure1(R, opts)
%SUPPLEMENTARYFIGURE1  Supplementary Fig. 1: top-10 RWBC rank shifts of every layer.
%
%   out = SUPPLEMENTARYFIGURE1(R) draws, in a 4-by-4 tiled layout, the rank
%   shift at positions 1-10 of each layer's isolated top 10 under the
%   connected lens (I->C, scale colour) and of its connected top 10 under
%   the isolated lens (C->I, gold) (bosWashMain.m Section 7, tiled layout
%   tl1, drawn by Rev1 only in its top-10 runs). The shifts are
%   R.compare.topk.shift.rwbc (compareLenses.m, rankShiftArrays.m): the
%   station at position p of one lens's order has the shift p minus its
%   rank in the other lens. The legend, in the last layer's tile, gives
%   both definitions.
%
%   out = SUPPLEMENTARYFIGURE1(R, Name=Value) sets
%     K       list size: positions 1 to K are drawn (default 10)
%     Folder  save the figure as <Folder>/<Name>.fig and .png
%             (saveFigureFiles.m; default "", save nothing)
%     Name    file name (default "FigS1_rankShiftBySystem")
%     Print   true to draw the Rev2 figure at print size in the style of
%             the display items (decision D65; necStyle().print,
%             necTypeset.m): 183 by 150 mm (default false; the rev1
%             preset ignores it)
%
%   The Rev1 caption describes the colours the other way round (tracker
%   rows 21 and 61). For a run of the rev1 preset the figure is Rev1's.
%   For any other run (Supplementary Fig. 1 of the Rev2 Supplement; tracker
%   row 55) the panels take the names of Table 1 (necNames tableName,
%   D58), the legend takes the empty sixteenth tile, and an x tick next
%   to zero is left out where its label would run into zero's (closer than
%   12% of the axis range), keeping the larger shift.
%
% INPUT
%   R    run state after the comparison step (NEC_main.m, loadRun.m), with
%        R.compare.topk.shift.rwbc
%
% OUTPUT  out, a struct:
%   figure  the figure
%   data    I2C and C2I, 15-by-1 cells of each layer's K-by-1 shifts in the
%           order of necNames().layers, and k, the list size
%   files   the two paths written (empty without Folder)
%
% See also FIGURE3A, COMPARELENSES, RANKSHIFTARRAYS, SAVEFIGUREFILES.

arguments
    R (1,1) struct
    opts.K (1,1) double {mustBeInteger, mustBePositive} = 10
    opts.Folder (1,1) string = ""
    opts.Name (1,1) string = "FigS1_rankShiftBySystem"
    opts.Print (1,1) logical = false
end

% Styles, the layers' names and scales, and the RWBC rank shifts of every
% station of every layer
st = necStyle();
nm = necNames();
sysNames = nm.layers.name.';
layerScale = nm.layers.scale.';
dChg_arr_rwbc = R.compare.topk.shift.rwbc;   % Col 1 = C2I, Col 2 = I2C
kBars = opts.K;
Ccol = st.corridor;
tileOrder = st.tileOrder;
nSys = numel(sysNames);
rev1 = isfield(R, "cfg") && isfield(R.cfg, "preset") && R.cfg.preset == "rev1";
if ~rev1
    sysNames = nm.layers.tableName.';
end

% One tile per layer, at its place in the 4-by-4 layout (necStyle.m); at
% print size, 183 by 150 mm with compact tiles (D65)
print = opts.Print && ~rev1;
if print
    fig1 = figure("Color", "w", "Units", "centimeters", "Position", [2 2 st.print.double / 10, 15]);
    tl1 = tiledlayout(fig1, 4, 4, "TileSpacing", "compact", "Padding", "compact");
else
    fig1 = figure; tl1 = tiledlayout(fig1, 4,4);
end
[dI2C, dC2I] = deal(cell(nSys, 1));
for i = 1:nSys
    % The layer's colour by its scale in G (necStyle.m's order), and the
    % shifts at positions 1 to k of each lens's order
    scaleTF = layerScale(i) == ["Urban", "Commuter", "National"];
    scaleColi = st.scaleColors(scaleTF,:);
    dI2Crwbc = dChg_arr_rwbc{i,2}(1:kBars); dC2Irwbc = dChg_arr_rwbc{i,1}(1:kBars);
    dI2C{i} = dI2Crwbc; dC2I{i} = dC2Irwbc;

    % Bars of the I->C (scale colour) and C->I (gold) shifts, position 1 at
    % the top; y ticks at #1, #floor(k/2) and #k; x ticks at zero and the
    % extreme shifts, only the larger in magnitude when both have one sign
    % (the y ticks once each, for k <= 2 too)
    yt = unique([1, max(1, floor(kBars/2)), kBars]);
    ytickLbls = "#" + string(yt');
    minLimrwbc = min([dI2Crwbc; dC2Irwbc]);
    maxLimrwbc = max([dI2Crwbc; dC2Irwbc]);
    xtrwbc = [minLimrwbc, maxLimrwbc];

    ti = nexttile(tl1, tileOrder(i));
    bhi = barh(1:kBars, [dI2Crwbc, dC2Irwbc]); hold on
    if prod(xtrwbc) > 0
        xt = sort([0, xtrwbc(abs(xtrwbc) == max(abs(xtrwbc)))]);
    else
        xt = sort([xtrwbc, 0]);
    end
    if ~rev1
        % Rev2: leave out a nonzero tick too close to zero's
        span = max(xt) - min(xt);
        near = xt ~= 0 & abs(xt) < 0.12 * span;
        if any(near) && nnz(xt ~= 0) > 1
            xt(near) = [];
        end
    end
    xticks(unique(xt))
    yticks(yt)
    yticklabels(ytickLbls)
    set(gca, 'YDir','reverse')
    set(bhi, "FaceAlpha", 0.7, "EdgeAlpha", 0)
    bhi(1).FaceColor = scaleColi;
    bhi(2).FaceColor = Ccol;
    ti.YAxisLocation = "right";

    title(ti, sysNames(i), Interpreter="latex")
    % The legend of both shifts, once, in the last layer's tile (Rev1) or
    % in the empty sixteenth tile (Rev2)
    if i == nSys
        lg = legend(["$\delta R_{I \rightarrow C} = R^{\sigma}_{I} \left ( V^{\sigma,k}_{I} \right ) - R^{\sigma}_{C} \left ( V^{\sigma,k}_{I} \right )$",...
            "$\delta R_{C \rightarrow I} = R^{\sigma}_{C} \left ( V^{\sigma,k}_{C} \right ) - R^{\sigma}_{I} \left ( V^{\sigma,k}_{C} \right )$"],...
            Interpreter="latex", FontSize=14);
        if ~rev1
            free = setdiff(1:16, tileOrder(1:nSys));
            lg.Layout.Tile = free(1);
            lg.FontSize = 11;
        end
    end
end

if print
    for ax = findall(fig1, "Type", "axes").'
        ax.Box = "off";
    end
    necTypeset(fig1);
end

% The figure, its data and the files written
out = struct("figure", fig1, "data", struct("I2C", {dI2C}, "C2I", {dC2I}, "k", kBars), ...
    "files", saveFigureFiles(fig1, opts.Folder, opts.Name));
end
