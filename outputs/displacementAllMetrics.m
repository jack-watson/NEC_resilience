function out = displacementAllMetrics(R, opts)
%DISPLACEMENTALLMETRICS  Supplementary Figs. 2 and 3: local against corridor scores, six metrics.
%
%   out = DISPLACEMENTALLMETRICS(R) draws, for each of the six metrics,
%   each layer's local score (x) against its corridor score (y) under the
%   isolated (hollow marker) and the connected order (filled), joined by a
%   line (displacementPlot.m): recovery rho_r on the top row and
%   failure-phase criticality D_f = 1 - rho_f on the bottom row
%   (bosWashMain.m, "All displacement plots"), for the run's first
%   performance measure. With the measure "efficiency" this is
%   Supplementary Fig. 2, with "gcc" Supplementary Fig. 3. The scores are
%   R.scores.<m>.FR (resilienceScores.m), whose metrics are taken to be
%   the six of necNames().metrics in their order.
%
%   out = DISPLACEMENTALLMETRICS(R, Name=Value) sets
%     Measure  performance measure m (default: the run's first,
%              R.scores.measures(1))
%     Folder   save the figure as <Folder>/<Name>.fig and .png
%              (saveFigureFiles.m; default "", nothing saved)
%     Name     file name (default "FigS3_displacementAll_gcc" for the
%              giant component, "FigS2_displacementAll_<m>" otherwise)
%     Print    true to draw the Rev2 figure at print size in the style of
%              the display items (decision D65; necStyle().print,
%              necTypeset.m): 183 by 88 mm, markers and lines scaled to
%              it (default false; the rev1 preset ignores it)
%   For a run of the rev1 preset the figure is Rev1's: its axis limits,
%   set by hand for each of the two measures (other measures keep the
%   limits of the data), its labels (1 - rho_f) and its legend inside the
%   second panel. For any other run it is Supplementary Fig. 2 or 3 of the
%   Rev2 Supplement (D58; tracker rows 54-55): the limits follow the data,
%   shared by the panels of a row in steps of 0.05, the failure axes are
%   labelled D_f (D56), the metrics by their abbreviations (RWBC), the
%   legend sits below the panels, and the panels outside the last column
%   have no x tick at their upper limit, where it would meet the next
%   panel's first.
%
%   The percentage changes these panels show, and their scale means quoted
%   in the text, are R.compare.<m>.pctChg_* and pctChgScaleMean
%   (compareLenses.m).
%
% OUTPUT  out, a struct:
%   figure  the figure
%   data    measure, and FR, the scores drawn (R.scores.<m>.FR)
%   files   the paths written
%
% See also FIGURE5, DISPLACEMENTPLOT, COMPARELENSES, SAVEFIGUREFILES.

arguments
    R (1,1) struct
    opts.Measure (1,1) string = string(R.scores.measures(1))
    opts.Folder (1,1) string = ""
    opts.Name (1,1) string = ""
    opts.Print (1,1) logical = false
end

% The file name: Supplementary Fig. 3 for the giant component, Fig. 2
% otherwise
if opts.Name == ""
    figNo = "S2";
    if opts.Measure == "gcc", figNo = "S3"; end
    opts.Name = "Fig" + figNo + "_displacementAll_" + opts.Measure;
end
% Scores, layer colours and metric labels
st = necStyle();
nm = necNames();
FRmatAll = R.scores.(opts.Measure).FR;
scCols = st.layerColors;
E_lbls_all = nm.metrics.label.';
% Rev1's figure for the rev1 preset; Rev2's labels and limits otherwise:
% one range per row over the six metrics, the local scores (FR columns
% 3-4) on x and the corridor scores (1-2) on y, with a margin of 0.02 in
% steps of 0.05
rev1 = isfield(R, "cfg") && isfield(R.cfg, "preset") && R.cfg.preset == "rev1";
rnd = @(v) [floor((min(v(:)) - 0.02) / 0.05) * 0.05, ceil((max(v(:)) + 0.02) / 0.05) * 0.05];
if rev1
    sep = " , ";
    lblR = ["$\rho_{\textrm{r }}(S)$", "$\rho_{\textrm{r }}(G)$"];
    lblF = ["$1 - \rho_{\textrm{f }}(S)$", "$1 - \rho_{\textrm{f }}(G)$"];
else
    E_lbls_all = nm.metrics.abbrev.';
    sep = ", ";
    lblR = ["$\rho_r(S^k)$", "$\rho_r(G^k)$"];
    lblF = ["$D_f(S^k)$", "$D_f(G^k)$"];
    limR = [rnd(FRmatAll(:, 3:4, :, 1)); rnd(FRmatAll(:, 1:2, :, 1))];
    limF = [rnd(FRmatAll(:, 3:4, :, 2)); rnd(FRmatAll(:, 1:2, :, 2))];
end

% Two rows (recovery, failure), one column per metric; at print size, 183
% by 88 mm (D65)
print = opts.Print && ~rev1;
fsupDisp = figure("Name", "Displacement scatter plot, all");
if print
    set(fsupDisp, "Color", "w", "Units", "centimeters", "Position", [2 2 st.print.double / 10, 8.8]);
end
pIdx = 1:6;
tiledlayout(2,numel(pIdx),'TileSpacing','compact','Padding','compact')

for ii = 1:numel(pIdx)
    % FR columns: 1 corridor connected, 2 corridor isolated, 3 layer
    % connected, 4 layer isolated; last index 1 recovery, 2 failure
    GsNoNR = FRmatAll(:, 1, pIdx(ii), 1); GsNoNF = FRmatAll(:, 1, pIdx(ii), 2);
    GsIndvR = FRmatAll(:, 2, pIdx(ii), 1); GsIndvF = FRmatAll(:, 2, pIdx(ii), 2);
    SsNoNR = FRmatAll(:, 3, pIdx(ii), 1); SsNoNF = FRmatAll(:, 3, pIdx(ii), 2);
    SsIndvR = FRmatAll(:, 4, pIdx(ii), 1); SsIndvF = FRmatAll(:, 4, pIdx(ii), 2);

    % Recovery: local (x) against corridor (y); y label on the first column
    spii = nexttile(ii); hold on
    axLbls = [lblR(1), ""];
    if ii == 1, axLbls(2) = lblR(2); end
    displacementPlot(SsNoNR, GsNoNR, SsIndvR, GsIndvR, scCols, E_lbls_all(pIdx(ii)) + sep + "Recovery", axLbls, 'o');

    % Legend on the second panel: the lines of layers 15 (urban), 3
    % (regional) and 9 (Amtrak) for the scales, and proxy markers outside
    % the axes for the orders
    if ii == 2
        sc3 = scatter(1000, 1000, 40, [0.3 0.3 0.3], MarkerFaceAlpha=0.8, LineWidth=1);
        sc4 = scatter(1000, 1000, 50, [0.3 0.3 0.3], "filled", MarkerFaceAlpha=0.8);
        if rev1
            l1 = legend([spii.Children(5), spii.Children(17), spii.Children(11), sc4, sc3], ...
                [ "Urban", "Regional", "Intercity", "Connected ($C$)", "Isolated ($I$)"], Interpreter="latex", Location="southeast", FontSize=12);
            l1.NumColumns = 2; l1.Title.String = "$\quad \quad$ System scale $\quad \quad$    Prioritization strategy $\quad$";
        else
            l1 = legend([spii.Children(5), spii.Children(17), spii.Children(11), sc4, sc3], ...
                ["Urban", "Regional", "Intercity", "Connected order ($C$)", "Isolated order ($I$)"], ...
                Interpreter="latex", FontSize=12, NumColumns=5, Box="off");
            l1.Layout.Tile = "south";
        end
    end
    % No y tick labels after the first column
    if ii > 1
        spii.YTickLabel = [];
    end

    % Square axes; Rev1's limits for the efficiency and the giant
    % component, or the data's (Rev2)
    axis(spii,'tight'); squareAxes(spii); daspect([1 1 1])
    if ~rev1
        xlim(limR(1, :)); ylim(limR(2, :))
        local_trim(spii, ii == numel(pIdx))
    else
        switch opts.Measure
            case "efficiency"
                xlim([0.1, 0.5]); ylim([0.5, 1])
            case "gcc"
                xlim([0.2, 0.7]); ylim([0.5, 1.1])
        end
    end

    % Failure: D_f = 1 - rho_f, local against corridor, likewise
    spii = nexttile(ii+numel(pIdx)); hold on
    axLbls = [lblF(1), ""];
    if ii == 1, axLbls(2) = lblF(2); end
    displacementPlot(SsNoNF, GsNoNF, SsIndvF, GsIndvF, scCols, E_lbls_all(pIdx(ii)) + sep + "Failure", axLbls, 'o');
    axis(spii,'tight'); squareAxes(spii); daspect([1 1 1])
    if ~rev1
        xlim(limF(1, :)); ylim(limF(2, :))
        local_trim(spii, ii == numel(pIdx))
    else
        switch opts.Measure
            case "efficiency"
                xlim([0.58, 1]); ylim([0, 0.7])
            case "gcc"
                xlim([0.5, 1.0]); ylim([0, 0.6])
        end
    end
    if ii > 1, spii.YTickLabel = []; end
end

% At print size: marks scaled to the size, then the print type
if print
    local_printMarks(fsupDisp);
    necTypeset(fsupDisp);
end

% The figure, the scores drawn and the files written
out = struct("figure", fsupDisp, "data", struct("measure", opts.Measure, "FR", FRmatAll), ...
    "files", saveFigureFiles(fsupDisp, opts.Folder, opts.Name));
end


function local_printMarks(fig)
%LOCAL_PRINTMARKS  Markers and lines of the screen figure scaled to print
%   size (D65): marker areas to 30%, marker edges at most 0.6 pt, and the
%   wide translucent lines between the two orders to half their width.
for h = findall(fig, "Type", "scatter").'
    h.SizeData = h.SizeData * 0.3;
    h.LineWidth = min(h.LineWidth, 0.6);
end
for h = findall(fig, "Type", "line").'
    if h.LineWidth > 3
        h.LineWidth = h.LineWidth / 2;
    end
end
end


function local_trim(ax, last)
%LOCAL_TRIM  Rev2: no x tick at the upper limit of a panel outside the
%   last column (last false), so that its tick label does not meet the
%   first of the panel to its right (tracker row 55).
if ~last
    t = ax.XTick;
    ax.XTick = t(abs(t - ax.XLim(2)) > 1e-9);
end
end
