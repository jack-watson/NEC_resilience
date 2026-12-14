function out = supplementaryFigure7(runs, opts)
%SUPPLEMENTARYFIGURE7  Supplementary Fig. 7: RWBC failure and recovery under the 22 gravity models.
%
%   out = SUPPLEMENTARYFIGURE7(runs) reads the saved runs of the gravity
%   set (run folders or ids as loadRun.m takes them: the baseline and the
%   gravity runs, tracker row 45) and draws, for the RWBC orders (the one
%   metric whose ranking uses the gravity model) and one performance measure
%   (default network efficiency), four panels (Rev1 Supplement S4.3;
%   Rev1 drew them with gravityResilienceSensitivity.m):
%     a  recovery: the corridor recovery score rho_r against theta, mean
%        over the 15 systems, under the connected (solid) and the isolated
%        (dashed) orders, power-law and exponential models in two colours
%     b  failure: the corridor criticality-screening score D_f (D56), the
%        same way
%     c  failure-phase curves: the corridor's normalized performance
%        q_{G^k}(t) (audit D2) against normalized phase time, the mean
%        over the 15 systems of each model's curves, its range over the
%        22 models shaded and the baseline model's curve drawn, connected
%        and isolated orders
%     d  recovery-phase curves, the same way
%   Rev1's image (RSA_quad_02) labelled the recovery and failure panels the
%   wrong way round, and the failure score as rho_f where it plotted D_f
%   (tracker row 37); here each panel is labelled by what it plots. A
%   second run of the baseline's model (grav_power_1.50) is left out.
%
%   out = SUPPLEMENTARYFIGURE7(runs, Name=Value) sets
%     Measure  performance measure (default "efficiency")
%     Folder   save the figure as <Folder>/<Name>.fig and .png
%              (saveFigureFiles.m; default "", nothing saved)
%     Name     file name (default "SuppFig7_gravityResilience")
%     Print    true to draw it at print size in the style of the display
%              items (decision D65; necPrintFigure.m): 183 by 130 mm
%              (default false)
%
%   Errors: supplementaryFigure7:metric (a run without RWBC) and
%   supplementaryFigure7:baseline (no run of the baseline's model, power
%   law with theta 1.5).
%
% OUTPUT  out, a struct:
%   figure  the figure
%   data    scores (one row per run: id, model, theta, phase, connected and
%           isolated 15-system means) and curves (struct: t, the phase-time
%           grid, and per phase the matrices of the 15-system mean curves,
%           models by grid points, connected and isolated, with the
%           baseline's row index)
%   files   the paths written (empty without Folder)
%
% See also SUPPLEMENTARYFIGURE6, SUPPLEMENTARYTABLE4, RUNSTRESSTESTS,
%          MAKEDISPLAYITEMS.

arguments
    runs (1,:) string
    opts.Measure (1,1) string = "efficiency"
    opts.Folder (1,1) string = ""
    opts.Name (1,1) string = "SuppFig7_gravityResilience"
    opts.Print (1,1) logical = false
end

% Each run's model, RWBC scores and the 15-system mean of its corridor
% curves on a common grid of normalized phase time (0 to 1, 101 points)
t = linspace(0, 1, 101);
n = numel(runs);
[form, id] = deal(strings(n, 1));
theta = nan(n, 1);
sc = nan(n, 2, 2);             % run x phase (recovery, failure) x lens (C, I)
crv = nan(n, numel(t), 2, 2);  % run x grid x phase (failure, recovery) x lens (C, I)
for i = 1:n
    [R, m] = loadRun(runs(i));
    form(i) = string(R.cfg.gravity.form);
    theta(i) = R.cfg.gravity.alpha;
    id(i) = string(m.runId);
    if isfield(R.scores, "metrics")
        names = string(R.scores.metrics);
    else
        names = necNames().metrics.name.';   % a run of all six, in their order
    end
    j = find(names == "rwbc", 1);
    if isempty(j)
        error("supplementaryFigure7:metric", "Run %s has no RWBC scores.", id(i));
    end
    FR = R.scores.(opts.Measure).FR;           % K x 4 x metrics x phase
    sc(i, :, 1) = squeeze(mean(FR(:, 1, j, :), 1)).';
    sc(i, :, 2) = squeeze(mean(FR(:, 2, j, :), 1)).';
    E = R.curves.(opts.Measure).rwbc;          % K x 2 cells: corridor, layer
    K = size(E, 1);
    for lens = 1:2
        cf = zeros(K, numel(t));
        cr = zeros(K, numel(t));
        for k = 1:K
            g = E{k, 1}(lens, :);
            N = (numel(g) - 1) / 2;
            cf(k, :) = interp1(linspace(0, 1, N + 1), g(1:N + 1), t);
            cr(k, :) = interp1(linspace(0, 1, N + 1), g(N + 1:end), t);
        end
        crv(i, :, 1, lens) = mean(cf, 1);
        crv(i, :, 2, lens) = mean(cr, 1);
    end
    clear R
end
% One run per model: the baseline's model once
b = find(form == "power" & theta == 1.5, 1);
if isempty(b)
    error("supplementaryFigure7:baseline", "No run of the baseline's model (power law, theta 1.5).");
end
dup = (form == "power" & theta == 1.5);
dup(b) = false;
keep = ~dup;
[form, theta, id, sc, crv] = deal(form(keep), theta(keep), id(keep), sc(keep, :, :), crv(keep, :, :, :));
b = find(form == "power" & theta == 1.5, 1);

% The figure
st = necStyle();
cols = [st.metricColors(1, :); st.metricColors(2, :)];
models = ["power", "exponential"];
nm = necNames();
fig = figure("Color", "w", "Units", "centimeters", "Position", [2 2 22 16], ...
    "Name", "Supplementary Fig. 7");
tl = tiledlayout(fig, 2, 2, "TileSpacing", "compact", "Padding", "compact");
ylab = ["Mean corridor " + nm.display.rhoR, "Mean corridor " + nm.display.Df];
titles = ["Recovery", "Failure"];
for p = 1:2
    ax = nexttile(tl); hold(ax, "on")
    hm = gobjects(1, 2);
    for f = 1:2
        m = form == models(f);
        [th, o] = sort(theta(m));
        y = sc(m, p, :);
        y = y(o, :, :);
        hm(f) = plot(ax, th, y(:, 1, 1), "-o", "Color", cols(f, :), "LineWidth", 1.3, "MarkerSize", 3.5, ...
            "MarkerFaceColor", cols(f, :));
        plot(ax, th, y(:, 1, 2), "--s", "Color", cols(f, :), "LineWidth", 1.3, "MarkerSize", 3.5);
    end
    hb = xline(ax, 1.5, ":", "Color", [0.3 0.3 0.3]);
    set(ax, "XLim", [0.4, 3.1], "XTick", 0.5:0.5:3, "Box", "off", "YGrid", "on", "XGrid", "on", ...
        "GridColor", [0.88 0.88 0.88], "GridAlpha", 1, "FontSize", 9)
    xlabel(ax, "$\theta$", "Interpreter", "latex")
    ylabel(ax, ylab(p), "Interpreter", "latex")
    title(ax, titles(p) + " scores", "FontWeight", "normal", "FontSize", 10)
    local_letter(ax, char('a' + p - 1))
    hs = [plot(ax, nan, nan, "-k"), plot(ax, nan, nan, "--k")];
    legend(ax, [hm, hb, hs], ["Power law", "Exponential", "Baseline model", "Connected order", "Isolated order"], ...
        "Location", "east", "FontSize", 8, "Box", "off");
end
phaseName = ["Failure", "Recovery"];
lensCol = [st.corridor; 0.35 0.35 0.35];
for p = 1:2
    ax = nexttile(tl); hold(ax, "on")
    h = gobjects(1, 2);
    for lens = 1:2
        M = crv(:, :, p, lens);
        fill(ax, [t, fliplr(t)], [min(M, [], 1), fliplr(max(M, [], 1))], lensCol(lens, :), ...
            "FaceAlpha", 0.25, "EdgeColor", "none");
        h(lens) = plot(ax, t, M(b, :), "-", "Color", lensCol(lens, :), "LineWidth", 1.5);
    end
    set(ax, "XLim", [0, 1], "Box", "off", "YGrid", "on", "XGrid", "on", "GridColor", [0.88 0.88 0.88], ...
        "GridAlpha", 1, "FontSize", 9)
    xlabel(ax, "Normalized phase time")
    ylabel(ax, "Mean corridor performance " + nm.display.qG, "Interpreter", "latex")
    title(ax, phaseName(p) + " phase", "FontWeight", "normal", "FontSize", 10)
    local_letter(ax, char('c' + p - 1))
    legend(ax, h, ["Connected order (baseline; band: 22 models)", "Isolated order (baseline; band: 22 models)"], ...
        "Location", "best", "FontSize", 8, "Box", "off");
end

phases = ["recovery", "failure"];
scores = table();
for i = 1:numel(id)
    for p = 1:2
        scores = [scores; table(id(i), form(i), theta(i), phases(p), sc(i, p, 1), sc(i, p, 2), ...
            VariableNames=["id", "model", "theta", "phase", "connected", "isolated"])]; %#ok<AGROW>
    end
end
curves = struct("t", t, "failure", struct("connected", crv(:, :, 1, 1), "isolated", crv(:, :, 1, 2)), ...
    "recovery", struct("connected", crv(:, :, 2, 1), "isolated", crv(:, :, 2, 2)), "baseline", b, "ids", id);
if opts.Print
    necPrintFigure(fig, [st.print.double, 130]);
end
out = struct("figure", fig, "data", struct("scores", scores, "curves", curves), ...
    "files", saveFigureFiles(fig, opts.Folder, opts.Name));
end


function local_letter(ax, tag)
%LOCAL_LETTER  The panel letter at the upper left of the axes.
text(ax, -0.12, 1.02, tag, "Units", "normalized", "FontWeight", "bold", "FontSize", 11, ...
    "VerticalAlignment", "bottom")
end
