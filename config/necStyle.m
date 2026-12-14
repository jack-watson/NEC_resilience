function style = necStyle()
%NECSTYLE  Colours, markers and layouts shared by the NEC figures.
%
%   style = NECSTYLE() returns, as a struct, the plot settings that
%   bosWashMain.m set in its Sections 7, 8, 13 and 14, so that every output
%   function draws with the same values (tracker row 22). Colours are RGB
%   rows in [0, 1].
%     scaleColors   3-by-3 RGB: urban, regional, intercity (Section 7)
%     corridor      RGB of corridor curves and connected bars (gold)
%     isolatedToConnected  RGB of the I->C bars of Fig. 3a
%     layerColors   15-by-3 RGB by layer for the displacement plots: the
%                   eight regional layers, Amtrak, the six urban layers
%     quadColors    struct of 5-by-3 RGB ramps: urban, regional, intercity
%                   (the lambda_r bars of Section 8)
%     alluvialPatches  3-by-1 cell of 15-by-3 RGB ramps: urban, regional,
%                   intercity (the alluvial diagrams of Section 7)
%     tileOrder     1-by-16 tile of each layer in the 4-by-4 layouts of
%                   Section 7 (entries 1-15; tile 16 holds no layer)
%     markers       1-by-6 markers of the six metrics (Section 14)
%     fan           colours of Fig. 4a: urban mean, regional mean, Amtrak,
%                   and the regional fan's base colour
%     textSize      font size of the per-layer figures (Section 7)
%   and, for the Rev2 display items and inspection figures (tracker row 34):
%     metricColors  6-by-3 RGB of the six metrics in the order of
%                   necNames().metrics, the first six slots of the dataviz
%                   reference palette (CVD-checked for adjacent pairs); the
%                   markers above are their second encoding
%     groupColors   3-by-3 RGB of the accessibility groups own, cross and
%                   other: the accent blue, orange and grey
%     grey, ink     RGB of context marks and of reference lines and text
%   and, for Figs. 5 and 7 drawn in the visual language of Figs. 3, 4, 6
%   and 8 (decision D88):
%     phaseColors   struct of RGB of the header blocks: recovery and
%                   failure (the blocks of Fig. 6) and neutral (grey)
%     scaleInk      struct of RGB of the scales as Fig. 6 draws them
%                   (layerColors): Urban, Regional and Intercity, the
%                   values of necNames().layers.scaleLabel
%     metricLineColors  6-by-3 RGB of the six metrics' lines in Fig. 7, in
%                   the order of necNames().metrics: the four path-based
%                   metrics in the manuscript's accents (closeness violet,
%                   efficiency loss orange, betweenness the orchid of
%                   Fig. 3a, RWBC the corridor gold, darkened for a line)
%                   and degree and DomiRank in greys
%   and, for the inspection figures of the analysis runs (tracker rows
%   44-50):
%     measureColors 3-by-3 RGB of the performance measures efficiency,
%                   giant component and accessibility (necNames().measures):
%                   slots 3, 7 and 8 of the dataviz reference palette
%                   (CVD-checked), apart from the metrics' other slots
%   and, for the Rev2 display items drawn at print size (decision D65):
%     print         struct: widths single (89 mm), oneHalf (120 mm) and
%                   double (183 mm) and maxHeight (170 mm), after Nature's
%                   figure guide; font (Arial, as MATLAB draws Helvetica);
%                   sizes in points of text (axis labels, titles), tick
%                   (tick labels), legend, small (notes in the panels) and
%                   letter (bold panel letters); mathScale (LaTeX math
%                   beside Arial words, necRichText.m); line widths in
%                   points axis, line, thin and hair; tickLength in points;
%                   token (legend sample length, points); grid (RGB)
%   Scale order in scaleColors and the ramps: urban, regional, intercity,
%   matching ["Urban", "Commuter", "National"] in G and
%   necNames().layers.scaleLabel ["Urban", "Regional", "Intercity"].
%
% See also NECNAMES, NECCONFIG.

% --- Rev1's settings (bosWashMain.m Sections 7, 8, 13 and 14) ------------
style = struct();
% Scales: urban red, regional green, intercity blue
style.scaleColors = [hex2rgb("#cb4335 "); hex2rgb("#27ae60"); hex2rgb("#007cff")];
% Corridor curves and connected bars (gold); the I->C bars of Fig. 3a
style.corridor = hex2rgb("#FFC300");
style.isolatedToConnected = hex2rgb("#B8098F");
% Layers in their canonical order: eight regional (green), Amtrak (blue),
% six urban (red)
style.layerColors = [hex2rgb("#28AD29").*ones(8,3); hex2rgb("#4542B5"); hex2rgb("#AD2828").*ones(6,3)];
% Ramps of the lambda_r bars, light to dark, by scale
style.quadColors = struct( ...
    "urban", [hex2rgb("#f5b7b1"); hex2rgb("#d98880"); hex2rgb("#e74c3c"); hex2rgb("#b03a2e"); hex2rgb("#822b21")], ...
    "regional", [hex2rgb("#d5f5e3"); hex2rgb("#82e0aa"); hex2rgb("#52be80"); hex2rgb("#1e8449"); hex2rgb("#166034")], ...
    "intercity", [hex2rgb("#d6eaf8"); hex2rgb("#7fb3d5"); hex2rgb("#2e86c1"); hex2rgb("#1a5276"); hex2rgb("#0d293b")]);
% Alluvial patches: ramps of pcLen colours from a dark to a pale shade of
% each scale's colour
pcLen = 15;
ramp = @(a, b) [linspace(a(1),b(1),pcLen)', linspace(a(2),b(2),pcLen)', linspace(a(3),b(3),pcLen)'];
style.alluvialPatches = {ramp(hex2rgb("#C90000"), hex2rgb("#F2D3D3")); ...
    ramp(hex2rgb("#0BA100"), hex2rgb("#D4F2D3")); ramp(hex2rgb("#000DC9"), hex2rgb("#D3D5F2"))};
% Tile of each layer in the 4-by-4 layouts
style.tileOrder = [1 2 5 6 ...
                   9 10 13 14 ...
                   15 3 4 7 ...
                   8 11 12 16];
% Markers of the six metrics; Fig. 4a's colours; font size
style.markers = ["+", "o", "square", "^", "diamond", 'x'];
style.fan = struct("urbanMean", hex2rgb("#7D0000"), "regionalMean", hex2rgb("#006316"), ...
    "intercity", hex2rgb("#0991B8"), "regionalBase", [0 .8 0]);
style.textSize = 14;

% --- Rev2 display items and inspection figures (tracker row 34) ----------
% Metrics in the order of necNames().metrics; accessibility groups own,
% cross and other; context and reference greys
style.metricColors = [hex2rgb("#2a78d6"); hex2rgb("#eb6834"); hex2rgb("#1baf7a"); ...
    hex2rgb("#eda100"); hex2rgb("#e87ba4"); hex2rgb("#008300")];
style.groupColors = [hex2rgb("#2a78d6"); hex2rgb("#eb6834"); hex2rgb("#9b9a97")];
style.grey = [0.62 0.62 0.62];
style.ink = [0.25 0.25 0.25];

% --- Figs. 5 and 7 in the language of Figs. 3, 4, 6 and 8 (decision D88) --
% Header blocks of the phases and a neutral one; the scales as Fig. 6
% draws them; the metrics' lines of Fig. 7 in the order of
% necNames().metrics
style.phaseColors = struct("recovery", hex2rgb("#719676"), "failure", hex2rgb("#E8A1A1"), ...
    "neutral", hex2rgb("#8A9099"));
style.scaleInk = struct("Urban", hex2rgb("#AD2828"), "Regional", hex2rgb("#28AD29"), ...
    "Intercity", hex2rgb("#4542B5"));
style.metricLineColors = [hex2rgb("#74808C"); hex2rgb("#7D4FB3"); hex2rgb("#E8833A"); ...
    hex2rgb("#B8098F"); hex2rgb("#EDAE00"); hex2rgb("#3D4349")];

% --- Inspection figures of the analysis runs (tracker rows 44-50) --------
% Performance measures in the order of necNames().measures
style.measureColors = [hex2rgb("#1baf7a"); hex2rgb("#6250d6"); hex2rgb("#e34948")];

% --- Print size of the Rev2 display items (decision D65) ----------------
% Nature's figure guide: 89, 120-136 or 183 mm wide, at most 170 mm tall;
% text of 5-7 pt in a sans-serif face, panel letters of 8 pt in bold, lines
% of 0.25-1 pt. Words in Arial, math in LaTeX (necRichText.m, necTypeset.m)
style.print = struct("single", 89, "oneHalf", 120, "double", 183, "maxHeight", 170, ...
    "font", "Arial", "text", 7, "tick", 6, "legend", 6, "small", 6, "letter", 8, ...
    "mathScale", 1.1, "axis", 0.5, "line", 0.75, "thin", 0.5, "hair", 0.25, ...
    "tickLength", 2.5, "token", 10, "grid", [0.88 0.88 0.88]);
end
