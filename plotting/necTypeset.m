function info = necTypeset(fig, opts)
%NECTYPESET  The print style of the Rev2 display items, applied to a figure once drawn (decision D65).
%
%   info = NECTYPESET(fig) sets the type and the axes of fig in the print
%   style of necStyle().print, after Nature's figure guide:
%     axes        Arial tick labels of P.tick points, axis lines of P.axis
%                 points, ticks of P.tickLength points (outward, or inward
%                 on an axes with its box drawn, whose top and right ticks
%                 would otherwise reach into its title and its
%                 neighbours), tick labels with a true minus sign
%                 (U+2212) on numeric axes (exponents included), and no
%                 minor grid
%     labels      axis labels and titles of P.text points, titles not bold
%     texts       other texts of P.small points; a bold single lower-case
%                 letter is a panel letter, of P.letter points; a text
%                 tagged "necLetter" is a panel letter placed, once the
%                 layout is final, at the upper-left corner of its axes'
%                 tight box (plot box with tick labels, axis labels and
%                 title), moved by UserData [dx dy] points if given
%     legends     replaced by necLegend.m (P.legend points), unless
%                 Legends=false, which only sets their type
%     colour bars as the axes
%   Every string is set by what it holds: words alone in Arial (LaTeX's
%   text escapes such as \% become their characters, and \textbf{...}
%   bold); math alone in LaTeX at P.mathScale times the size; and words
%   with math by necRichText.m, words in Arial and math in LaTeX on one
%   baseline. An axis label or title of words and math stays in the axes
%   as a placeholder of no-break spaces of the same length with no colour,
%   so that the axes and tiled layouts keep the room it takes, and the
%   pieces are drawn over it once the layout is final. Strings for the TeX
%   interpreter are read by necTexToLatex.m. The figure is marked (appdata
%   "necPrint") so that saveFigureFiles.m and makeDisplayItems.m export it
%   at its own size, with no cropping. Call it once, last, after every
%   label, limit and tick is set.
%
%   info = NECTYPESET(fig, Name=Value) sets
%     Legends    replace the native legends (default true)
%     Minus      true minus signs in tick labels (default true)
%     Keep       texts to leave as they are (graphics array; default none)
%
% OUTPUT  info, a struct: rich (the labels and texts drawn in pieces, as a
%   table: object, kind, string), legends (the necLegend.m structs) and
%   warnings (strings)
%
% See also NECRICHTEXT, NECLEGEND, NECOVERLAPS, NECSTYLE, SAVEFIGUREFILES.

arguments
    fig (1,1) matlab.ui.Figure
    opts.Legends (1,1) logical = true
    opts.Minus (1,1) logical = true
    opts.Keep = gobjects(0)
end
P = necStyle().print;
setappdata(fig, "necPrint", true);
fig.Color = "w";
warn = strings(0, 1);
rich = table(gobjects(0, 1), strings(0, 1), strings(0, 1), cell(0, 1), ...
    VariableNames=["object", "kind", "string", "color"]);

% --- Axes: rulers, ticks, labels and the other texts ----------------------
axs = findall(fig, "Type", "axes");
axs = axs(~ismember(string(get(axs, "Tag")), ["necLegend", "necOverlay"]));
for ax = axs(:).'
    set(ax, "FontName", P.font, "FontSize", P.tick, "LabelFontSizeMultiplier", 1, ...
        "TitleFontSizeMultiplier", 1, "LineWidth", P.axis, "TickDir", "out", ...
        "XMinorGrid", "off", "YMinorGrid", "off");
    if ax.Box == "on"
        % (a boxed axes repeats its ticks on the top and right edges)
        ax.TickDir = "in";
    end
    ax.TickLength = local_tickLength(ax, P.tickLength);
    % Tick labels: words in Arial unless they hold math
    if ax.TickLabelInterpreter ~= "none"
        lab = [string(ax.XTickLabel); string(ax.YTickLabel)];
        if ax.TickLabelInterpreter == "latex" && ~any(contains(lab, "$"))
            ax.TickLabelInterpreter = "none";
            local_untex(ax);
        elseif ax.TickLabelInterpreter == "tex" && ~any(contains(lab, ["\", "^", "_"]))
            ax.TickLabelInterpreter = "none";
        end
    end
    % Labels and title
    for f = ["XLabel", "YLabel", "ZLabel", "Title", "Subtitle"]
        if ~isprop(ax, f) || isempty(ax.(f)), continue, end
        h = ax.(f);
        if ismember(h, opts.Keep), continue, end
        [rich, warn] = local_text(h, P.text, true, rich, warn);
        if f == "Title" || f == "Subtitle"
            h.FontWeight = "normal";
        end
    end
    % Other texts: panel letters and notes
    own = [ax.XLabel, ax.YLabel, ax.ZLabel, ax.Title, ax.Subtitle];
    for h = findall(ax, "-depth", 1, "Type", "text").'
        if ismember(h, opts.Keep) || ismember(h.Tag, ["necRich", "necLetter"]) || any(h == own)
            continue
        end
        if local_isLetter(h)
            set(h, "FontName", P.font, "FontSize", P.letter, "FontWeight", "bold", "Interpreter", "none");
        else
            [rich, warn] = local_text(h, P.small, false, rich, warn);
        end
    end
end

% --- Colour bars ----------------------------------------------------------
for cb = findall(fig, "Type", "colorbar").'
    set(cb, "FontName", P.font, "FontSize", P.tick, "LineWidth", P.axis, "TickDirection", "out");
    if ~isempty(cb.Label) && ~ismember(cb.Label, opts.Keep)
        [rich, warn] = local_text(cb.Label, P.text, true, rich, warn);
    end
    if cb.TickLabelInterpreter == "latex" && ~any(contains(string(cb.TickLabels), "$"))
        cb.TickLabelInterpreter = "none";
    end
end

% --- Tiled layouts: their shared labels and title -------------------------
for tl = findall(fig, "Type", "tiledlayout").'
    for f = ["Title", "Subtitle", "XLabel", "YLabel"]
        h = tl.(f);
        if isempty(h) || isempty(h.String) || ismember(h, opts.Keep), continue, end
        if local_kind(h) == "mixed"
            warn(end + 1) = "A tiled layout's " + f + " mixes words and math; set it on an axes."; %#ok<AGROW>
            continue
        end
        [rich, warn] = local_text(h, P.text, true, rich, warn);
        h.FontWeight = "normal";
    end
end

% --- Annotations: the panel letters of composites -------------------------
for h = findall(fig, "Type", "textboxshape").'
    if ismember(h, opts.Keep), continue, end
    s = string(h.String);
    if isscalar(s) && ~isempty(regexp(s, '^[a-z]$', 'once'))
        set(h, "FontName", P.font, "FontSize", P.letter, "FontWeight", "bold");
    else
        set(h, "FontName", P.font, "FontSize", P.small);
    end
end

% --- Legends: their room in the layout first ------------------------------
lgs = findall(fig, "Type", "legend");
lgs = lgs(~ismember(lgs, opts.Keep) & string(get(lgs, "Visible")) == "on");
for lg = lgs(:).'
    if opts.Legends
        necLegend(lg, Prepare=true);
    else
        set(lg, "FontName", P.font, "FontSize", P.legend, "ItemTokenSize", [P.token, P.legend], "Box", "off");
    end
end

% --- True minus signs; then, the layout final, the pieces and legends ----
drawnow
if opts.Minus
    for ax = axs(:).'
        local_minus(ax);
    end
end
drawnow
for i = 1:height(rich)
    local_draw(rich.object(i), rich.kind(i), rich.string(i), rich.color{i});
end
for h = findall(fig, "Tag", "necLetter").'
    local_letter(h, P);
end
L = {};
if opts.Legends
    for lg = lgs(:).'
        L{end + 1} = necLegend(lg); %#ok<AGROW>
    end
end
info = struct("rich", rich, "legends", {L}, "warnings", warn);
for w = warn(:).'
    warning("necTypeset:text", "%s", w);
end
end


function [rich, warn] = local_text(h, fs, isLabel, rich, warn)
%LOCAL_TEXT  Set one text object by what its string holds; a label or
%   free text of words and math is queued for necRichText.m (a label kept
%   as a placeholder of its length, a free text hidden).
P = necStyle().print;
[kind, s, bold] = local_kind(h);
switch kind
    case "empty"
        return
    case "words"
        set(h, "Interpreter", "none", "String", s, "FontName", P.font, "FontSize", fs);
        if bold, h.FontWeight = "bold"; end
    case "math"
        set(h, "Interpreter", "latex", "String", s, "FontSize", fs * P.mathScale);
    case "tex"
        set(h, "FontName", P.font, "FontSize", fs);
        warn(end + 1) = "TeX markup left to the TeX interpreter: " + join(string(h.String), " / ");
    case "mixed"
        ax = ancestor(h, "axes");
        if isempty(ax)
            warn(end + 1) = "Words and math outside an axes left as they are: " + s;
            return
        end
        m = necRichText(ax, [0 0], s, FontSize=fs, Draw=false);
        col = h.Color;
        k = max(1, round(m.width / (0.2778 * fs)));
        set(h, "Interpreter", "none", "String", repmat(char(160), 1, k), "FontName", P.font, ...
            "FontSize", fs, "Color", "none");
        rich(end + 1, :) = {h, local_ifText(isLabel, "label", "text"), s, {col}};
end
end


function [kind, s, bold] = local_kind(h)
%LOCAL_KIND  What a text object's string holds: "empty", "words", "math",
%   "mixed" (words and math) or "tex" (TeX markup that could not be read);
%   s is the string to set (words unescaped; math and mixed as LaTeX), bold
%   whether every piece of words was \textbf.
raw = string(h.String);
raw = raw(:);
bold = false;
if isempty(raw) || all(strlength(raw) == 0)
    kind = "empty"; s = ""; return
end
switch string(h.Interpreter)
    case "none"
        kind = "words"; s = raw; return
    case "tex"
        if ~any(contains(raw, ["\", "^", "_"]))
            kind = "words"; s = raw; return
        end
        raw = necTexToLatex(raw);
end
% LaTeX (or TeX read as LaTeX): one line at a time
kinds = strings(numel(raw), 1);
s = raw;
b = false(numel(raw), 1);
ax = local_anyAxes(h);
for i = 1:numel(raw)
    m = necRichText(ax, [0 0], raw(i), Draw=false);
    p = m.pieces;
    if isempty(p)
        kinds(i) = "empty";
    elseif all(p.math)
        kinds(i) = "math";
    elseif ~any(p.math)
        kinds(i) = "words";
        s(i) = join(p.text, "");
        b(i) = all(p.bold);
    else
        kinds(i) = "mixed";
    end
end
kinds = kinds(kinds ~= "empty");
if isempty(kinds)
    kind = "empty";
elseif all(kinds == "words")
    kind = "words";
    bold = all(b);
elseif all(kinds == "math")
    kind = "math";
elseif isscalar(raw)
    kind = "mixed";
    s = raw;
else
    kind = "tex";   % several lines mixing words and math: left as they are
end
if kind == "mixed" && ~isscalar(s)
    kind = "tex";
end
end


function ax = local_anyAxes(h)
%LOCAL_ANYAXES  An axes for measuring: the text's own, or the figure's
%   first.
ax = ancestor(h, "axes");
if isempty(ax)
    ax = findall(ancestor(h, "figure"), "Type", "axes");
    ax = ax(1);
end
end


function local_draw(h, kind, s, col)
%LOCAL_DRAW  Draw a queued label or text in pieces at its place: by its
%   position, rotation and alignment, in points from its axes' corner.
ax = ancestor(h, "axes");
u = h.Units;
h.Units = "points";
pos = h.Position(1:2);
h.Units = u;
va = string(h.VerticalAlignment);
if va == "cap", va = "top"; end
rot = mod(round(h.Rotation), 360);
if ~ismember(rot, [0 90])
    warning("necTypeset:rotation", "Rotation %d drawn as 0: %s", rot, s);
    rot = 0;
end
necRichText(ax, pos, s, FontSize=h.FontSize, Rotation=rot, HorizontalAlignment=string(h.HorizontalAlignment), ...
    VerticalAlignment=va, Color=col, FontWeight=string(h.FontWeight));
if kind == "text"
    h.Visible = "off";
end
end


function local_letter(h, P)
%LOCAL_LETTER  A panel letter at the upper-left corner of its axes' tight
%   box, moved by UserData [dx dy] points if given.
ax = ancestor(h, "axes");
u = ax.Units;
ax.Units = "points";
ti = ax.TightInset;
ip = ax.InnerPosition;
ax.Units = u;
off = [0 0];
if isnumeric(h.UserData) && numel(h.UserData) == 2
    off = h.UserData(:).';
end
set(h, "FontName", P.font, "FontSize", P.letter, "FontWeight", "bold", "Interpreter", "none", ...
    "Units", "points", "HorizontalAlignment", "left", "VerticalAlignment", "top", "Clipping", "off");
h.Position = [-ti(1) + off(1), ip(4) + ti(4) + off(2), 0];
end


function local_untex(ax)
%LOCAL_UNTEX  Tick labels typed for LaTeX, as Arial prints them.
for f = ["XTickLabel", "YTickLabel"]
    lab = string(ax.(f));
    if isempty(lab), continue, end
    lab = replace(lab, ["\%", "\#", "\&", "$"], ["%", "#", "&", ""]);
    ax.(f) = lab;
end
end


function local_minus(ax)
%LOCAL_MINUS  True minus signs in the numeric tick labels of an axes,
%   with the ticks and labels then fixed. A label is numeric if it holds
%   nothing but digits, signs, points, commas, spaces, percent signs and
%   the marks of an exponent; words such as "Metro-North" keep their
%   hyphens.
for r = [ax.XAxis(:); ax.YAxis(:)].'
    if ~isa(r, "matlab.graphics.axis.decorator.NumericRuler") || r.TickLabelInterpreter == "latex"
        continue
    end
    lab = string(r.TickLabels);
    num = strlength(regexprep(lab, '[\d\s.,+\-%^{}eE\x{00D7}]|\\times', '')) == 0;
    if any(num & contains(lab, "-"))
        v = r.TickValues;
        r.TickValues = v;
        lab(num) = replace(lab(num), "-", char(8722));
        r.TickLabels = lab;
    end
end
end


function L = local_tickLength(ax, pts)
%LOCAL_TICKLENGTH  TickLength giving ticks of pts points: a share of the
%   longer side of the plot box.
u = ax.Units;
ax.Units = "points";
p = ax.InnerPosition;
ax.Units = u;
L = pts / max(p(3:4));
L = [L, L];
end


function tf = local_isLetter(h)
%LOCAL_ISLETTER  A panel letter: one lower-case letter in bold.
s = string(h.String);
tf = isscalar(s) && ~isempty(regexp(s, '^[a-z]$', 'once')) && h.FontWeight == "bold";
end


function t = local_ifText(cond, a, b)
%LOCAL_IFTEXT  a where cond holds, else b.
if cond, t = a; else, t = b; end
end
