function out = necRichText(parent, pos, str, opts)
%NECRICHTEXT  Text with its words in Arial and its math in LaTeX, on one baseline.
%
%   out = NECRICHTEXT(parent, pos, str) draws the string str in the axes
%   parent, at pos ([x y] in points from the lower-left corner of the
%   axes' plot box), in the print style of the Rev2 display items
%   (decision D65): the words in Arial, each span of math between dollar
%   signs in MATLAB's LaTeX interpreter (Computer Modern), one text object
%   per span, all on one baseline. MATLAB's LaTeX interpreter has no
%   sans-serif font, so a label that mixes words and symbols is drawn as
%   pieces. The interpreter places a piece by the bottom of its box, whose
%   depth below the baseline varies with the piece (subscripts, brackets),
%   so the baseline of each piece is found once per MATLAB session by
%   rendering it after a reference H (local_latexMetrics). In the words,
%   \% \& \# \_ and \$ become those characters, --- and -- the dashes, ~ a
%   no-break space and \textbf{...} bold; other LaTeX commands are left as
%   typed.
%
%   out = NECRICHTEXT(___, Name=Value) sets
%     FontSize   size of the words in points (default necStyle().print.text)
%     MathScale  size of the math relative to the words (default
%                necStyle().print.mathScale)
%     FontWeight "normal" (default) or "bold", of the words
%     Color      RGB of the text (default black)
%     Rotation   0 (default) or 90 (reading upwards)
%     HorizontalAlignment  "left" (default), "center" or "right": where pos
%                falls along the text
%     VerticalAlignment    "baseline" (default), "top", "middle" or
%                "bottom": where pos falls across the text, by the Arial
%                line box (0.905 em above the baseline, 0.212 em below)
%     Tag        tag of the text objects (default "necRich")
%     Draw       false to measure without drawing (default true)
%
% OUTPUT  out, a struct:
%   handles  the text objects in reading order (empty without Draw)
%   box      [x y w h] in points from the lower-left corner of the plot
%            box: the line box of the words, widened to the ink of the
%            math (the ink of a math piece may rise above or fall below
%            the line box)
%   width    the text's length along its direction, in points
%   pieces   table: text, math (logical), bold (logical), size, advance,
%            and the ink of the math pieces (inkL, inkR, inkB, inkT, em of
%            the piece's size, from its pen position and baseline)
%   Every text object carries in UserData a struct: group (an id shared by
%   the pieces of one call), box and math, which necOverlaps.m reads.
%
% EXAMPLE
%   ax = axes(Units="centimeters", Position=[1.5 1.2 6 4]);
%   necRichText(ax, [0 -20], "Change in $\rho_r$ (\% of $A_G(0)$)");
%
% See also NECTYPESET, NECLEGEND, NECOVERLAPS, NECSTYLE.

arguments
    parent (1,1) matlab.graphics.axis.Axes
    pos (1,2) double
    str (1,1) string
    opts.FontSize (1,1) double = NaN        % NaN: the style's size
    opts.MathScale (1,1) double = NaN
    opts.FontWeight (1,1) string {mustBeMember(opts.FontWeight, ["normal", "bold"])} = "normal"
    opts.Color = [0 0 0]
    opts.Rotation (1,1) double {mustBeMember(opts.Rotation, [0, 90])} = 0
    opts.HorizontalAlignment (1,1) string {mustBeMember(opts.HorizontalAlignment, ["left", "center", "right"])} = "left"
    opts.VerticalAlignment (1,1) string {mustBeMember(opts.VerticalAlignment, ["baseline", "top", "middle", "bottom"])} = "baseline"
    opts.Tag (1,1) string = "necRich"
    opts.Draw (1,1) logical = true
end
P = necStyle().print;
if isnan(opts.FontSize), opts.FontSize = P.text; end
if isnan(opts.MathScale), opts.MathScale = P.mathScale; end
fs = opts.FontSize;
fm = fs * opts.MathScale;
asc = 0.905; dsc = 0.212;             % Arial's line box (hhea), em
sb = 0.04;                            % room each side of a math piece, em of the words

% The pieces and their advances along the text
[txt, isMath, bold] = local_split(str);
n = numel(txt);
adv = zeros(n, 1); inkL = zeros(n, 1); inkR = zeros(n, 1); inkB = zeros(n, 1); inkT = zeros(n, 1);
sz = repmat(fs, n, 1);
for i = 1:n
    if isMath(i)
        m = local_latexMetrics(txt(i));
        sz(i) = fm;
        inkL(i) = m.inkL; inkR(i) = m.inkR; inkB(i) = m.inkB; inkT(i) = m.inkT;
        adv(i) = (m.inkR - m.inkL) * fm + 2 * sb * fs;
    else
        adv(i) = local_arialWidth(txt(i), fs, bold(i) || opts.FontWeight == "bold");
    end
end
W = sum(adv);
share = [0, 0.5, 1];
u0 = -W * share(opts.HorizontalAlignment == ["left", "center", "right"]);
rise = [0, asc, (asc - dsc) / 2, -dsc];
vb = -fs * rise(opts.VerticalAlignment == ["baseline", "top", "middle", "bottom"]);

% The box across the text: the words' line box and the math's ink
lo = vb - dsc * fs; hi = vb + asc * fs;
if any(isMath)
    lo = min(lo, vb + min(inkB(isMath) .* sz(isMath)));
    hi = max(hi, vb + max(inkT(isMath) .* sz(isMath)));
end
if opts.Rotation == 0
    box = [pos(1) + u0, pos(2) + lo, W, hi - lo];
else
    box = [pos(1) - hi, pos(2) + u0, hi - lo, W];
end
out = struct("handles", gobjects(0, 1), "box", box, "width", W, ...
    "pieces", table(txt, isMath, bold, sz, adv, inkL, inkR, inkB, inkT, ...
    VariableNames=["text", "math", "bold", "size", "advance", "inkL", "inkR", "inkB", "inkT"]));
if ~opts.Draw || n == 0
    return
end

% Draw: words from their pen position on the baseline; math by the bottom
% of its box, placed so that its ink starts sb after the pen and its
% baseline falls on the text's
persistent group
if isempty(group), group = 0; end
group = group + 1;
h = gobjects(n, 1);
u = u0;
for i = 1:n
    if isMath(i)
        m = local_latexMetrics(txt(i));
        pu = u + sb * fs - m.inkL * fm;
        pv = vb - m.base * fm;
        args = {"Interpreter", "latex", "FontSize", fm, "VerticalAlignment", "bottom"};
    else
        pu = u;
        pv = vb;
        w = "normal";
        if bold(i) || opts.FontWeight == "bold", w = "bold"; end
        args = {"Interpreter", "none", "FontName", P.font, "FontSize", fs, "FontWeight", w, ...
            "VerticalAlignment", "baseline"};
    end
    if opts.Rotation == 0
        xy = pos + [pu, pv];
    else
        xy = pos + [-pv, pu];
    end
    h(i) = text(parent, "Units", "points", "Position", [xy, 0], "String", txt(i), args{:}, ...
        "HorizontalAlignment", "left", "Rotation", opts.Rotation, "Color", opts.Color, ...
        "Clipping", "off", "Tag", opts.Tag, "PickableParts", "none", ...
        "UserData", struct("group", group, "box", box, "math", isMath(i)));
    u = u + adv(i);
end
out.handles = h;
end


function [txt, isMath, bold] = local_split(str)
%LOCAL_SPLIT  The pieces of a string: spans between unescaped dollar signs
%   are math (kept with their dollar signs); the words between them are
%   unescaped, and a \textbf{...} span of words becomes a bold piece.
s = char(str);
txt = strings(0, 1); isMath = false(0, 1); bold = false(0, 1);
% Positions of the unescaped dollar signs
d = regexp(s, '(?<!\\)\$');
if mod(numel(d), 2) == 1
    d = d(1:end - 1);   % an unmatched sign is a word character
end
edges = [0, d, numel(s) + 1];
for k = 1:numel(edges) - 1
    seg = s(edges(k) + 1:edges(k + 1) - 1);
    if mod(k, 2) == 0
        % A span of math (k even: between signs k-1 and k)
        if ~isempty(strtrim(seg))
            txt(end + 1, 1) = "$" + string(seg) + "$"; %#ok<AGROW>
            isMath(end + 1, 1) = true; bold(end + 1, 1) = false; %#ok<AGROW>
        end
    elseif ~isempty(seg)
        % Words, with any \textbf{...} spans split off as bold pieces
        [tok, rest] = regexp(seg, '\\textbf\{([^{}]*)\}', 'tokens', 'split');
        for j = 1:numel(rest)
            if ~isempty(rest{j})
                txt(end + 1, 1) = local_unescape(rest{j}); %#ok<AGROW>
                isMath(end + 1, 1) = false; bold(end + 1, 1) = false; %#ok<AGROW>
            end
            if j <= numel(tok) && ~isempty(tok{j}{1})
                txt(end + 1, 1) = local_unescape(tok{j}{1}); %#ok<AGROW>
                isMath(end + 1, 1) = false; bold(end + 1, 1) = true; %#ok<AGROW>
            end
        end
    end
end
end


function s = local_unescape(s)
%LOCAL_UNESCAPE  The characters of LaTeX's text escapes, as Arial prints
%   them: \% \& \# \_ \$ \{ \}, the dashes, ~ (no-break space) and
%   \textrm{...} (its content).
s = string(s);
s = regexprep(s, '\\textrm\{([^{}]*)\}', '$1');
s = replace(s, ["\%", "\&", "\#", "\_", "\$", "\{", "\}"], ["%", "&", "#", "_", "$", "{", "}"]);
s = replace(s, "---", char(8212));
s = replace(s, "--", char(8211));
s = replace(s, "~", char(160));
end


function w = local_arialWidth(s, fs, isBold)
%LOCAL_ARIALWIDTH  Advance width in points of s in Arial at fs points,
%   from Java's font metrics (the font's own advance widths, as MATLAB
%   draws them), or from a text object's extent where Java is missing.
persistent F
if isempty(F)
    F = struct("ok", usejava("awt"));
    if F.ok
        F.plain = java.awt.Font(necStyle().print.font, java.awt.Font.PLAIN, 1000);
        F.bold = java.awt.Font(necStyle().print.font, java.awt.Font.BOLD, 1000);
        F.frc = java.awt.font.FontRenderContext([], true, true);
    end
end
if F.ok
    f = F.plain;
    if isBold, f = F.bold; end
    w = f.getStringBounds(java.lang.String(char(s)), F.frc).getWidth() / 1000 * fs;
else
    ax = local_scratch();
    t = text(ax, 0, 0, s, "Units", "points", "FontName", necStyle().print.font, "FontSize", fs, ...
        "Interpreter", "none", "FontWeight", local_ifText(isBold, "bold", "normal"));
    w = t.Extent(3);
    delete(t);
end
end


function m = local_latexMetrics(s)
%LOCAL_LATEXMETRICS  Where the ink and the baseline of a LaTeX piece fall
%   in its text box, in em of its font size (cached for the session).
%   The piece is rendered alone, anchored at the lower-left corner of its
%   box, at 24 points and 600 dpi: the ink's left and right edges (inkL,
%   inkR) from the anchor; then after a reference H and a quad: the H's
%   flat foot gives the baseline's height above the box's bottom (base).
%   inkB and inkT are the ink's bottom and top from the baseline. A
%   reference Arial H on its baseline gives the threshold offset of an
%   anti-aliased foot, which both renders share.
persistent cache foot
if isempty(cache)
    cache = containers.Map("KeyType", "char", "ValueType", "any");
end
key = char(s);
if isKey(cache, key)
    m = cache(key);
    return
end
[ax, fig] = local_scratch();
fs = 24; res = 600; px = res / 72;
x0 = 12; y0 = 30;
if isempty(foot)
    % The rows by which the last dark row of a flat foot sits above its
    % baseline (Arial H on its baseline)
    local_size(fig, ax, [80 80]);
    text(ax, x0, y0, "H", "FontName", "Arial", "FontSize", fs, "Interpreter", "none", ...
        "VerticalAlignment", "baseline");
    [rows, ~, Hpx] = local_ink(fig, res);
    foot = (Hpx - rows(end)) / px - y0;          % points above the baseline
end
inner = extractBetween(string(s), 2, strlength(s) - 1);
% Room for the piece and the reference H before it (the scratch figure
% only grows: a text drawn before a resize is printed at the wrong scale,
% so it is drawn again after)
cla(ax);
t = text(ax, x0, y0, s, "Interpreter", "latex", "FontSize", fs, "Units", "points");
width = t.Extent(3);
local_size(fig, ax, [5 * fs + 2 * x0 + 1.2 * width, 4 * fs + 2 * y0]);
text(ax, x0, y0, s, "Interpreter", "latex", "FontSize", fs, ...
    "VerticalAlignment", "bottom", "HorizontalAlignment", "left");
[rows, cols, Hpx] = local_ink(fig, res);
m = struct("inkL", 0, "inkR", 0, "inkB", 0, "inkT", 0, "base", 0.25);
if isempty(rows)
    cache(key) = m;
    return
end
yBottom = (Hpx - rows(end)) / px;          % points, the ink's bottom
yTop = (Hpx - rows(1) + 1) / px;
m.inkL = ((cols(1) - 1) / px - x0) / fs;
m.inkR = (cols(end) / px - x0) / fs;
% The baseline: the reference H's foot, in the same box
cla(ax);
text(ax, x0, y0, "$H\quad " + inner + "$", "Interpreter", "latex", "FontSize", fs, ...
    "VerticalAlignment", "bottom", "HorizontalAlignment", "left");
[~, ~, ~, g] = local_ink(fig, res);
c = find(any(g, 1), 1);
gap = find(~any(g(:, c:end), 1), 1);
H = g(:, c:c + gap - 2);
rH = find(any(H, 2), 1, "last");
yBase = (Hpx - rH) / px - foot;
m.base = (yBase - y0) / fs;
m.inkB = (yBottom - yBase) / fs;
m.inkT = (yTop - yBase) / fs;
cache(key) = m;
end


function local_size(fig, ax, wh)
%LOCAL_SIZE  Clear the scratch axes, and grow the scratch figure and axes
%   to at least wh points. The axes sit at the figure's lower-left corner,
%   in points, with data units of one point, so that a figure that does
%   not shrink (as an invisible figure may not) changes no measure.
cla(ax);
wh = max(wh, ax.Position(3:4));
if any(wh > ax.Position(3:4))
    fig.Position(3:4) = wh;
    ax.Position = [0, 0, wh];
    ax.XLim = [0, wh(1)];
    ax.YLim = [0, wh(2)];
end
drawnow
end


function [rows, cols, Hpx, g] = local_ink(fig, res)
%LOCAL_INK  The rows and columns of a figure's dark pixels at res dpi.
drawnow
I = print(fig, '-RGBImage', sprintf('-r%d', res));
g = min(I, [], 3) < 140;
Hpx = size(g, 1);
rows = find(any(g, 2));
cols = find(any(g, 1));
end


function [ax, fig] = local_scratch()
%LOCAL_SCRATCH  An invisible figure and axes for measuring, kept for the
%   session (data units equal to points).
persistent F A
if isempty(F) || ~isgraphics(F)
    F = figure("Visible", "off", "Color", "w", "Units", "points", "Position", [0 0 240 160], ...
        "HandleVisibility", "off", "IntegerHandle", "off", "Name", "necRichText scratch");
    A = axes(F, "Units", "points", "Position", [0 0 240 160], "Visible", "off", ...
        "XLim", [0 240], "YLim", [0 160]);
end
ax = A;
fig = F;
end


function t = local_ifText(cond, a, b)
%LOCAL_IFTEXT  a where cond holds, else b.
if cond, t = a; else, t = b; end
end
