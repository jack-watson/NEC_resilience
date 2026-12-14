function cmap = inspectionColormap(kind, n)
%INSPECTIONCOLORMAP  Colormaps of the inspection figures.
%
%   cmap = INSPECTIONCOLORMAP("sequential", n) is n steps of one hue (blue),
%   light to dark, for magnitudes; cmap = INSPECTIONCOLORMAP("diverging", n)
%   runs orange - neutral grey - blue, for signed values centred on zero
%   (negative orange, positive blue). Both follow the dataviz reference
%   ramps (one hue for magnitude; two opposite hues and a grey midpoint for
%   polarity): six blue anchors, or seven from dark orange through grey to
%   dark blue, evenly spaced and interpolated with pchip.
%   cmap = INSPECTIONCOLORMAP(kind) takes n = 256.
%
% INPUT
%   kind  "sequential" or "diverging"
%   n     number of colours, a positive integer (default 256)
%
% OUTPUT
%   cmap  n-by-3 RGB array with values in [0, 1], for colormap or the
%         Colormap property of a heatmap
%
%   Another kind, or an n that is not a positive integer, fails the
%   argument validation.
%
% See also INSPECTIONFIGURES, NECSTYLE.

arguments
    kind (1,1) string {mustBeMember(kind, ["sequential", "diverging"])}
    n (1,1) double {mustBeInteger, mustBePositive} = 256
end

% Anchor colours: six blues, light to dark
blue = [hex2rgb("#f3f8fe"); hex2rgb("#cde2fb"); hex2rgb("#86b6ef"); hex2rgb("#3987e5"); ...
    hex2rgb("#1c5cab"); hex2rgb("#0d366b")];
switch kind
    case "sequential"
        anchors = blue;
    case "diverging"
        % Dark to light orange, a neutral grey, light to dark blue
        anchors = [hex2rgb("#8a3a14"); hex2rgb("#d95926"); hex2rgb("#f2b08f"); hex2rgb("#efeeeb"); ...
            hex2rgb("#9ec5f4"); hex2rgb("#2a78d6"); hex2rgb("#104281")];
end
% The anchors evenly spaced on [0, 1], interpolated at n points and
% clipped to the valid range [0, 1]
x = linspace(0, 1, height(anchors));
cmap = interp1(x, anchors, linspace(0, 1, n), "pchip");
cmap = min(max(cmap, 0), 1);
end
