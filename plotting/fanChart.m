function [lh, ph, col] = fanChart(xvals, paths, centerType, prctiles, varargin)
%FANCHART  Fan chart: percentile bands of a set of paths around their centre.
%
%   [lh, ph] = FANCHART(xvals, paths) draws, at each x value, the
%   percentiles 5, 10, ..., 95 of the paths (the columns of paths) as
%   shaded bands between symmetric pairs of percentiles (5-95, 10-90, ...,
%   45-55), and their median as a black line of width 2. A fan chart shows
%   how a distribution of paths, such as the paths of a Monte Carlo
%   simulation of a time series, spreads along x.
%
%   [lh, ph] = FANCHART(xvals, paths, centerType, prctiles) draws the
%   centre line centerType, 'median' (default) or 'mean', and the bands of
%   the percentiles prctiles (default 5:5:95): with p percentiles there are
%   floor(p/2) bands, band i from prctiles(i) to prctiles(end-i+1). An
%   empty centerType or prctiles takes the default.
%
%   [lh, ph, col] = FANCHART(..., 'param', value) sets
%     'parent'    axes to draw in (default gca, evaluated on every call)
%     'alpha'     face opacity of the bands (default 1, opaque)
%     'colormap'  colours of the bands: the name (character vector) of a
%                 colormap function, a handle to one, or a cell array
%                 {name, arg1, ...} whose other elements are passed before
%                 the number of colours, as in {'shadesOfColor', [0 .8 0]}.
%                 The colormaps of this file are boeRedMap (the default),
%                 shadesOfRed and shadesOfColor.
%   and returns the colours of the bands, col.
%
%   Fig. 4a (figure4a.m) draws with it the percentile envelopes, over the
%   layers of each scale, of the differences between the connected-order
%   and the isolated-order RWBC curves: urban with boeRedMap, regional with
%   shadesOfColor and 'alpha' 0.2, both around the mean; col sets the
%   colours of its colour bars.
%
% INPUT
%   xvals       vector of the nSteps x values; required (the original's
%               default for an empty xvals, 1:size(paths,1), is not in the
%               code)
%   paths       nSteps-by-nTrials matrix, one path per column
%   centerType  name of a function called as f(paths, 2): 'median' or 'mean'
%   prctiles    vector of percentiles in [0, 100], ascending
%
% OUTPUT
%   lh   line of the centre (line handle)
%   ph   floor(p/2)-by-1 patches of the bands, innermost first (drawn from
%        the outermost in, each over the last)
%   col  floor(p/2)-by-3 RGB colours of the bands, outermost first, so ph(j)
%        has the colour col(end-j+1,:)
%
% See also FIGURE4A, PRCTILE.

% Copyright 2014 The MathWorks, Inc.
% Published on FileExchange by Ameya Deoras
% 1 September 2016, Version 1.1.0.1
%
% FileExchange "Cite As" copypaste:
% "Ameya Deoras (2025). Fanchart - Visualize percentiles of time series data 
% (https://www.mathworks.com/matlabcentral/fileexchange/48006-fanchart-visualize-percentiles-of-time-series-data), 
% MATLAB Central File Exchange. Retrieved November 10, 2025."
%
% MODIFIED by Jack R. Watson
% Changed how colors are specified to allow for fine-tuned behavior
%
% Licence: the BSD-style licence of The MathWorks in fanChart_LICENSE.txt
% (this folder).

% Parse inputs: the defaults, then the parameter-value pairs. addParamValue
% (deprecated) is kept as in the original; the NVREPL suppression on its
% first call covers the whole file.
if nargin < 3 || isempty(centerType)
    centerType = 'median';
end
if nargin < 4 || isempty(prctiles)
    prctiles = 5:5:95;
end
ip = inputParser;
addParamValue(ip, 'parent', gca, @(x)ishandle(x)&&strcmp(get(x,'type'),'axes')); %#ok<*NVREPL>
addParamValue(ip, 'alpha', 1, @(x)isscalar(x)&&isnumeric(x));
addParamValue(ip, 'colormap', @boeRedMap, @(x)isa(x,'function_handle')||ischar(x)||iscell(x)&&ischar(x{1}));
parse(ip, varargin{:});
results = ip.Results;
parent = results.parent;
alpha = results.alpha;
cmapFun = results.colormap;
% Calculate fan chart bands: the percentiles of the paths at each step
% (nSteps-by-p)
bands = prctile(paths, prctiles, 2);
% Calculate centerline: mean or median of the paths at each step
centerline = feval(lower(centerType), paths, 2);
% Xvalues for bands: along x, then back, for the outline of each band
xplot = xvals([1:end end:-1:1]);
% Create colormap: one colour per band
ncolors = floor(length(prctiles)/2);
if iscell(cmapFun)
    col = feval(cmapFun{1}, cmapFun{2:end}, ncolors);
else
    col = feval(cmapFun, ncolors);
end
% Create plot: the bands from the outermost in, then the centre line on top.
% The zeros branch serves MATLAB before 8.4 (R2014b) only.
if verLessThan('matlab', '8.4')
    ph = zeros(ncolors,1);
else
    ph = gobjects(ncolors,1);
end
for i = 1:ncolors
    ph(i) = patch(xplot, [bands(:,0+i);  flipud(bands(:,end-i+1))]', col(i,:) ,'EdgeColor', col(i,:), 'Parent', parent, 'FaceAlpha', alpha, 'EdgeAlpha', 0);
end
lh = line(xvals, centerline, 'LineWidth', 2, 'Color', 'k', 'Parent', parent);
% Band handles innermost first
ph = flipud(ph);

function map = boeRedMap(ncolors)
%BOEREDMAP  Nine shades of red, light to dark: the default band colours.
%   map = BOEREDMAP returns the 9-by-3 map (RGB values divided by 256);
%   map = BOEREDMAP(ncolors) interpolates it at 1:ncolors, which returns
%   its first ncolors rows (rows beyond the ninth are NaN).
colors = [254 230 222
    252 211 196
    250 190 171
    248 170 148
    246 151 127
    244 132 108
    243 113 92
    241 91 75
    237 27 46];
map = colors/256;
if nargin > 0
    map = interp1(1:size(map,1), map, 1:ncolors);
end

function map = shadesOfRed(ncolors)
%SHADESOFRED  ncolors shades of red, light to saturated.
%   map is ncolors-by-3: red 1, green and blue from 0.88 down to 0.11.
shades = log(linspace(exp(.88),exp(.11),ncolors));
map = repmat(shades(:),1,3);
map(:,1) = 1;

function map = shadesOfColor(color, ncolors)
%SHADESOFCOLOR  ncolors shades of one colour, light to saturated.
%   map is ncolors-by-3 RGB with the hue and value of the RGB colour color
%   and saturations from 0.11 up to 0.88.
HSV = rgb2hsv(color);
shades = log(linspace(exp(.11),exp(.88),ncolors));
colors = zeros(ncolors, 3);
colors(:,1) = HSV(1);
colors(:,2) = shades;
colors(:,3) = HSV(3);
map = hsv2rgb(colors);