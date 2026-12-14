function h = alluvialflow(data, left_labels, right_labels, left_ranks, right_ranks, opts)
%ALLUVIALFLOW  Alluvial flow diagram between two ranked sets of categories.
%
%   h = ALLUVIALFLOW(data, left_labels, right_labels, left_ranks,
%   right_ranks) clears the current figure and draws the flows data(r, c)
%   from left category r to right category c. Each category is a black bar,
%   on the left (x = 0) or on the right (x = 1), as tall as its total flow,
%   in order from the top, with gaps that add up to 10% of the total flow
%   on each side. Each flow is a band from its left to its right bar,
%   coloured by its left category, at face opacity 0.4. Each bar is marked
%   "#r" with its rank (left_ranks, right_ranks) and, with
%   opts.textLabels, labelled at an angle of 30 degrees. All text uses the
%   LaTeX interpreter; the axes are hidden, with y running down (axis ij),
%   and hold is left on.
%
%   h = ALLUVIALFLOW(..., opts) sets, in the struct opts:
%     textLabels    true to label the bars; required in opts (true when
%                   opts is not given)
%     rankFontSize  font size of the ranks (default 10)
%     patchColors   m-by-3 RGB colours of the bands: left category r takes
%                   row mod(r, m) + 1 (default: 12 colours)
%     pltTitle      title (default: none)
%
%   alluvTopk.m draws with it the alluvial diagrams of the top-10 lists of
%   Rev1 (bosWashMain.m Section 7; diagnosticFigures.m), with
%   textLabels = false.
%
% INPUT
%   data          L-by-R nonnegative flows, L = numel(left_labels) and
%                 R = numel(right_labels), each at least 2 (the gaps are
%                 shares of the total over L-1 and R-1)
%   left_labels   L labels: cell array of character vectors or string array
%   right_labels  R labels
%   left_ranks    L numbers, shown as "#r" beside the left bars
%   right_ranks   R numbers, shown beside the right bars
%
% OUTPUT
%   h  the figure drawn into (gcf)
%
% See also ALLUVTOPK, DIAGNOSTICFIGURES.

% Copyright 2018 The MathWorks, Inc. 
% Published on FileExchange by Alexander Carmeli (MathWorks Staff)
% 12 April 2018, Version 1.0.0.0
%
% FileExchange "Cite As" copypaste:
% "Alexander Carmeli (2025). Alluvial flow diagram 
% (https://www.mathworks.com/matlabcentral/fileexchange/66746-alluvial-flow-diagram), 
% MATLAB Central File Exchange. Retrieved November 10, 2025."
%
% MODIFIED by Jack R. Watson
% Changed how colors are specified to allow for fine-tuned behavior
%
% Licence: the BSD-style licence of The MathWorks in alluvialflow_LICENSE.txt
% (this folder).

% Draw into the current figure, cleared
h = gcf;
clf

% Parse opts struct: textLabels true without opts, rankFontSize 10 unless set
if nargin < 6 || ~isstruct(opts)
    opts = struct;
    opts.textLabels = true;
end

if ~isfield(opts, "rankFontSize")
    opts.rankFontSize = 10;
end

% Find axis dimensions and set them: the total flow plus gaps of 10% of it
% on each side
data_sum = sum(data(:));
total_gap = 0.10 * data_sum;
left_gap_size = total_gap / (size(data, 1)-1);
right_gap_size = total_gap / (size(data, 2)-1);
y_height = data_sum + total_gap;
x_left = 0;
x_right = 1;
axis([x_left, x_right, 0, y_height]) % Set limits
axis ij % origin is top left
axis off

% White background; hold stays on for everything that follows
hold on; patch([0 0 1 1], [0 y_height y_height 0], 'w');

left_category_sizes = sum(data, 2)'; % Plot left categories - one per row

% These are the top points for each left category, with gaps added.
left_category_points = [0 cumsum(left_category_sizes)] + ...
    (0:numel(left_category_sizes)) .* left_gap_size;
left_category_points(end) = [];

% plot left category bars
plot(zeros(2, numel(left_category_points)), [left_category_points; (left_category_points + left_category_sizes)], 'k', 'LineWidth', 4);

% Plot right categories - one per column
right_category_sizes = sum(data, 1);
% These are the top points for each right category, with gaps added.
right_category_points = [0 cumsum(right_category_sizes)] + ...
    (0:numel(right_category_sizes)) .* right_gap_size;
right_category_points(end) = [];

% plot right category bars
plot(ones(2, numel(right_category_points)), [right_category_points; (right_category_points + right_category_sizes)], 'k', 'LineWidth',4);

% Color selection: opts.patchColors, else this palette of 12 colours
if ~isfield(opts, "patchColors")
    patch_colors = [ .5 .5 .5;
        1  0  0;
        0.3686    0.5137    0.9686;
        0  1  0;
        0  0  1;
        1.0000    0.5922         0;
        0.4000    0.9765    0.4157;
        0 .5 .5;
        .5  0 .5;
        0.9490    0.4118    0.3569;
        0.4000    0.9765    0.8902;
        0.9765    0.7059    0.4000];
else
    patch_colors = opts.patchColors;
end

num_colors = size(patch_colors, 1);
right_columns_so_far = right_category_points(1:end); % Start at the beginning of each right category and stack as we go.
patches_per_left_category = size(data, 2);
for k_left = 1:size(data, 1) % for each row
    % The bands of left category k_left take row mod(k_left, m) + 1
    color = patch_colors(mod(k_left,num_colors)+1, :);

    % Calculate the coordinates for all the patches split by the
    % current left category
    
    % Split the left category
    left_patch_points = [0 cumsum(data(k_left, :))] + left_category_points(k_left);
    patch_top_lefts = left_patch_points(1:end-1);
    patch_bottom_lefts = left_patch_points(2:end);

    % Compute and stack up slice of each right category
    patch_top_rights = right_columns_so_far;
    patch_bottom_rights = patch_top_rights + data(k_left, :);
    right_columns_so_far = patch_bottom_rights;

    % Plot the patches
    
    % X coordinates of patch corners
    [bottom_curves_x, bottom_curves_y] = get_curves(0.1, patch_bottom_lefts, 0.9, patch_bottom_rights);
    [top_curves_x,    top_curves_y]    = get_curves(0.9, patch_top_rights,   0.1, patch_top_lefts);
    X = [ ...
        repmat([0; 0], 1, patches_per_left_category); % Top left, bottom left
        bottom_curves_x;
        repmat([1; 1], 1, patches_per_left_category); % Bottom right, top right
        top_curves_x
        ];

    % Y coordinates of patch corners
    Y = [ ...
        patch_top_lefts;
        patch_bottom_lefts;
        bottom_curves_y;
        patch_bottom_rights;
        patch_top_rights;
        top_curves_y
        ];

    patch('XData', X, 'YData', Y, 'FaceColor', color, 'FaceAlpha', .4, 'EdgeColor', 'none');
end % for each row


if opts.textLabels % Place text labels if specified (true without opts)
    text(zeros(1, size(data, 1)) - 0.03, ... % Place left labels
        left_category_points + left_category_sizes./2, ...
        left_labels, 'FontSize', 10, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'Rotation', 30,...
        Interpreter="latex");

    text(ones(1, size(data, 2)) + 0.03, ...  % Place right labels
        right_category_points + right_category_sizes./2 - 0.15, ...
        right_labels, 'FontSize', 10, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'Rotation',30,...
        Interpreter="latex");
end

text(zeros(1, size(data, 1)) + 0.043, ... % place rankings
    left_category_points + left_category_sizes./2 + 0.15, ...
    "$\#" + string(left_ranks) + "$", 'FontSize', opts.rankFontSize, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'Rotation', 0,...
    Interpreter="latex");

text(ones(1, size(data, 2)) - 0.043, ...
    right_category_points + right_category_sizes./2 - 0.15, ...
    "$\#" + string(right_ranks) + "$", 'FontSize', opts.rankFontSize, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'Rotation',0,...
    Interpreter="latex");

% Title, if opts.pltTitle is set
if nargin >= 6 && isstruct(opts) && isfield(opts, "pltTitle") && ~isempty(opts.pltTitle)
    title(opts.pltTitle);
end

end % alluvialflow

function [x, y] = get_curves(x1, y1, x2, y2)
    %GET_CURVES  Half-cosine curves from the points (x1, y1) to (x2, y2).
    % x1, x2: scalar x coordinates of line start, end
    % y1, y2: vectors of y coordinates of line start/ends
    % x, y: 15-by-numel(y1) coordinates, one curve per column
    Npoints = 15;
    t = linspace(0, pi, Npoints);
    c = (1-cos(t))./2; % Normalized curve
    
    Ncurves = numel(y1);
    % Starting R2016b, the following line could be written simply as:
    %   y = y1 + (y2 - y1) .* c';
    y = repmat(y1, Npoints, 1) + repmat(y2 - y1, Npoints,1) .* repmat(c', 1, Ncurves);
    x = repmat(linspace(x1, x2, Npoints)', 1, Ncurves);
end  % get_curves