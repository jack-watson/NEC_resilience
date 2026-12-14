function Ds = pegStationMin(Dp, platforms)
%PEGSTATIONMIN  Station-level minimum of a platform-level matrix.
%
%   Ds = PEGSTATIONMIN(Dp, platforms) reduces a platform-by-platform matrix
%   Dp (e.g. Dp = distances(H) on a platform-expanded graph H from
%   buildPEG.m) to a station-by-station matrix by taking, for every pair of
%   stations, the minimum over all pairs of their platforms:
%
%       Ds(i,j) = min over p in platforms{i}, q in platforms{j} of Dp(p,q).
%
%   With Dp = distances(H) this is the station-to-station shortest-path
%   cost of the PEG (projection rule 1 of the Rev2 plan): a traveller may
%   start on any platform of the origin and end on any platform of the
%   destination.
%
% INPUTS
%   Dp         P-by-P numeric matrix indexed by the platforms (nodes) of the
%              graph it was computed on.
%   platforms  N-by-1 cell array; platforms{i} lists the row/column indices
%              of Dp that belong to station i (any orientation). An empty
%              entry marks a station with no platform left (e.g. removed in
%              a stress test).
%
% OUTPUT
%   Ds         N-by-N station-level matrix. Rows and columns of stations
%              with no platform are Inf (including their diagonal entry).
%
% NOTES
%   * Most stations have a single platform, so their rows and columns are
%     copied directly; only interchange stations need a minimum.
%   * The platform lists of a reduced graph Hx = subgraph(H, keep) can be
%     rebuilt from the station index that travels with the nodes:
%         plx = accumarray(Hx.Nodes.stationIdx, (1:numnodes(Hx))', ...
%                          [N 1], @(x) {x});
%
% See also BUILDPEG, PEGSTATIONDISTANCES.

Ns   = numel(platforms);                    % number of stations
nPl  = cellfun(@numel, platforms);          % platforms per station
one  = find(nPl == 1);                      % stations with a single platform
many = find(nPl > 1).';                     % interchanges (row vector for the loops)

% --- Step 1: reduce rows (origin platforms -> origin station) --------------
% Start from Inf so that stations without platforms stay unreachable.
Dr = inf(Ns, size(Dp, 2));
% Single-platform stations: their row is the row of their only platform
% (vertcat with zeros(0, 1) keeps the index a column when there are none).
Dr(one, :) = Dp(vertcat(zeros(0, 1), platforms{one}), :);
% Interchanges: best origin platform for every destination platform.
for i = many
    Dr(i, :) = min(Dp(platforms{i}, :), [], 1);
end

% --- Step 2: reduce columns (destination platforms -> destination station) -
Ds = inf(Ns, Ns);
Ds(:, one) = Dr(:, vertcat(zeros(0, 1), platforms{one}));
for j = many
    Ds(:, j) = min(Dr(:, platforms{j}), [], 2);
end
end
