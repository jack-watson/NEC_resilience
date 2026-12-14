function D = rankShiftArrays(P, metric, k)
%RANKSHIFTARRAYS  Rev1's rank-shift arrays from the position table of topkDiagnostics.
%
%   D = RANKSHIFTARRAYS(P, metric) returns, for the metric labelled metric
%   in P.metric (e.g. "RWBC"), a K-by-2 cell laid out as Rev1's
%   dChg_arr_<short> (bosWashMain.m Section 7, from alluvTopk.m), one row
%   per system of P, in ascending P.systemIndex:
%     D{s,1}  C->I: r_C - r_I of every station, in connected order
%     D{s,2}  I->C: r_I - r_C of every station, in isolated order
%   where r_I and r_C are a station's ranks in the isolated and the
%   connected order. These are Rev1's arrays with full lists (tKallTF =
%   true; run A of tracker row 16).
%
%   D = RANKSHIFTARRAYS(P, metric, k) keeps, in each order, the stations in
%   the top k of either lens, as alluvTopk.m did for Rev1's top-k lists
%   (tKallTF = false, k = tK; run C): the first k entries are the shifts
%   of that order's top-k list (Supplementary Fig. 1 and Fig. 3a use only
%   these), and the rest those of the other lens's top-k stations outside
%   it, in the same order. k is a positive scalar; the default, Inf, keeps
%   every station.
%
%   P must hold every position (topkDiagnostics with PositionDepth "all");
%   a system listed at fewer positions is the error rankShiftArrays:depth,
%   and a metric that P does not hold the error rankShiftArrays:metric.
%   The shifts are column vectors of doubles, as in Rev1.
%
%   Example
%       [~, ~, P] = topkDiagnostics(scoresI, scoresC, MetricName="RWBC", ...
%                                   PositionDepth="all");
%       dChg_arr_rwbc = rankShiftArrays(P, "RWBC");
%
% See also TOPKDIAGNOSTICS, ALLUVTOPK, COMPARELENSES.

arguments
    P table
    metric (1,1) string
    k (1,1) double {mustBePositive} = Inf
end

% The metric's rows: one row of D per system, columns C->I (P's direction
% "C2I") and I->C ("I2C")
P = P(P.metric == metric, :);
if height(P) == 0
    error("rankShiftArrays:metric", "P holds no rows of metric ""%s"".", metric);
end
systems = unique(P.systemIndex);
dirs = ["C2I", "I2C"];
D = cell(numel(systems), 2);
for s = 1:numel(systems)
    Ps = P(P.systemIndex == systems(s), :);
    N = Ps.N(1);
    % Each direction in its listing lens's order, one entry per position
    for c = 1:2
        Q = sortrows(Ps(Ps.direction == dirs(c), :), "position");
        if height(Q) ~= N
            error("rankShiftArrays:depth", ...
                "System %d lists %d of its %d positions; call topkDiagnostics with PositionDepth=""all"".", ...
                systems(s), height(Q), N);
        end
        keep = Q.position <= k | Q.rankOther <= k;   % top k of either lens
        D{s, c} = Q.shift(keep);
    end
end
end
