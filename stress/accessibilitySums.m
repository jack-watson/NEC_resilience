function v = accessibilitySums(D, present, T, own)
%ACCESSIBILITYSUMS  Demand-weighted accessibility of one stress-test state, by user group.
%
%   v = ACCESSIBILITYSUMS(D, present, T, own) is the arithmetic of the
%   "accessibility" measure of performanceMeasures.m (comment 6;
%   tracker row 28), shared by the state engine on G and S{k} and by the PEG
%   engine (stressTestPEG.m), so that the same distances give the same
%   values in both. For the n stations still present,
%       A = sum over ordered pairs i ~= j of T_ij * e_ij,   e_ij = 1/d_ij,
%   with e_ij = 0 for unreachable pairs, and v = [A; A_own; A_cross; A_other]:
%     A_own    pairs with both stations in the layer under test (own trips,
%              W_k, P_k in the Rev2 plan; Jenelius et al.'s exposure of system k)
%     A_cross  pairs with exactly one station in the layer (X_k)
%     A_other  pairs with neither (Y_k, O_k in the plan)
%   An interchange counts as a station of every layer that serves it, as in
%   S{k}. The three parts add up to A up to rounding (A is summed on its
%   own, so the identity is a check of the arithmetic, not a definition).
%
% INPUT
%   D        n-by-n distances between the stations still present, in the
%            order of present: d_ij(tau) on the PEG (stressTestPEG.m), or
%            distances(Gs) of the state graph on G or S{k}
%   present  n-by-1 indices of those stations in the rows and columns of T,
%            increasing (the order of the intact graph)
%   T        N-by-N trips of the scope, T(i,j) from i to j, zero diagonal:
%            the run's corridor trips R.od.corridor.T, or layer k's own
%            trips R.od.layer(k).T on S{k}
%   own      N-by-1 logical, the stations of the layer under test (corridor
%            scope), or empty (a layer subgraph: every trip is the layer's
%            own, and A_own, A_cross and A_other are NaN)
%
% OUTPUT
%   v        4-by-1 double, [A; A_own; A_cross; A_other], in trips times
%            inverse network cost (rescaled hops). Fewer than two stations: 0
%            (and 0 parts for the corridor).
%
% NOTES
%   * T_ij/d_ij is one division; the diagonal (0/0) is set to 0. Distinct
%     stations are never at zero distance on the NEC graphs: every edge
%     between two stations costs at least 1 (rescale(segment_km, 1, 2)).
%     gravityOD.m gives a pair at zero distance no trips, so its entry
%     would be 0/0. An unreachable pair gives T_ij/Inf = 0, so no other
%     entry needs a guard.
%   * The parts are two products of the trip-weighted inverse distances
%     with the layer's membership, C = W*[m, 1-m]: A_own = m'*C(:,1),
%     A_cross = m'*C(:,2) + (1-m)'*C(:,1), A_other = (1-m)'*C(:,2).
%   * Cost on the NEC (1,641 stations): about 6.5 ms a state on 12 threads,
%     half of it in gathering T(present, present).
%
% See also PERFORMANCEMEASURES, STRESSTESTPEG, RUNSTRESSTESTS,
%          ACCESSIBILITYDECOMPOSITION.

% Fewer than two stations present: no pairs
n = numel(present);
corridor = ~isempty(own);
if n < 2
    if corridor
        v = zeros(4, 1);
    else
        v = [0; NaN; NaN; NaN];
    end
    return
end
present = present(:);
W = T(present, present) ./ D;          % T_ij * e_ij; unreachable pairs: T_ij/Inf = 0
W(1:n + 1:end) = 0;                    % no self-pairs (0/0)
A = sum(W, "all");
% A layer subgraph: every trip is the layer's own
if ~corridor
    v = [A; NaN; NaN; NaN];
    return
end
% The corridor: the parts by the layer's membership m of the present stations
m = double(own(present));
C = W * [m, 1 - m];                    % to the layer's stations, to the others
v = [A; m.' * C(:, 1); m.' * C(:, 2) + (1 - m).' * C(:, 1); (1 - m).' * C(:, 2)];
end
