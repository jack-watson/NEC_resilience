function [C, info] = pegBrandes(SG, W, tol)
%PEGBRANDES  Station-level (weighted) betweenness on a PEG state graph.
%
%   C = PEGBRANDES(SG, W, tol) returns, for every station v,
%
%       C(v) = sum over ordered station pairs (s,t), s ~= v ~= t, of
%              W(s,t) * sigma_st(v) / sigma_st,
%
%   where sigma_st is the number of shortest station paths from s to t on
%   the platform-expanded graph (each distinct station sequence counted
%   once, at its cheapest realization including transfer penalties) and
%   sigma_st(v) the number of those that pass through station v. SG comes
%   from pegStateGraph.m, in which every state path is one station path.
%
%   This is the accumulation of Brandes (2001) generalized to (i) several
%   states per station, of which only those at the station's minimum
%   distance end a shortest path, and (ii) pair weights W(s,t), as in
%   rwbc.m. With W = [] (unit weights) and tol = 0, C/2 equals MATLAB's
%   centrality(G,'betweenness','Cost',w) at tau = 0; with W = OD trips and
%   tol as in rwbc.m, C/sum(W) equals rwbc(G, W) at tau = 0.
%
%   [C, info] = PEGBRANDES(SG, W, tol) also returns diagnostics, and
%   C = PEGBRANDES(SG, W) takes tol = 0, as does tol = []. The station
%   metrics on the PEG (pegStationCentrality.m) call it twice: with W = []
%   and their BetweennessTol for betweenness (C/2), and with the trips and
%   rwbc.m's tolerance for RWBC (C/sum(W)).
%
%   Errors: pegBrandes:cost when a transition of SG costs 0 or less (path
%   counting needs positive costs); pegBrandes:W when W is not N-by-N.
%
% INPUTS
%   SG   state graph from pegStateGraph.m (all transition costs > 0).
%   W    N-by-N pair weights (OD trips; full or sparse), or [] for 1 on
%        every ordered pair of distinct stations. The diagonal is ignored,
%        and rows/columns of removed stations are ignored.
%   tol  tie tolerance on path costs. 0 = exact equality, as in MATLAB's
%        centrality (0.1+0.2 and 0.15+0.15 are NOT tied). rwbc.m uses
%        1e-12 * max(1, max edge cost) * max(1, N).
%
% OUTPUTS
%   C     N-by-1 accumulated dependencies (NaN for removed stations).
%         Unnormalized: divide by 2 for MATLAB's undirected betweenness, or
%         by the total of W for rwbc.m's passenger share.
%   info  struct: tol, nSources, nStates, nTransitions, maxSigma (largest
%         number of shortest station paths between one pair).
%
% METHOD (per source station s)
%   1. Distances from s's start state to every state: one row of
%      distances(SG.graph, starts) (MATLAB's compiled Dijkstra).
%   2. Tight transitions u -> w: dist(u) + cost == dist(w) (within tol).
%      They form an acyclic graph T ordered by distance, since every
%      transition costs at least 1 (Rev1 edge costs lie in [1, 2]).
%   3. Path counts: sigma = (I - T') \ e_start, a forward substitution in
%      distance order (sigma(w) = sum of sigma(u) over tight u -> w).
%   4. Each station t ~= s ends its shortest paths in its minimal states
%      (dist within tol of the station minimum d_st); sigma_st is the sum
%      of their sigma. A minimal state y gets the per-path weight
%      rho(y) = W(s,t) / sigma_st.
%   5. Dependencies: gamma = (I - T) \ rho (back substitution), i.e.
%      gamma(u) = rho(u) + sum of gamma(w) over tight u -> w, and
%      delta(u) = sigma(u) * sum of gamma(w) over tight u -> w. delta(u) is
%      the weighted share of shortest s-paths that pass through state u
%      and end beyond it; the station credit is the sum of delta over its
%      states, excluding s itself. This is the same recursion as
%      brandes_source_weighted in rwbc.m, with coeff = gamma.
%   A shortest station path never revisits a station (all costs > 0), so a
%   station is credited at most once per path.
%
% See also PEGSTATEGRAPH, PEGSTATIONCENTRALITY, RWBC, CENTRALITY.

% =========================================================================
% 0. CHECKS AND SETUP
% =========================================================================
if nargin < 3 || isempty(tol)
    tol = 0;
end
if any(SG.cost <= 0)
    error("pegBrandes:cost", ...
        "Path counting needs positive transition costs (zero-cost connectors?).");
end
N       = SG.N;
nS      = SG.nStates;
alive   = SG.alive;
srcIx   = find(alive);                   % source stations (all present ones)
stSt    = SG.station;                    % station of every state
src     = SG.src;                        % transitions u -> w ...
dst     = SG.dst;
cost    = SG.cost;                       % ... and their costs
unitW   = isempty(W);
if ~unitW
    if ~isequal(size(W), [N, N])
        error("pegBrandes:W", "W must be N-by-N (N = %d stations).", N);
    end
    W = full(double(W));
end

% Distances from every source's start state to every state (one call).
Dall = distances(SG.graph, SG.start(srcIx));   % numel(srcIx)-by-nS

% Station credit, and the largest path count of any pair.
C        = zeros(N, 1);
maxSigma = 0;

% =========================================================================
% 1. ONE BRANDES PASS PER SOURCE STATION
% =========================================================================
for r = 1:numel(srcIx)
    s = srcIx(r);
    d = Dall(r, :).';                    % distance of every state from s

    % --- Reachable states in order of distance (start state first) --------
    reach = isfinite(d);
    [~, ord] = sort(d);
    ord = ord(reach(ord));               % reachable states, nondecreasing distance
    m   = numel(ord);
    if m <= 1
        continue                         % a station without edges (the Rev1
    end                                  % graph's Auto Train): no paths from s
    rank = zeros(nS, 1);
    rank(ord) = 1:m;                     % position of each state in that order

    % --- Tight transitions among reachable states --------------------------
    ok = reach(src) & reach(dst);
    ok(ok) = abs(d(src(ok)) + cost(ok) - d(dst(ok))) <= tol;
    % T(a,b) = 1 for a tight transition from the a-th to the b-th state in
    % distance order: strictly upper triangular, since every transition
    % costs more than tol (at least 1, a G edge, in Rev1 units).
    T = sparse(rank(src(ok)), rank(dst(ok)), 1, m, m);
    I = speye(m);

    % --- Shortest-path counts (forward substitution) -----------------------
    e1 = zeros(m, 1);
    e1(1) = 1;                           % the start state comes first (distance 0)
    sigma = (I - T.') \ e1;              % lower-triangular solve
    maxSigma = max(maxSigma, max(sigma));

    % --- Minimal states of each target station -----------------------------
    sOrd = stSt(ord);                    % station of each ordered state
    dOrd = d(ord);
    dMin = accumarray(sOrd, dOrd, [N, 1], @min, Inf);   % station distance d_st
    isMin = dOrd <= dMin(sOrd) + tol;    % states that end a shortest path
    sigSt = accumarray(sOrd(isMin), sigma(isMin), [N, 1]);   % sigma_st

    % --- Per-path target weights rho = W(s,t) / sigma_st --------------------
    rho = zeros(m, 1);
    tgt = isMin & sOrd ~= s;             % targets exclude the source station
    if unitW
        wt = ones(nnz(tgt), 1);
    else
        wt = W(s, sOrd(tgt)).';
    end
    rho(tgt) = wt ./ sigSt(sOrd(tgt));

    % --- Dependencies (back substitution) ----------------------------------
    gamma = (I - T) \ rho;               % upper-triangular solve
    delta = sigma .* (T * gamma);        % dependency of each ordered state

    % --- Station credit, excluding the source station ----------------------
    via = sOrd ~= s;
    C = C + accumarray(reshape(sOrd(via), [], 1), reshape(full(delta(via)), [], 1), [N, 1]);
end

C(~alive) = NaN;                         % removed stations carry no value

% Diagnostics
info = struct("tol", tol, "nSources", numel(srcIx), "nStates", nS, ...
    "nTransitions", numel(src), "maxSigma", maxSigma);
end
