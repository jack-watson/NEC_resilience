function v = stressTestPEG(L, order, states, funs, needs, data)
%STRESSTESTPEG  Corridor performance of one removal order on the platform-expanded graph.
%
%   v = STRESSTESTPEG(L, order, states, funs, needs) is the PEG engine of
%   the stress tests (tracker rows 24-25). runStressTests.m calls it for
%   every distinct removal order of a layer when the run's representation
%   is the platform-expanded graph (cfg.representation = "PEG", D30); the
%   layer's own scope S{k} is evaluated there as on G.
%
%   L is the layer's context (pegStressLayers.m), which fixes the removal
%   mode: whole-station ("station") or layer-only ("layer"). order lists the
%   n stations of S{k} in removal order (indices into S{k}), and states is a
%   1-by-(2n+1) logical of the states to evaluate, numbered as in
%   seqFailRecovNEC.m: state t+1 after the first t removals, state n+1+r
%   after the first r restorations (the stations order(r+1:n) still out).
%   At each requested state the platforms of the stations still out
%   (L.fail) are masked from the PEG, and each performance function funs{f}
%   (performanceMeasures(names, "PEG")) is evaluated on what remains. v has
%   one row per value the functions return (needs.width: 1 for efficiency
%   and gcc, 4 for accessibility, in the order of funs) and 2n+1 columns,
%   NaN at the states not requested; the stress tests divide each curve by
%   its intact value.
%
%   v = STRESSTESTPEG(L, order, states, funs, needs, data) also hands the
%   functions the trips that accessibility weighs (needs.trips; tracker row
%   28): data.T, the run's N0-by-N0 corridor trips, and data.own, the
%   N0-by-1 stations of layer L.layer, as pms.T and pms.own.
%
%   A state is the subgraph of L.H on the platforms still present. From it
%   the engine computes what needs asks for (performanceMeasures.m) and
%   hands it to every function in the struct pms:
%     D         Na-by-Na station distances d_ij(tau) between the Na stations
%               still present, in station order: the minimum over their
%               platforms of the PEG distances, as pegStationDistances.m
%               gives them (needs.distances)
%     comp      Na-by-1 connected component of each station still present;
%               all its platforms lie in one, joined by its transfer edges
%               (needs.components)
%     stations  Na-by-1 stations present (nodes of G)
%     numNodes  N0, the stations of the intact network
%     T, own    data.T and data.own (needs.trips)
%   Station distances are minima of platform distances, so they do not
%   depend on how the minima are taken. Under whole-station removal at
%   tau = 0 they equal the distances of the station graph G after the same
%   removals bit for bit (MATLAB's Dijkstra gives each node the minimum
%   over its neighbours of the neighbour's distance plus the edge cost,
%   and at tau = 0 a station's platforms share one distance), and the
%   measures of performanceMeasures.m follow networkEfficiency.m's
%   arithmetic, so the PEG engine then gives the curves of the G engine.
%
% INPUT
%   L       one layer's context, an element of
%           pegStressLayers(rep, net, removal)
%   order   n-by-1 removal order, indices into the stations of S{k}
%   states  1-by-(2n+1) logical, the states to evaluate
%   funs    1-by-F cell of performance functions @(~, pms) (performanceMeasures)
%   needs   struct with logical fields distances, components and trips, and
%           width, the values of each function (performanceMeasures);
%           without trips no trips are handed over, and without width
%           every function returns one value
%   data    struct with fields T and own, when needs.trips
%
% OUTPUT
%   v       sum(width)-by-(2n+1) performance at the requested states, NaN
%           elsewhere
%
% ERRORS  stressTestPEG:states (states without 2n+1 entries),
%   stressTestPEG:trips (needs.trips without data.T and data.own) and
%   stressTestPEG:representative (a platform present without its station's
%   representative, which pegStressLayers.m rules out).
%
% See also PEGSTRESSLAYERS, RUNSTRESSTESTS, PERFORMANCEMEASURES,
%          PEGSTATIONDISTANCES.

% The states: 2n+1 of them for the n stations of the order
n = numel(order);
if numel(states) ~= 2 * n + 1
    error("stressTestPEG:states", "states must have 2n+1 = %d entries, not %d.", ...
        2 * n + 1, numel(states));
end
% Rows of each function's values in v (needs.width; one each without it)
nF = numel(funs);
width = ones(1, nF);
if isfield(needs, "width")
    width = needs.width;
end
last = cumsum(width);
rows = arrayfun(@(f) last(f) - width(f) + 1:last(f), 1:nF, "UniformOutput", false);
% Accessibility needs the corridor trips and the layer's stations
trips = isfield(needs, "trips") && needs.trips;
if trips && (nargin < 6 || ~all(isfield(data, ["T", "own"])))
    error("stressTestPEG:trips", "Accessibility needs the corridor trips and the layer's stations (data.T, data.own).");
end
v = nan(last(end), 2 * n + 1);
P = numnodes(L.H);
% Each requested state: the platforms of the stations still out are masked
for s = find(states(:).')
    if s <= n + 1
        gone = order(1:s - 1);          % t = s-1 stations removed
    else
        gone = order(s - n:n);          % r = s-n-1 restored; order(r+1:n) still out
    end
    % Platforms present: all but those of the stations still out (none at
    % the intact state, where zeros(0, 1) keeps the index a column)
    keep = true(P, 1);
    keep(vertcat(zeros(0, 1), L.fail{gone})) = false;
    pms = local_state(L, keep, needs);
    if trips
        pms.T = data.T;
        pms.own = data.own;
    end
    for f = 1:nF
        v(rows{f}, s) = funs{f}([], pms);
    end
end
end


function pms = local_state(L, keep, needs)
%LOCAL_STATE  Station distances and components of the PEG state whose
%   present platforms are keep (P-by-1 logical). pms holds D, comp,
%   stations and numNodes (see above); D and comp stay empty when needs
%   does not ask for them, and with no platform present every field but
%   numNodes is empty.
idx = find(keep);                       % platforms present, in the order of L.H
alive = keep(L.rep);                    % stations present (L.rep present)
pms = struct("D", zeros(0), "comp", zeros(0, 1), "stations", find(alive), ...
    "numNodes", L.N0);
if isempty(idx)
    return
end
Hs = subgraph(L.H, idx);
pos = zeros(numel(keep), 1);
pos(idx) = 1:numel(idx);                % platform -> node of Hs
repPos = pos(L.rep(alive));             % node of Hs of each present station's representative
ex = keep(L.extra);                     % extra platforms present
% An extra platform is present only with its station's representative
% (pegStressLayers.m)
if any(ex) && ~all(alive(L.extraStation(ex)))
    error("stressTestPEG:representative", ...
        "A platform is present without its station's representative (layer %d).", L.layer);
end

% Station distances (efficiency, accessibility): between the
% representatives, then the minimum over the interchanges' other platforms
if needs.distances
    Dp = distances(Hs);                 % platform distances (Dijkstra; zero-cost transfers allowed)
    D = Dp(repPos, repPos);             % between the representatives
    if any(ex)
        % The other platforms of the interchanges still present: the minimum
        % over every pair of platforms, d_ij = min over p of i, q of j of
        % Dp(p, q), taken a round at a time (no station twice in a round).
        sPos = cumsum(alive);           % station -> position among those present
        e = pos(L.extra(ex));
        a = sPos(L.extraStation(ex));
        rd = L.extraRound(ex);
        rounds = unique(rd).';
        for r = rounds
            m = rd == r;
            D(:, a(m)) = min(D(:, a(m)), Dp(repPos, e(m)));      % to the extra platforms
            D(a(m), :) = min(D(a(m), :), Dp(e(m), repPos));      % from them
        end
        for r1 = rounds
            m1 = rd == r1;
            for r2 = rounds
                m2 = rd == r2;
                D(a(m1), a(m2)) = min(D(a(m1), a(m2)), Dp(e(m1), e(m2)));   % between them
            end
        end
    end
    pms.D = D;
end
% Components (gcc): each present station's is its representative's
if needs.components
    bins = conncomp(Hs);
    pms.comp = bins(repPos).';
end
end
