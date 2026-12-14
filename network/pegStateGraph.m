function SG = pegStateGraph(H, peg)
%PEGSTATEGRAPH  Station-path state graph of a PEG, used to count shortest paths.
%
%   SG = PEGSTATEGRAPH(H, peg) turns the platform-expanded graph H
%   (buildPEG.m), possibly with platforms removed, into a directed "state
%   graph" in which every path corresponds to exactly ONE sequence of
%   stations, and costs that sequence at its cheapest realization:
%
%       cost(station path P) = sum of G costs of its edges
%                              + tau * (minimum number of transfers needed
%                                       to ride P with the systems that
%                                       serve each of its edges)
%                              (+ connector costs as priced by buildPEG)
%
%   Betweenness and RWBC are then counted on SG (pegBrandes.m), so that a
%   station sequence served by two parallel systems (e.g. PATH and the NYC
%   Subway on Sixth Avenue), or one whose transfer can be made at either of
%   two stations, still counts as ONE shortest path, as it does on G. This
%   is the "station sequences" counting rule chosen for Rev2 (24 Oct 2026).
%
% -------------------------------------------------------------------------
% STATES
% -------------------------------------------------------------------------
%   A state is a pair (station i, F), where F is a nonempty subset of the
%   systems that still have a platform at i. F is the set of systems the
%   traveller can continue on WITHOUT paying a transfer, given how they
%   reached i at the lowest cost. With a scalar tau, every other system at
%   i is reachable for exactly tau more (one transfer edge), so the pair
%   (i, F) plus the cost so far describes the cheapest way to continue.
%   Stations served by one system have a single state; an interchange with
%   m systems has at most 2^m - 1 states (m <= 4 in the NEC).
%
%   Start: a trip from station s starts in (s, all systems at s), cost 0,
%   since it may board any of them.
%
% -------------------------------------------------------------------------
% TRANSITIONS (one per state and per station edge leaving its station)
% -------------------------------------------------------------------------
%   intra edge {i,j}, run by the systems in L (those with intra copies of
%   the G edge whose platforms still exist at both ends), G cost c:
%       F & L nonempty -> (j, F & L), cost c          (stay on board)
%       F & L empty    -> (j, L),     cost c + tau    (transfer at i)
%   connector edge {i,j} (a walk between separate station nodes), PEG cost
%   c_conn (G cost + tau under buildPEG's default ConnectorMode "addTau"):
%       any F -> (j, all systems at j), cost c_conn
%
%   By induction on the length of a station path, the cost of its unique
%   state path equals its cheapest realization on H, and the minimum over
%   the states of a station equals the PEG station distance
%   (pegStationDistances.m). With the connector costs of ConnectorMode
%   "addTau" or "keep", every transition at tau = 0 costs exactly the G
%   cost of its edge, so the shortest station sequences, their number and
%   their costs are those of G, and betweenness reproduces Rev1; and since
%   every transition rides a G edge (cost >= 1 in Rev1 units), SG has no
%   zero-cost edges even at tau = 0, unlike H. Connectors of "tauOnly" cost
%   tau alone, 0 at tau = 0, which pegBrandes.m refuses.
%
% -------------------------------------------------------------------------
% INPUTS
% -------------------------------------------------------------------------
%   H    PEG graph from buildPEG.m, or a subgraph of it. Uses node variables
%        stationIdx and layer, and edge variables edgeType and Weight.
%   peg  Struct from buildPEG.m for the intact network. Uses
%        numel(peg.platforms) (stations), height(peg.layers) (systems) and
%        peg.tau, which must be a SCALAR: the free-set states above rely on
%        every transfer costing the same.
%
% -------------------------------------------------------------------------
% OUTPUT  SG (struct)
% -------------------------------------------------------------------------
%   graph     digraph of the states (for distances())
%   src, dst  transition end states (column vectors, any order)
%   cost      transition costs
%   station   nS-by-1 station of each state
%   mask      nS-by-1 uint32 bitmask of each state's free systems
%             (bit k-1 set = layer k of peg.layers)
%   start     N-by-1 start state of each station (0 = station removed)
%   alive     N-by-1 logical, station still has a platform
%   systems   N-by-1 uint32 bitmask of the systems present at each station
%   N, K, tau, nStates
%   stationEdges  table of the station-level edges used: s1, s2 (station
%             indices), kind ("intra" or "connector"), systems (bitmask of
%             the systems that run on an intra edge; 0 for a connector),
%             cost
%
% -------------------------------------------------------------------------
% ERRORS
% -------------------------------------------------------------------------
%   pegStateGraph:tau            a PEG built with a tau matrix
%   pegStateGraph:layers         more than 31 layers (uint32 bitmasks)
%   pegStateGraph:transferCost   a transfer edge of H that does not cost
%                                peg.tau
%   pegStateGraph:intraCost      parallel copies of a G edge with different
%                                costs
%   pegStateGraph:connectorCost  platform pairs of one connector with
%                                different costs
%   pegStateGraph:lookup         a transition to a missing state (internal)
%
% See also PEGBRANDES, PEGSTATIONCENTRALITY, BUILDPEG, PEGSTATIONDISTANCES.

% =========================================================================
% 0. SIZES AND CHECKS
% =========================================================================
N = numel(peg.platforms);                 % stations of the intact network
K = height(peg.layers);                   % systems (layers)
if ~isscalar(peg.tau)
    error("pegStateGraph:tau", ...
        "Station-path counting needs a scalar tau; this PEG was built with a tau matrix.");
end
if K > 31
    error("pegStateGraph:layers", "At most 31 layers fit the uint32 bitmasks used here.");
end
tau = double(peg.tau);

pIdx = H.Nodes.stationIdx;                % station of every platform node
pLay = H.Nodes.layer;                     % system (layer) of every platform node
pBit = bitshift(uint32(1), uint32(pLay - 1));   % layer k -> bit (k-1)

% =========================================================================
% 1. SYSTEMS PRESENT AT EACH STATION
% =========================================================================
% A station has at most one platform per system, so summing the distinct
% bits of its platforms equals OR-ing them.
systems = uint32(accumarray(pIdx, double(pBit), [N, 1]));
alive   = systems > 0;                    % stations with a platform left

% =========================================================================
% 2. STATION-LEVEL EDGES FROM THE PEG EDGES
% =========================================================================
[ha, hb] = findedge(H);                   % end platforms of every PEG edge
eType = H.Edges.edgeType;
eW    = H.Edges.Weight;
isI = eType == "intra";
isC = eType == "connector";
isT = eType == "transfer";

% Transfer edges must all cost the scalar tau of this PEG.
if any(isT) && any(eW(isT) ~= tau)
    error("pegStateGraph:transferCost", ...
        "Transfer edges of H do not all cost peg.tau = %g.", tau);
end

% --- 2.1 Intra edges: one station edge per station pair, with the systems
%         that still run on it and its G cost. Parallel copies of one G edge
%         (one per system) share the same cost by construction.
si = pIdx(ha(isI));
sj = pIdx(hb(isI));
pairI = [min(si, sj), max(si, sj)];
[uI, ~, gI] = unique(pairI, "rows");      % station pairs and the copy -> pair map
nEI = size(uI, 1);
sysI = uint32(accumarray(gI, double(pBit(ha(isI))), [nEI, 1], @(x) sum(unique(x))));
cI   = accumarray(gI, eW(isI), [nEI, 1], @min);
if any(accumarray(gI, eW(isI), [nEI, 1], @max) ~= cI)
    error("pegStateGraph:intraCost", "Parallel copies of a G edge have different costs.");
end

% --- 2.2 Connector edges: one station edge per linked station pair. Under a
%         scalar tau every platform pair of a connector costs the same.
ci = pIdx(ha(isC));
cj = pIdx(hb(isC));
pairC = [min(ci, cj), max(ci, cj)];
[uC, ~, gC] = unique(pairC, "rows");
nEC = size(uC, 1);
cC = accumarray(gC, eW(isC), [nEC, 1], @min);
if any(accumarray(gC, eW(isC), [nEC, 1], @max) ~= cC)
    error("pegStateGraph:connectorCost", "Platform pairs of a connector have different costs.");
end

% =========================================================================
% 3. STATES: EVERY NONEMPTY SUBSET OF THE SYSTEMS AT EACH STATION
% =========================================================================
% Count the subsets first (2^m - 1 for a station with m systems) so the
% arrays can be preallocated, then enumerate them with the standard
% submask recursion s <- (s - 1) AND m.
nSys    = zeros(N, 1);
aliveIx = find(alive);
for i = aliveIx.'
    nSys(i) = sum(bitget(systems(i), 1:K));      % number of systems at i
end
nSub    = zeros(N, 1);
nSub(alive) = 2 .^ nSys(alive) - 1;              % states per station
nS      = sum(nSub);                             % total number of states
stStation = zeros(nS, 1);
stMask    = zeros(nS, 1, "uint32");
pos = 0;
for i = aliveIx.'
    m = systems(i);
    s = m;
    while s > 0
        pos = pos + 1;
        stStation(pos) = i;
        stMask(pos)    = s;
        s = bitand(s - 1, m);                    % next smaller submask of m
    end
end

% Lookup (station, mask) -> state index through a numeric key.
keyOf  = @(st, mk) double(st) * 2^K + double(mk);
stKey  = keyOf(stStation, stMask);
lookup = @(st, mk) local_lookup(stKey, keyOf(st, mk));

% Start state of every station: all of its systems free.
start = zeros(N, 1);
start(alive) = lookup(aliveIx, systems(alive));

% States grouped by station, for expanding edges over origin states.
statesOf = accumarray(stStation, (1:nS).', [N, 1], @(x) {x});

% =========================================================================
% 4. TRANSITIONS
% =========================================================================
% Each undirected station edge gives transitions in both directions, one
% from every state of the origin station.
[srcI, dstI, costI] = local_intra(uI, sysI, cI, statesOf, stMask, tau, lookup);
[srcC, dstC, costC] = local_connector(uC, cC, statesOf, start);
src  = [srcI; srcC];
dst  = [dstI; dstC];
cost = [costI; costC];

% =========================================================================
% 5. OUTPUT
% =========================================================================
SG = struct();
SG.graph   = digraph(src, dst, cost, nS);   % for distances()
SG.src     = src;
SG.dst     = dst;
SG.cost    = cost;
SG.station = stStation;
SG.mask    = stMask;
SG.start   = start;
SG.alive   = alive;
SG.systems = systems;
SG.N       = N;
SG.K       = K;
SG.tau     = tau;
SG.nStates = nS;
SG.stationEdges = table([uI(:, 1); uC(:, 1)], [uI(:, 2); uC(:, 2)], ...
    [repmat("intra", nEI, 1); repmat("connector", nEC, 1)], ...
    [sysI; zeros(nEC, 1, "uint32")], [cI; cC], ...
    'VariableNames', {'s1', 's2', 'kind', 'systems', 'cost'});
end


% =========================================================================
% LOCAL FUNCTIONS
% =========================================================================

function id = local_lookup(stKey, q)
%LOCAL_LOOKUP  State indices of the query keys q (error if any is missing).
%   stKey holds the key station*2^K + mask of every state; id has the size
%   of q.
[found, id] = ismember(q, stKey);
if ~all(found)
    error("pegStateGraph:lookup", "Internal error: a transition targets a missing state.");
end
end

function [src, dst, cost] = local_intra(uI, sysI, cI, statesOf, stMask, tau, lookup)
%LOCAL_INTRA  Transitions along intra station edges, both directions.
%   For origin state (i, F) and edge {i,j} run by systems L:
%   F & L nonempty -> (j, F & L) at cost c; otherwise (j, L) at c + tau.
%   uI, sysI and cI are the station pairs, system bitmasks and costs of the
%   intra station edges; statesOf lists the states of each station, stMask
%   their free systems; src, dst and cost are columns, one per transition.
src = cell(2, 1); dst = cell(2, 1); cost = cell(2, 1);
for dirn = 1:2
    if dirn == 1
        from = uI(:, 1); to = uI(:, 2);
    else
        from = uI(:, 2); to = uI(:, 1);
    end
    % Expand every edge over the states of its origin station.
    nFrom = cellfun(@numel, statesOf(from));
    eIdx  = repelem((1:numel(from)).', nFrom);    % edge of each expanded row
    xIdx  = vertcat(zeros(0, 1), statesOf{from}); % origin state of each row
    F     = stMask(xIdx);                         % free systems at the origin
    L     = sysI(eIdx);                           % systems running on the edge
    keep  = bitand(F, L);                         % systems one can stay on
    xfer  = keep == 0;                            % no free system runs here
    newF  = keep;
    newF(xfer) = L(xfer);                         % after a transfer, all of L is free
    src{dirn}  = xIdx;
    dst{dirn}  = lookup(to(eIdx), newF);
    cost{dirn} = cI(eIdx) + tau * double(xfer);
end
src = vertcat(src{:}); dst = vertcat(dst{:}); cost = vertcat(cost{:});
end

function [src, dst, cost] = local_connector(uC, cC, statesOf, start)
%LOCAL_CONNECTOR  Transitions along connector station edges, both directions.
%   From any state of i to the start state of j (all systems at j free), at
%   the connector's PEG cost. uC and cC are the station pairs and costs of
%   the connectors, start the start state of every station; src, dst and
%   cost are columns, one per transition.
src = cell(2, 1); dst = cell(2, 1); cost = cell(2, 1);
for dirn = 1:2
    if dirn == 1
        from = uC(:, 1); to = uC(:, 2);
    else
        from = uC(:, 2); to = uC(:, 1);
    end
    nFrom = cellfun(@numel, statesOf(from));
    eIdx  = repelem((1:numel(from)).', nFrom);
    src{dirn}  = vertcat(zeros(0, 1), statesOf{from});
    dst{dirn}  = start(to(eIdx));
    cost{dirn} = cC(eIdx);
end
src = vertcat(src{:}); dst = vertcat(dst{:}); cost = vertcat(cost{:});
end
