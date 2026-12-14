function L = pegStressLayers(rep, net, removal)
%PEGSTRESSLAYERS  Layer contexts of the stress tests on the platform-expanded graph.
%
%   L = PEGSTRESSLAYERS(rep, net, removal) prepares, for every layer k of
%   net.S, what stressTestPEG.m needs to evaluate the corridor states of
%   layer k's removal orders on the platform-expanded graph rep.H
%   (buildRepresentation.m, rep.kind = "PEG") under one of two removal
%   modes (cfg.removal):
%     "station"  whole-station removal, Rev1's semantics (tracker row 24):
%                a station of the layer fails with every platform it has,
%                so every system loses it at once.
%     "layer"    layer-only removal (comment 4; tracker row 25):
%                only the layer's own platform (v, k) fails, with its
%                edges, so system k neither stops at v nor runs through it.
%                The other systems keep serving v, with the transfers
%                between them and v's links to other station nodes (the
%                connector edges of buildPEG.m, which join every platform
%                of the two stations). A station served by system k alone
%                fails whole, as under "station".
%   Restoring a station returns what its removal took away. In both modes
%   a station counts as present while any of its platforms is.
%
% INPUT
%   rep      representation step of the run (buildRepresentation.m) with
%            kind "PEG": the PEG rep.H at transfer penalty rep.tau (node
%            variables stationIdx and layer) and its maps rep.peg
%            (platforms, platformOf, pi; buildPEG.m); station i of the PEG
%            is node i of net.G
%   net      network step (loadNetwork.m): the layers S, the indices of
%            their stations in G (stationIdx) and the intact station count N0
%   removal  "station" or "layer"
%
% OUTPUT
%   L  K-by-1 struct array, one element per layer k of net.S:
%      H             the PEG as a graph of numbered platforms, in the
%                    order of rep.H, with the edge costs of rep.H (Weight)
%                    and nothing else, so that a state is cheap to build
%      station       P-by-1 station (node of net.G) of each platform
%      N0            stations of the intact network, the denominator
%                    N0*(N0-1) of the corridor efficiency
%      rep           N0-by-1 representative platform of each station: a
%                    platform outside layer k where the station has one,
%                    else its only platform. Under either mode a station is
%                    present exactly while its representative is, and its
%                    other platforms can be present only with it.
%      extra         platforms other than the representatives
%      extraStation  station of each extra platform
%      extraRound    1 for a station's first extra platform, 2 for its
%                    second, and so on; no station appears twice in a round
%      fail          n_k-by-1 cell: the platforms that fail with station i
%                    of S{k} (in the order of S{k}) under the removal mode
%      layer         k
%      removal       the removal mode
%      tau           rep.tau
%
% ERRORS  pegStressLayers:representation (rep is not a PEG) and
%   pegStressLayers:removal (an unknown mode); pegStressLayers:stations,
%   :layers, :map, :noPlatform and :layerStations when the PEG and net
%   disagree (station or layer counts, the platform maps, a station
%   without a platform, a layer's platforms and stations).
%
% EXAMPLE
%   R = runPipeline(necConfig("rev2"), Through="representation");
%   L = pegStressLayers(R.rep, R.net, "layer");
%   L(5).fail{1}     % the platform that fails with station 1 of S{5}
%
% See also STRESSTESTPEG, RUNSTRESSTESTS, BUILDPEG, BUILDREPRESENTATION.

arguments
    rep (1,1) struct
    net (1,1) struct
    removal (1,1) string
end

% The settings: a PEG and a known removal mode
if ~isfield(rep, "kind") || rep.kind ~= "PEG"
    error("pegStressLayers:representation", ...
        "The PEG engine needs the platform-expanded graph (rep.kind = ""PEG"").");
end
if ~ismember(removal, ["station", "layer"])
    error("pegStressLayers:removal", ...
        "Unknown removal mode ""%s""; use ""station"" or ""layer"".", removal);
end

% The PEG and its maps; its stations and layers must be the network's
H = rep.H;
peg = rep.peg;
P = numnodes(H);
N0 = numel(peg.platforms);
if N0 ~= net.N0
    error("pegStressLayers:stations", ...
        "The PEG has %d stations, the network %d.", N0, net.N0);
end
K = numel(net.S);
if size(peg.platformOf, 2) ~= K
    error("pegStressLayers:layers", "The PEG has %d layers, the network %d.", ...
        size(peg.platformOf, 2), K);
end

% The PEG as numbered platforms with their costs only (subgraph and
% distances need nothing else; distances do not depend on node names).
[s, t] = findedge(H);
Hn = graph(s, t, H.Edges.Weight, P);
station = double(H.Nodes.stationIdx);
layerOf = double(H.Nodes.layer);
if ~isequal(station, double(peg.pi(:)))
    error("pegStressLayers:map", "H.Nodes.stationIdx and peg.pi disagree.");
end

% Each station's platforms: the first is the representative of a station
% with one platform; an interchange's (multi) depends on the layer, below
nPl = cellfun(@numel, peg.platforms);
first = zeros(N0, 1);
first(nPl > 0) = cellfun(@(x) x(1), peg.platforms(nPl > 0));
if any(nPl == 0)
    error("pegStressLayers:noPlatform", "%d stations have no platform in the PEG.", nnz(nPl == 0));
end
multi = find(nPl > 1).';

% One context per layer, with the fields that do not depend on it set once
L = repmat(struct("H", Hn, "station", station, "N0", N0, "rep", first, ...
    "extra", zeros(0, 1), "extraStation", zeros(0, 1), "extraRound", zeros(0, 1), ...
    "fail", {{}}, "layer", 0, "removal", removal, "tau", rep.tau), K, 1);
for k = 1:K
    % Representatives: at an interchange, a platform outside layer k (an
    % interchange has at most one platform per layer, so one exists).
    r = first;
    for i = multi
        p = peg.platforms{i}(:);
        q = p(layerOf(p) ~= k);
        r(i) = q(1);
    end
    % The other platforms (extras), grouped by station, with their round:
    % 1 for a station's first extra platform, 2 for its second, ...
    isExtra = true(P, 1);
    isExtra(r) = false;
    extra = find(isExtra);
    exSt = station(extra);
    [exSt, o] = sort(exSt);                 % group the extras by station (stable)
    extra = extra(o);
    rnd = zeros(numel(extra), 1);
    if ~isempty(extra)
        [~, firstOf] = unique(exSt, "first");
        grp = cumsum([1; diff(exSt) ~= 0]);
        rnd = (1:numel(extra)).' - firstOf(grp) + 1;
    end

    % Platforms that fail with each station of the layer: every platform of
    % the station under "station", its layer-k platform under "layer". The
    % PEG's layer-k platforms must be on exactly the stations of S{k}.
    gk = net.stationIdx{k}(:);
    n = numel(gk);
    pk = peg.platformOf(gk, k);
    if any(pk == 0) || ~isequal(sort(station(layerOf == k)), gk)
        error("pegStressLayers:layerStations", ...
            "Layer %d: the PEG's platforms of the layer are not the stations of S{%d}.", k, k);
    end
    fail = cell(n, 1);
    for i = 1:n
        if removal == "station"
            fail{i} = peg.platforms{gk(i)}(:);
        else
            fail{i} = pk(i);
        end
    end

    L(k).rep = r;
    L(k).extra = extra;
    L(k).extraStation = exSt;
    L(k).extraRound = rnd;
    L(k).fail = fail;
    L(k).layer = k;
end
end
