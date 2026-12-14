function [D, alive, plat] = pegStationDistances(H, peg)
%PEGSTATIONDISTANCES  Station-to-station shortest-path costs on a PEG.
%
%   [D, alive, plat] = PEGSTATIONDISTANCES(H, peg) returns the matrix of
%   shortest-path costs between stations of the platform-expanded graph H
%   (buildPEG.m), possibly after platforms have been removed:
%
%       D(i,j) = min over platforms p of i, q of j of d^PEG(p,q),
%
%   where d^PEG uses H.Edges.Weight (intra edges: G cost; transfer edges:
%   tau; connector edges: as set by buildPEG's ConnectorMode). Transfers
%   of zero cost (tau = 0) are allowed: MATLAB's Dijkstra accepts
%   nonnegative weights. At tau = 0 on the intact PEG, D equals
%   distances(G) up to floating-point rounding (~1e-14).
%   It gives the station distances d_ij(tau) of the pipeline (R.rep.D,
%   buildRepresentation.m) and those of pegStationCentrality.m and
%   pegNetworkEfficiency.m.
%
% INPUTS
%   H     PEG graph from buildPEG.m, or a subgraph of it (platforms
%         removed). Needs the node variable stationIdx (kept by subgraph).
%   peg   Struct from buildPEG.m for the INTACT network; only the number of
%         stations, numel(peg.platforms), is used here.
%
% OUTPUTS
%   D      N-by-N station distances (N = all stations of G). Inf for
%          unreachable pairs and for every entry of a station with no
%          platform left; 0 on the diagonal of stations still present.
%   alive  N-by-1 logical, true for stations with at least one platform in H.
%   plat   N-by-1 cell, platform indices (nodes of H) of each station;
%          empty for stations with no platform left.
%
% EXAMPLE
%   net = loadNetwork(necConfig("rev2"));
%   [H, peg] = buildPEG(net.G, 2, Layers=net.S);
%   D = pegStationDistances(H, peg);    % 1,641-by-1,641 (graph of 4 Nov 2026)
%
% See also BUILDPEG, PEGSTATIONMIN, PEGSTATEGRAPH, DISTANCES.

N = numel(peg.platforms);                     % stations in the intact network

% Platform lists of the CURRENT graph, rebuilt from the station index that
% each platform node carries (robust to removals and reordering).
plat  = accumarray(H.Nodes.stationIdx, (1:numnodes(H)).', [N, 1], @(x) {sort(x)});
alive = ~cellfun(@isempty, plat);             % stations with a platform left

% All-pairs platform distances (Dijkstra; zero-cost transfers allowed),
% then the minimum over platform pairs for every station pair.
D = pegStationMin(distances(H), plat);
end
