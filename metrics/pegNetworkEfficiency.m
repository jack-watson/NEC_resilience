function [E, D, alive] = pegNetworkEfficiency(H, peg, N0)
%PEGNETWORKEFFICIENCY  Station-level global efficiency of a PEG.
%
%   E = PEGNETWORKEFFICIENCY(H, peg) is the Latora-Marchiori global
%   efficiency of the platform-expanded graph H at STATION level, with the
%   fixed denominator of networkEfficiency.m:
%
%       E = sum over ordered pairs of distinct stations i, j still present
%           of 1 / d_ij  /  ( N0 * (N0 - 1) ),
%
%   where d_ij is the PEG station distance (pegStationDistances.m) and N0
%   the number of stations in the intact network (1,659 in the Rev1 graph,
%   1,641 in the graph of 4 November 2026). Unreachable pairs contribute 0.
%   A station counts as present while at least one of its platforms
%   remains, so a single-system (layer-only) closure keeps the station in
%   the sum and reroutes its other systems; removing all platforms of a
%   station reproduces Rev1's whole-station removal. At tau = 0 on the
%   intact PEG, E equals networkEfficiency(ones(N,1), params) on G up to
%   rounding.
%
%   E = PEGNETWORKEFFICIENCY(H, peg, N0) takes the denominator
%   N0*(N0 - 1); [E, D, alive] = PEGNETWORKEFFICIENCY(...) also returns the
%   station distances and the stations present. pegStationCentrality.m
%   calls it for the efficiency loss on the PEG, once per removal.
%
% INPUTS
%   H    PEG graph from buildPEG.m, or a subgraph of it (platforms removed).
%   peg  Struct from buildPEG.m for the intact network.
%   N0   (optional) number of stations in the denominator; default
%        numel(peg.platforms), i.e. the intact station count, as Rev1.
%
% OUTPUTS
%   E      scalar efficiency.
%   D      N-by-N station distance matrix used.
%   alive  N-by-1 logical, stations still present.
%
% See also PEGSTATIONDISTANCES, NETWORKEFFICIENCY, PEGSTATIONCENTRALITY.

% The intact station count, unless N0 is given.
if nargin < 3 || isempty(N0)
    N0 = numel(peg.platforms);          % fixed denominator, as in Rev1
end

[D, alive] = pegStationDistances(H, peg);   % d_ij(tau); stations present

% Inverse distances over ordered pairs of distinct present stations; the
% diagonal and unreachable or removed pairs contribute nothing.
Da = D(alive, alive);
Da(1:size(Da, 1) + 1:end) = Inf;        % drop the diagonal
E = sum(1 ./ Da(isfinite(Da)), "all") / (N0 * (N0 - 1));
end
