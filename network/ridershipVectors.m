function [r, info] = ridershipVectors(net, rule)
%RIDERSHIPVECTORS  Connected-lens station ridership under the duplicate-count rule (D17).
%
%   [r, info] = RIDERSHIPVECTORS(net, rule) returns the N0-by-1 ridership
%   that the connected lens gives each station of the corridor graph G as
%   its gravity-model production and attraction (tripDemand.m), under the
%   rule cfg.ridership.connected (tracker row 27):
%     "sum"      the station totals G.Nodes.rshp, unchanged. At a station
%                served by several systems this is the sum of the systems'
%                values (Rev1, and the Rev2 baseline), the most distinct
%                passengers the counts allow: nobody changes operators there.
%     "largest"  the complete-overlap bound (decision D17): every station
%                served by two or more systems keeps only its largest
%                single-system value, the fewest distinct passengers the
%                counts allow (every passenger of the other systems also
%                used the largest one). Every other station keeps its total.
%                Together the two runs bracket the number of distinct
%                passengers at each multi-system station (Frechet-Hoeffding
%                bounds), without transfer data.
%   The isolated lens does not use this vector: each layer's model uses its
%   own system's values (net.rshpLayer), which neither rule changes.
%
%   Under counting rule D12 (variant L) each system's value counts a
%   passenger once per operator boarded, so a passenger who changes
%   operators at a multi-system station is counted by each of them; the
%   bound removes those duplicates at the stations of G. Transfers between
%   separate linked station nodes (34 St-Penn A/C/E, WTC PATH and the Lower
%   Manhattan subway, Suburban and 15th St) are not covered (D17).
%
% INPUT
%   net   network step of the run (loadNetwork.m), or a struct with its fields
%           G           graph with G.Nodes.rshp (station totals) and Name
%           stationIdx  K-by-1 cell: indices in G of the stations of layer k
%           rshpLayer   K-by-1 cell: layer k's ridership at those stations,
%                       NaN where the graph holds no value for the membership
%           layers      (optional) table with a column short (system codes),
%                       for the station table of info
%   rule  "sum" or "largest"
%
% OUTPUT
%   r     N0-by-1 double: the connected-lens ridership. Under "sum" it is
%         double(G.Nodes.rshp) exactly, so the corridor trips equal those
%         of Rev1's code bit for bit.
%   info  struct:
%           rule            the rule
%           nStations       N0
%           nMultiSystem    stations in two or more layers (interchanges)
%           nChanged        stations whose value the rule changes
%           nOneValue       multi-system stations with a value for at most one
%                           system, which "largest" leaves unchanged
%           totalSum        sum of G.Nodes.rshp
%           total           sum of r
%           removed, removedShare   totalSum - total, and its share of totalSum
%           maxRelMismatch  largest |total - sum of the system values| /
%                           max(|total|, 1) over the multi-system
%                           stations (0 if there are none)
%           stations        one row per multi-system station: index, name,
%                           systems (codes, " | "-separated), values (the
%                           system values, as text), nValues, sum (the
%                           station total), largest, largestSystem, used (r)
%                           and removed
%
% ERRORS
%   ridershipVectors:rule          a rule other than "sum" or "largest"
%   ridershipVectors:inconsistent  "largest" on a graph whose multi-system
%                   station totals are not the sums of their system values
%                   (difference above 1e-9 relative to max(|total|, 1)).
%                   The harmonized graphs of 27 Oct and 4 Nov 2026 agree
%                   within 1e-15; the Rev1 graph of 21 June 2026 does not
%                   (Grand Central: 75.6 M against 49.8 M), so the bound is
%                   defined only on the harmonized graphs.
%
% EXAMPLE
%   net = loadNetwork(necConfig("rev2"));
%   [r, info] = ridershipVectors(net, "largest");
%   info.removed / 1e6          % 178.2 M boardings on the 4 Nov graph
%   info.stations(info.stations.name == "30th St", :)
%
% See also LOADNETWORK, TRIPDEMAND, GRAVITYOD, NECCONFIG.

% --- Rule -------------------------------------------------------------------
rule = string(rule);
if ~isscalar(rule) || ~ismember(rule, ["sum", "largest"])
    error("ridershipVectors:rule", ...
        "Unknown connected ridership rule ""%s""; use ""sum"" or ""largest"" (D17).", strjoin(rule, ", "));
end

% --- Station totals and system values ---------------------------------------
G = net.G;
N0 = numnodes(G);
K = numel(net.stationIdx);
total = double(G.Nodes.rshp(:));

% System values by station: V(i,k) = layer k's value at station i, NaN
% where station i is not in layer k or the graph holds no value for it.
V = nan(N0, K);
member = false(N0, K);
for k = 1:K
    idx = net.stationIdx{k}(:);
    member(idx, k) = true;
    V(idx, k) = double(net.rshpLayer{k}(:));
end
% Multi-system stations, their number of system values, the sum of those
% values and the largest one with its layer
multi = sum(member, 2) >= 2;
nValues = sum(~isnan(V), 2);
sumV = sum(V, 2, "omitnan");
[largest, kMax] = max(V, [], 2, "omitnan");     % NaN where a station has no value

% Each station total against the sum of its system values, relative to
% max(|total|, 1); "largest" needs them to agree at multi-system stations
mismatch = abs(total - sumV) ./ max(abs(total), 1);
maxRel = max([0; mismatch(multi)]);

% --- Connected-lens ridership: the totals ("sum"), or the largest system
% value at multi-system stations with two or more values ("largest", D17)
r = total;
if rule == "largest"
    if maxRel > 1e-9
        bad = find(multi & mismatch > 1e-9, 1);
        error("ridershipVectors:inconsistent", ...
            ['"largest" needs each multi-system station''s total to be the sum of its system ' ...
            'values; %s has %.6g against %.6g (%d such stations). Use a harmonized graph ' ...
            '(27 Oct 2026 or later).'], string(G.Nodes.Name(bad)), total(bad), sumV(bad), ...
            nnz(multi & mismatch > 1e-9));
    end
    use = multi & nValues >= 2;           % one value: the largest is the total
    r(use) = largest(use);
end

% --- Diagnostics ------------------------------------------------------------
codes = "L" + string(1:K);
if isfield(net, "layers") && istable(net.layers) && ismember("short", net.layers.Properties.VariableNames)
    codes = string(net.layers.short(:)).';
end
im = find(multi);
nm = numel(im);
[sysTxt, valTxt, bigSys] = deal(strings(nm, 1));
for q = 1:nm
    i = im(q);
    ks = find(member(i, :));
    sysTxt(q) = strjoin(codes(ks), " | ");
    v = V(i, ks);
    vt = compose("%.0f", v);
    vt(isnan(v)) = "no value";
    valTxt(q) = strjoin(vt, " | ");
    if nValues(i) > 0
        bigSys(q) = codes(kMax(i));
    end
end
stations = table(im, string(G.Nodes.Name(im)), sysTxt, valTxt, nValues(im), total(im), ...
    largest(im), bigSys, r(im), total(im) - r(im), ...
    VariableNames=["index", "name", "systems", "values", "nValues", "sum", "largest", ...
    "largestSystem", "used", "removed"]);

info = struct();
info.rule = rule;
info.nStations = N0;
info.nMultiSystem = nm;
info.nChanged = nnz(r ~= total);
info.nOneValue = nnz(multi & nValues < 2);
info.totalSum = sum(total);
info.total = sum(r);
info.removed = info.totalSum - info.total;
info.removedShare = info.removed / info.totalSum;
info.maxRelMismatch = maxRel;
info.stations = stations;
end
