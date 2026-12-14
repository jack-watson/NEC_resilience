function d = gravityDiagnostics(T, P, D, G, opts)
%GRAVITYDIAGNOSTICS  First-stage checks of a gravity model's trips.
%
%   d = GRAVITYDIAGNOSTICS(T, P, D, G) computes, for the trips T of one
%   gravity model (gravityOD.m) with productions = attractions P on the
%   station distances D, the first-stage diagnostics of the Rev1 gravity
%   sweep (gravityMdlSensitivity.m, Supplementary Table 3 and S4.1), with
%   its arithmetic: demand conservation, row and column residuals, trip
%   lengths and system shares. The shared solver and these diagnostics
%   replace the sweep's copies (Rev2 Code Blueprint, tracker row 35).
%
%   d = GRAVITYDIAGNOSTICS(T, P, D, G, TripLengthEdges=e) bins the trip
%   lengths at the edges e (increasing; repeated values are dropped)
%   instead of the default 30 equal bins.
%
% INPUT
%   T   n-by-n trips, T(i,j) from i to j (gravityOD.m)
%   P   n-by-1 productions = attractions; NaN counts as 0, as in gravityOD
%   D   n-by-n station distances the model was solved on
%   G   graph whose node table holds the system labels (net.G or net.Ghav)
%
% OUTPUT  d, a struct. The pairs are the off-diagonal pairs (i,j) at a
%   finite distance D(i,j); the relative errors divide by max(1, sum(P)).
%     totalDemand, totalTrips, demandAbsErr, demandRelErr   demand
%                 conservation, |sum T - sum P| absolute and relative
%     rowL1Err, colL1Err, rowRelL1Err, colRelL1Err, maxRowAbsErr,
%     maxColAbsErr, rmseRowErr, rmseColErr   row (production) and column
%                 (attraction) residuals
%     meanTripLength, p10TripLength, p50TripLength, p90TripLength   the
%                 trip-weighted mean and quantiles of d_ij over the pairs
%                 with trips (weightedQuantile as the sweep, including its
%                 handling of tied cumulative weights); NaN without trips
%     withinSystemFlow, crossSystemFlow, withinSystemShare, crossSystemShare
%                 the trips between stations with the same system label and
%                 the rest, under the sweep's labels (Rev1's rule): for a
%                 graph with layer lists (G.Nodes.layers) a station in one
%                 layer is labelled with its layer key and one in several
%                 layers "Multiple systems"; otherwise the first system
%                 field found ("system" on the Rev1 graph), with Rev1's
%                 "Multiple systems" label for cell entries. Two interchanges
%                 thus count as the same system; the shared-system rule of
%                 D21 is crossSystemShare.m's, reported by compareLenses.m.
%                 NaN if G has no system field
%     tripLengthEdges, binLow, binHigh, binMid, tripLengthFlow,
%     tripLengthShare   the binned trip-length distribution: by default 30
%                 equal bins from 0 to the largest positive finite distance
%                 (the edges [0 1] if there is none); trips at a distance
%                 outside the edges are not binned
%     scaleMedian the median positive finite off-diagonal distance, the
%                 sweep's exponential scale d0 (its expDistanceScale column,
%                 written for every run, power law included); NaN if none
%     systemVar   node variable of the labels: "layers", the first of the
%                 sweep's candidate fields found (e.g. "system"), or ""
%     zeroCostPairs  number of pairs at a distance <= 0
%     nNodes      n, the number of stations
%
% See also GRAVITYOD, TRIPDEMAND, GRAVITYSWEEPTABLE, CROSSSYSTEMSHARE.

arguments
    T double
    P double
    D double
    G graph
    opts.TripLengthEdges double = []
end

% Pairs (odMask), positive distances and the trip-length bins
n = size(D, 1);
P = double(P(:));
P(isnan(P)) = 0;
A = P;
diagMask = logical(eye(n));
odMask = isfinite(D) & ~diagMask;
posDistMask = odMask & D > 0;
dFinite = D(posDistMask);
if isempty(opts.TripLengthEdges)
    if isempty(dFinite)
        edges = [0 1];
    else
        edges = linspace(0, max(dFinite), 31);
    end
else
    edges = unique(double(opts.TripLengthEdges(:)).', "stable");
end
nb = numel(edges) - 1;
[odI, odJ] = find(odMask);
odDist = D(odMask);
[systemVar, nodeSystem] = local_systems(G);  % the sweep's system labels
hasSystem = strlength(systemVar) > 0;

% --- The sweep's computeDiagnostics, line for line ---------------------------
totalDemand = sum(P);
totalTrips = sum(T(:));
rowResidual = sum(T, 2) - P;
colResidual = sum(T, 1).' - A;
flow = T(odMask);
valid = flow > 0 & isfinite(odDist);
flowValid = flow(valid);
distValid = odDist(valid);
if isempty(flowValid) || sum(flowValid) <= 0
    meanTripLength = NaN;
    q = [NaN; NaN; NaN];
else
    meanTripLength = sum(flowValid .* distValid) / sum(flowValid);
    q = local_weightedQuantile(distValid, flowValid, [0.10; 0.50; 0.90]);
end
[~, ~, binIdx] = histcounts(distValid, edges);
useBins = binIdx > 0;
if any(useBins)
    tripLengthFlow = accumarray(binIdx(useBins), flowValid(useBins), [nb, 1], @sum, 0);
else
    tripLengthFlow = zeros(nb, 1);
end
if sum(tripLengthFlow) > 0
    tripLengthShare = tripLengthFlow ./ sum(tripLengthFlow);
else
    tripLengthShare = zeros(nb, 1);
end
% Within- and cross-system trips by label
if hasSystem
    isWithin = nodeSystem(odI) == nodeSystem(odJ);
    withinSystemFlow = sum(flow(isWithin));
    crossSystemFlow = sum(flow(~isWithin));
    denom = withinSystemFlow + crossSystemFlow;
    if denom > 0
        withinSystemShare = withinSystemFlow / denom;
        crossSystemShare = crossSystemFlow / denom;
    else
        withinSystemShare = NaN;
        crossSystemShare = NaN;
    end
else
    [withinSystemFlow, crossSystemFlow, withinSystemShare, crossSystemShare] = deal(NaN);
end

% --- Output struct ------------------------------------------------------------
d = struct();
d.totalDemand = totalDemand;
d.totalTrips = totalTrips;
d.demandAbsErr = abs(totalTrips - totalDemand);
d.demandRelErr = abs(totalTrips - totalDemand) / max(1, totalDemand);
d.rowL1Err = norm(rowResidual, 1);
d.colL1Err = norm(colResidual, 1);
d.rowRelL1Err = norm(rowResidual, 1) / max(1, totalDemand);
d.colRelL1Err = norm(colResidual, 1) / max(1, totalDemand);
d.maxRowAbsErr = max(abs(rowResidual));
d.maxColAbsErr = max(abs(colResidual));
d.rmseRowErr = sqrt(mean(rowResidual .^ 2));
d.rmseColErr = sqrt(mean(colResidual .^ 2));
d.meanTripLength = meanTripLength;
d.p10TripLength = q(1);
d.p50TripLength = q(2);
d.p90TripLength = q(3);
d.withinSystemFlow = withinSystemFlow;
d.crossSystemFlow = crossSystemFlow;
d.withinSystemShare = withinSystemShare;
d.crossSystemShare = crossSystemShare;
d.tripLengthEdges = edges;
d.binLow = edges(1:end-1).';
d.binHigh = edges(2:end).';
d.binMid = 0.5 * (d.binLow + d.binHigh);
d.tripLengthFlow = tripLengthFlow(:);
d.tripLengthShare = tripLengthShare(:);
d.scaleMedian = NaN;
if ~isempty(dFinite)
    d.scaleMedian = median(dFinite);
end
d.systemVar = systemVar;
d.zeroCostPairs = nnz(odMask & D <= 0);
d.nNodes = n;
end


function [systemVar, nodeSystem] = local_systems(G)
%LOCAL_SYSTEMS  The sweep's resolveSystemVariable with automatic detection.
%   [systemVar, nodeSystem] = LOCAL_SYSTEMS(G) returns the node variable
%   that holds the system labels ("" if none) and the n-by-1 string
%   labels: "<missing>" for a missing or empty label, all "" if there is
%   no system variable.
nodeVars = string(G.Nodes.Properties.VariableNames);
n = numnodes(G);
nodeSystem = strings(n, 1);
systemVar = "";
if ismember("layers", nodeVars)
    systemVar = "layers";
    keys = cellfun(@(x) unique(string(x(:))), G.Nodes.layers, 'UniformOutput', false);
    one = cellfun(@numel, keys) == 1;
    nodeSystem(one) = vertcat(keys{one});
    nodeSystem(~one) = "Multiple systems";
    return
end
candidates = ["system", "System", "sys", "Sys", "sysAbrv", "systemName", ...
    "SystemName", "agency", "Agency", "operator", "Operator", ...
    "modeSystem", "scaleSys", "rshpSys", "rshp_system"];
tf = ismember(candidates, nodeVars);
if ~any(tf)
    return
end
systemVar = candidates(find(tf, 1, 'first'));
raw = G.Nodes.(char(systemVar));
if iscategorical(raw)
    nodeSystem = string(raw);
elseif iscell(raw)
    % Rev1's rule: a cell entry holding a cell of several names is an
    % interchange (numel(x{:}) counts the characters of a one-name cell)
    isMultiSys = cellfun(@(x) iscell(x) && numel(x{:}) > 1, raw);
    raw(isMultiSys) = deal({"Multiple systems"});
    nodeSystem = string(raw);
else
    nodeSystem = string(raw);
end
nodeSystem = reshape(nodeSystem, [], 1);
nodeSystem(ismissing(nodeSystem) | strlength(nodeSystem) == 0) = "<missing>";
end


function qValues = local_weightedQuantile(x, w, probs)
%LOCAL_WEIGHTEDQUANTILE  The sweep's weightedQuantile: linear interpolation
%   of the weighted cumulative distribution, after dropping sample points
%   whose cumulative weight repeats.
%   qValues = LOCAL_WEIGHTEDQUANTILE(x, w, probs) returns the quantiles
%   of x with weights w at the probabilities probs, as a column. Points
%   with a non-finite x or w, or w <= 0, are left out (NaN if none
%   remains); probabilities at or beyond the ends of the cumulative
%   weights take the smallest or the largest x.
%   The sweep found the repeats with unique and accumarray, keeping the
%   first point of each repeated value (about 12 s on the 1,659-station
%   corridor). The weights are positive, so the cumulative weights never
%   decrease and a repeated value repeats its predecessor: the test below
%   drops the same points, and the quantiles are the sweep's bit for bit.
x = x(:);
w = w(:);
probs = probs(:);
use = isfinite(x) & isfinite(w) & w > 0;
x = x(use);
w = w(use);
if isempty(x)
    qValues = NaN(size(probs));
    return
end
[xs, ord] = sort(x);
ws = w(ord);
cw = cumsum(ws) ./ sum(ws);
dup = [false; cw(2:end) == cw(1:end-1)];
cw(dup) = [];
xs(dup) = [];
qValues = interp1(cw, xs, probs, 'linear', 'extrap');
qValues(probs <= cw(1)) = xs(1);
qValues(probs >= cw(end)) = xs(end);
end
