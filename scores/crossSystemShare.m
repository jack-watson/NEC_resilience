function cs = crossSystemShare(T, net, reported, D)
%CROSSSYSTEMSHARE  Share of modeled trips that cross between rail systems, by two rules.
%
%   cs = CROSSSYSTEMSHARE(T, net) splits the trips T(i,j) of the corridor
%   gravity model (tripDemand.m; R.od.corridor.T) between station pairs
%   within one rail system and pairs that cross systems, under the two
%   rules of decision D21, with the systems the 15 layers of the analysis:
%     sharedSystem  within one system when the two stations share at least
%                   one layer (net.member); cross-system otherwise. Rev2's
%                   rule.
%     rev1          the rule of gravityMdlSensitivity.m, which gave the
%                   47.6% within and 52.4% cross of Rev1 (main text and
%                   Supplementary Table 3): each station gets one label and
%                   a trip is within a system when the two labels are
%                   equal. On a graph with layer lists the label is the
%                   station's layer key, or "Multiple systems" if it is in
%                   several layers (tracker row 19). On a graph without them
%                   (the Rev1 graph) it is G.Nodes.system as Rev1 read it:
%                   every entry stored as a cell, one-system stations
%                   included, became "Multiple systems". Two interchanges
%                   therefore count as one system even if they share none,
%                   and a trip from an interchange to a station of one of
%                   its own systems counts as cross-system.
%   Only pairs of distinct stations with a finite distance count, as in
%   gravityMdlSensitivity.m; T is zero elsewhere.
%
%   cs = CROSSSYSTEMSHARE(T, net, reported) names the rule the summaries
%   report: "sharedSystem" (rev2 preset, the default) or "rev1".
%   cs = CROSSSYSTEMSHARE(T, net, reported, D) takes the station distances
%   (R.rep.D) that define the pairs with a finite distance; without D, the
%   pairs connected in net.G.
%
%   An unknown rule is the error crossSystemShare:rule. Both rules are
%   always computed, so a graph with neither layer lists nor a system
%   variable in G.Nodes is the error crossSystemShare:noSystem.
%
% OUTPUT  cs, a struct:
%   table       one row per rule ("sharedSystem", "rev1"): withinTrips,
%               crossTrips, withinShare, crossShare
%   reported    the reported rule
%   crossShare  its cross-system share; withinShare likewise
%   labels      N-by-1 station labels of the rev1 rule
%
% See also COMPARELENSES, GRAVITYOD, LOADNETWORK.

% The reported rule (D21): "sharedSystem" unless named
if nargin < 3 || isempty(reported) || strlength(string(reported)) == 0
    reported = "sharedSystem";
end
reported = string(reported);
if ~ismember(reported, ["sharedSystem", "rev1"])
    error("crossSystemShare:rule", "Unknown rule ""%s""; use ""sharedSystem"" or ""rev1"".", reported);
end

% The pairs that count: distinct stations at a finite distance (D, or hops
% in net.G), as in gravityMdlSensitivity.m; flow holds their trips
N = size(T, 1);
if nargin < 4 || isempty(D)
    D = distances(net.G, "Method", "unweighted");
end
odMask = isfinite(D) & ~logical(eye(N));
[odI, odJ] = find(odMask);
flow = T(odMask);

% Shared-system rule (D21)
member = logical(net.member);
shares = any(member(odI, :) & member(odJ, :), 2);

% Rev1 rule (gravityMdlSensitivity.m)
labels = local_rev1Labels(net.G);
isWithin = labels(odI) == labels(odJ);

% Trips within one system and across systems under each rule, and shares
rule = ["sharedSystem"; "rev1"];
withinTrips = [sum(flow(shares)); sum(flow(isWithin))];
crossTrips = [sum(flow(~shares)); sum(flow(~isWithin))];
denom = withinTrips + crossTrips;
withinShare = withinTrips ./ denom;
crossShare = crossTrips ./ denom;
tbl = table(rule, withinTrips, crossTrips, withinShare, crossShare);

% Both rules' table and the shares of the reported rule
cs = struct();
cs.table = tbl;
cs.reported = reported;
cs.crossShare = tbl.crossShare(rule == reported);
cs.withinShare = tbl.withinShare(rule == reported);
cs.labels = labels;
end


function nodeSystem = local_rev1Labels(G)
%LOCAL_REV1LABELS  One label per station, as resolveSystemVariable of
%   gravityMdlSensitivity.m gives it with SystemVar left empty. G is the
%   station graph (net.G); nodeSystem is an N-by-1 string array, with
%   "<missing>" where a station has no label.
nodeVars = string(G.Nodes.Properties.VariableNames);
n = numnodes(G);
nodeSystem = strings(n, 1);
if ismember("layers", nodeVars)
    % Graph with layer lists (tracker row 19): the layer key, or "Multiple
    % systems" for a station in several layers.
    keys = cellfun(@(x) unique(string(x(:))), G.Nodes.layers, 'UniformOutput', false);
    one = cellfun(@numel, keys) == 1;
    nodeSystem(one) = vertcat(keys{one});
    nodeSystem(~one) = "Multiple systems";
    return
end
% Graph without layer lists (the Rev1 graph): the first of Rev1's candidate
% system variables that G.Nodes holds
candidates = ["system", "System", "sys", "Sys", "sysAbrv", "systemName", ...
    "SystemName", "agency", "Agency", "operator", "Operator", ...
    "modeSystem", "scaleSys", "rshpSys", "rshp_system"];
tf = ismember(candidates, nodeVars);
if ~any(tf)
    error("crossSystemShare:noSystem", "G.Nodes has no system variable for the rev1 rule.");
end
raw = G.Nodes.(char(candidates(find(tf, 1, 'first'))));
if iscategorical(raw)
    nodeSystem = string(raw);
elseif iscell(raw)
    % Rev1's code, unchanged: numel(x{:}) counts the characters of a
    % one-element cell, so every cell entry becomes "Multiple systems".
    isMultiSys = cellfun(@(x) iscell(x) && numel(x{:}) > 1, raw);
    raw(isMultiSys) = deal({"Multiple systems"});
    nodeSystem = string(raw);
else
    nodeSystem = string(raw);
end
% A column, with "<missing>" for missing or empty labels
nodeSystem = reshape(nodeSystem, [], 1);
nodeSystem(ismissing(nodeSystem) | strlength(nodeSystem) == 0) = "<missing>";
end
