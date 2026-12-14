function P = calcNodeRmImportance(G, params, gFunc)
%CALCNODERMIMPORTANCE  Performance of a network with each node failed in turn.
%
%   P = CALCNODERMIMPORTANCE(G, params, gFunc) evaluates the performance
%   function gFunc once for every node i of G, with node i failed and every
%   other node intact:
%
%       P(i) = gFunc(y, params),  y = ones(N, 1) except y(i) = 0,
%
%   where N = height(G.Nodes). With gFunc = @networkEfficiency, P(i) is the
%   network efficiency without node i, and the single-station efficiency
%   loss of the station metrics is 1 - P ./ networkEfficiency(ones(N, 1),
%   params) (stationMetrics.m, rev1ConnectedMetrics.m). G gives only the
%   number of nodes: gFunc evaluates the graph in params (for
%   networkEfficiency.m, params.G, whose edge weights may differ from G's,
%   as net.Geff's haversine weights do under the rev1 preset).
%
% INPUT
%   G       MATLAB graph; only its number of nodes N is used
%   params  struct passed unchanged to gFunc; for networkEfficiency.m the
%           fields G (the nodes of G, in the same order), numNodes and
%           resOpts.weightByRshpTF
%   gFunc   function handle, v = gFunc(y, params), with y an N-by-1 vector
%           of node states (1 intact, 0 failed) and v a scalar
%
% OUTPUT
%   P       N-by-1 double, P(i) the performance with node i failed
%
% See also NETWORKEFFICIENCY, STATIONMETRICS, REV1CONNECTEDMETRICS.

% One value per node of G; G is used for nothing else.
N = height(G.Nodes);
P = zeros(N,1);

% Fail one node at a time, all others intact, and evaluate gFunc.
for i = 1:N
    yprime = ones(N,1);
    yprime(i) = 0;
    P(i) = gFunc(yprime, params);
end

end