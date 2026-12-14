function E = networkEfficiency(y, params)
%NETWORKEFFICIENCY  Global efficiency of a network state (Latora-Marchiori).
%
%   E = NETWORKEFFICIENCY(y, params) is the global efficiency of the graph
%   params.G when only the nodes with y == 1 are functional:
%
%       E = sum over ordered pairs (i,j) of distinct functional nodes of
%           1/d_ij, divided by N*(N-1),
%
%   where d_ij is the shortest-path cost from i to j in the subgraph the
%   functional nodes induce (distances(): the edge costs G.Edges.Weight
%   when G has them, else hops) and N = params.numNodes, the node count of
%   the intact network. N stays fixed as nodes fail, so a failed node keeps
%   its pairs at efficiency 0, as do pairs with no path; with fewer than
%   two functional nodes E is 0. This is the efficiency of the stress tests
%   on G (performanceMeasures.m, seqFailRecovNEC.m) and of the
%   single-station efficiency loss (calcNodeRmImportance.m,
%   stationMetrics.m).
%
%   E = NETWORKEFFICIENCY(G) is the efficiency of the intact graph G: every
%   node functional, N = numnodes(G), no ridership weighting. This form
%   reads G.Edges.Weight, so a graph without edge weights is an error.
%
%   With params.resOpts.weightByRshpTF true (Rev1's ridership-weighted
%   variant in seqFailRecovNEC.m; no caller in the repository sets it, and
%   runStressTests.m sets it false), each 1/d_ij is multiplied by a pair
%   weight in [1, 2]: the trips params.resOpts.ODMatrix.indv between the
%   functional nodes, with zero and negative values raised to 1 and the
%   diagonal 0, divided by params.resOpts.ODMatrix.sum.indv and rescaled
%   to [1, 2], 1 for the diagonal's 0 and 2 for the largest flow.
%
% INPUT
%   y       vector of node states, one per node of params.G: 1 functional,
%           any other value failed. A matrix (one state per column) is the
%           error networkEfficiency:matrixInput: Rev1's branch for it read
%           an undefined variable and could not run (tracker row 39).
%   params  struct:
%     G          MATLAB graph of the network, nodes in the order of y
%     numNodes   N, the node count of the intact network
%     resOpts.weightByRshpTF  logical, the ridership weighting above
%     resOpts.ODMatrix  with weightByRshpTF only: indv, the trips over the
%                nodes of the intact network; sum.indv, their normalizing
%                total; activeNodeIndices, a logical vector over the rows
%                of indv, true for the functional nodes of G in G's order
%   params.isWeighted, which callers set, is not read: distances() uses the
%   edge weights whenever G has them.
%
% OUTPUT
%   E       scalar efficiency
%
% See also CALCNODERMIMPORTANCE, PEGNETWORKEFFICIENCY, PERFORMANCEMEASURES,
%          SEQFAILRECOVNEC, STATIONMETRICS.

% One argument: the intact graph, every node functional, no ridership
% weighting. params.isWeighted is set as in Rev1 but no longer read (it
% chose the distance method of the matrix branch removed in row 39).
if nargin == 1
    params = struct;
    params.G = y;
    params.numNodes = height(params.G.Nodes);
    y = ones(height(params.G.Nodes),1);
    if all(params.G.Edges.Weight == mean(params.G.Edges.Weight))
        params.isWeighted = false;
    else
        params.isWeighted = true;
    end
    params.resOpts.weightByRshpTF = false;
end

N = params.numNodes;    % node count of the intact network (the denominator)
ydims = size(y);

% y must be one state vector. Rev1's branch for a matrix y (one state per
% column) used a graph G that it never defined, so it could only stop with
% an undefined-variable error; no caller passes a matrix, and tracker
% row 39 replaced the branch by this error.
if ydims(1) > 1 && ydims(2) > 1
    error("networkEfficiency:matrixInput", ...
        "y must be a vector of node states, not an array of size %s.", ...
        mat2str(ydims));
else

    F = find(y == 1); % functional nodes; any value other than 1 is failed
    if numel(F) < 2  % fewer than two functional nodes: no pair, E = 0
        E = 0;
        return;
    end

    % Shortest-path costs among the functional nodes, on the subgraph they
    % induce: distances() uses G.Edges.Weight when G has it, else hops.
    subG = subgraph(params.G, F);
    D = distances(subG);
    D(isinf(D)) = 0; % unreachable pairs: 0 here, efficiency 0 below

    % Inverse distances; the zeros of D (the diagonal and the unreachable
    % pairs) give Inf, which counts 0.
    invD = 1 ./ D;
    invD(isinf(invD)) = 0;
    invD(eye(size(invD))==1) = 0; % the diagonal, already 0 after the line above

    if params.resOpts.weightByRshpTF
        % Rev1's ridership weighting (no Rev2 caller uses it). The field
        % indv holds the trips of the network evaluated: seqFailRecovNEC.m
        % sets it to the corridor's (NoN) for corridor states and to the
        % layer's for layer states. activeNodeIndices picks the rows and
        % columns of the functional nodes.
        ODraw = params.resOpts.ODMatrix.indv;
        ODsum = params.resOpts.ODMatrix.sum.indv;

        isActiveTF = logical(params.resOpts.ODMatrix.activeNodeIndices);
        ODraw(~isActiveTF,:) = [];
        ODraw(:,~isActiveTF) = [];
        ODraw(ODraw <= 0) = 1; % zero or negative trips count as 1
        ODraw = ODraw.*double(eye(size(ODraw,1)) == 0); % no trips within a node
        % Pair weights in [1, 2]: the zero diagonal maps to 1 and the
        % largest flow to 2.
        OD = rescale(ODraw ./ ODsum, 1, 2);
        Eij = invD.*OD;
    else
        Eij = invD;
    end

    % Sum over ordered pairs, divided by the N*(N-1) ordered pairs of the
    % intact network.
    sum_inv = sum(Eij(:));
    E = sum_inv / (N*(N-1));

end

end
