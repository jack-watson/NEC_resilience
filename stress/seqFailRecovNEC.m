function [effGsNoN, effGsIndv,effSsNoN, effSsIndv] = seqFailRecovNEC(G, S, indvNames, NoNNames, resOpts)
%SEQFAILRECOVNEC  Sequential failure and recovery of one layer under two removal orders.
%
%   [effGsNoN, effGsIndv, effSsNoN, effSsIndv] = SEQFAILRECOVNEC(G, S,
%   indvNames, NoNNames, resOpts) removes the stations named in NoNNames
%   (connected order) and, separately, in indvNames (isolated order) one by
%   one from the corridor graph G and from the layer subgraph S, then
%   restores them in the same order (removeAndRestore.m), and evaluates
%   resOpts.sysPerformanceFun on every state. Each output is a row of
%   2n+1 values divided by its value at the intact state: effGs* on G,
%   effSs* on S, *NoN for the connected order and *Indv for the isolated one.
%
%   resOpts.sysPerformanceFun may also be a cell array of such functions
%   (performanceMeasures.m); each output then has one row per function,
%   evaluated on the same states (tracker row 20: efficiency and the giant
%   component in one pass). With one function the results are those of
%   Rev1 bit for bit.
%
%   [...] = SEQFAILRECOVNEC(G, S, indvNames, NoNNames) evaluates network
%   efficiency (networkEfficiency.m), not weighted by trips.
%
%   This is Rev1's stress-test engine (bosWashMain.m Section 7). The
%   stress-test step runs it under the rev1 preset (runStressTests.m), so
%   that the curves of runs A and B are reproduced bit for bit (decision
%   D32, tier 1).
%
% INPUT
%   G          corridor station graph with named nodes and edge costs
%              (R.net.G)
%   S          layer subgraph S{k} of G (R.net.S{k})
%   indvNames  cell array of the names of the n stations of S in the order
%              of the isolated lens, the order of removal and of restoration
%   NoNNames   the same n stations in the order of the connected lens
%   resOpts    struct of options:
%     sysPerformanceFun  performance function @(y, pms), or a cell array
%                of them. Each is called with y = ones(m, 1) for the m
%                nodes of the state and pms with the fields G (the state's
%                graph), numNodes (the node count of the intact G or S, the
%                denominator of efficiency), isWeighted (true) and resOpts.
%     weightByRshpTF  true weights efficiency by trips (the OD-weighted
%                branch of networkEfficiency.m); false in Rev1 and in every
%                Rev2 call. It needs ODMatrix.indv (the trips of S, in its
%                node order), ODMatrix.NoN (the trips of G, in its node
%                order) and ODMatrix.sum.indv; each state then gets the
%                trips of its scope as ODMatrix.indv and the stations still
%                present as ODMatrix.activeNodeIndices (1 or 0, in the node
%                order of the intact graph).
%
% OUTPUT
%   effGsNoN, effGsIndv, effSsNoN, effSsIndv   F-by-(2n+1) double, one row
%              per performance function (F = 1 for a single handle):
%              column 1 the intact state, column t+1 after t removals,
%              column n+1+r after r restorations. Each row is divided by
%              its value in column 1.
%
% NOTE  The trips of the weighted branch follow the node order of the
%   intact graph, but removeAndRestore.m appends a restored node, so after
%   restorations networkEfficiency.m can pair the trips and the distances
%   of different stations. No run of the pipeline sets weightByRshpTF.
%
% See also REMOVEANDRESTORE, RUNSTRESSTESTS, PERFORMANCEMEASURES,
%          NETWORKEFFICIENCY.

% Default options: network efficiency, not weighted by trips
if nargin < 5
    resOpts = struct;
    resOpts.weightByRshpTF = false;
    resOpts.sysPerformanceFun = @(y, pms) networkEfficiency(y, pms);
end

% One performance function or several, evaluated on the same states
% (tracker row 20)
perfFuns = resOpts.sysPerformanceFun;
if ~iscell(perfFuns)
    perfFuns = {perfFuns};
end
nFuns = numel(perfFuns);

% The 2n+1 graph states of each order, on G and on S
GsNoN = removeAndRestore(G, NoNNames);
GsIndv = removeAndRestore(G, indvNames);
SsNoN = removeAndRestore(S, NoNNames);
SsIndv = removeAndRestore(S, indvNames);

if resOpts.weightByRshpTF % efficiency weighted by trips (unused; see NOTE)
    % The stations present at each state, as 1/0 columns in the node order
    % of the intact G and S: the removals, then the restorations
    GNames = string(G.Nodes.Name); % all node names in G and S
    SNames = string(S.Nodes.Name);

    nsteps = (numel(indvNames)*2)+1; % failure + recovery + 1
    ODindv = resOpts.ODMatrix.indv; % extract OD matrices from resOpts struct
    ODNoN = resOpts.ODMatrix.NoN;    

    [isOnSsIndv, isOnSsNoN] = deal(ones(size(ODindv,1), nsteps)); % preallocate
    [isOnGsIndv, isOnGsNoN] = deal(ones(size(ODNoN,1), nsteps));

    for i = 2:numel(indvNames)+1 % remove ones one at a time in sequence
        tormIi = string(indvNames(i-1)); % node names to remove in sequence
        tormNi = string(NoNNames(i-1));
        isOnSsIndv(:,i) = isOnSsIndv(:,i-1) - double(SNames == tormIi);
        isOnSsNoN(:,i)  = isOnSsNoN(:,i-1)  - double(SNames == tormNi);
        isOnGsNoN(:,i)  = isOnGsNoN(:,i-1)  - double(GNames == tormNi);
        isOnGsIndv(:,i) = isOnGsIndv(:,i-1) - double(GNames == tormIi);
    end

    % Restorations, in the same orders
    numNodes = numel(indvNames); 
    for i = 1:numNodes
        toaddIi = string(indvNames(i)); % names of nodes to add back to networks
        toaddNi = string(NoNNames(i));
        isOnSsIndv(:,i+1+numNodes) = isOnSsIndv(:,i+numNodes) + double(SNames == toaddIi);
        isOnSsNoN(:,i+1+numNodes)  = isOnSsNoN(:,i+numNodes)  + double(SNames == toaddNi);
        isOnGsIndv(:,i+1+numNodes) = isOnGsIndv(:,i+numNodes) + double(GNames == toaddIi);
        isOnGsNoN(:,i+1+numNodes)  = isOnGsNoN(:,i+numNodes)  + double(GNames == toaddNi);
    end

end

% Parameters of the performance functions. numNodes, the node count of the
% intact graph, is the denominator of efficiency at every state.
% networkEfficiency.m reads the trips from ODMatrix.indv, which on G are
% the corridor's (ODMatrix.NoN).
paramsS = struct;
paramsG = struct;
paramsS.G = S;
paramsS.numNodes = height(paramsS.G.Nodes);
paramsS.isWeighted = true;
paramsG.G = G;
paramsG.numNodes = height(G.Nodes);
paramsG.isWeighted = true;
paramsS.resOpts = resOpts;
paramsG.resOpts = resOpts;
if isfield(paramsG.resOpts, "ODMatrix")
    paramsG.resOpts.ODMatrix.indv = paramsG.resOpts.ODMatrix.NoN;
end
% One row per function and one column per state; one parameter struct per
% sequence (G or S, connected or isolated order)
[effGsNoN, effGsIndv, effSsNoN, effSsIndv] = deal(zeros(nFuns, numel(GsNoN)));
[paramsGsN, paramsGsI] = deal(paramsG);
[paramsSsI, paramsSsN] = deal(paramsS);

% Weighted efficiency only: the trips of each scope
if resOpts.weightByRshpTF
    paramsGsN.resOpts.ODMatrix.indv = ODNoN;
    paramsGsI.resOpts.ODMatrix.indv = ODNoN;
    paramsSsI.resOpts.ODMatrix.indv = ODindv;
    paramsSsN.resOpts.ODMatrix.indv = ODindv;
end

% Every function on every state of the four sequences; y marks every node
% of the state as working
for j = 1:size(effGsNoN, 2)
    yG = ones(height(GsNoN{j}.Nodes),1);
    yS = ones(height(SsNoN{j}.Nodes),1);
    paramsGsN.G = GsNoN{j};
    paramsGsI.G = GsIndv{j};
    paramsSsN.G = SsNoN{j};
    paramsSsI.G = SsIndv{j};

    % Weighted efficiency only: the stations present at state j
    if resOpts.weightByRshpTF
        paramsGsN.resOpts.ODMatrix.activeNodeIndices = isOnGsNoN(:,j);
        paramsGsI.resOpts.ODMatrix.activeNodeIndices = isOnGsIndv(:,j);
        paramsSsN.resOpts.ODMatrix.activeNodeIndices = isOnSsNoN(:,j);
        paramsSsI.resOpts.ODMatrix.activeNodeIndices = isOnSsIndv(:,j);
    end

    for f = 1:nFuns
        effGsNoN(f, j) = perfFuns{f}(yG, paramsGsN);
        effGsIndv(f, j) = perfFuns{f}(yG, paramsGsI);
        effSsNoN(f, j) = perfFuns{f}(yS, paramsSsN);
        effSsIndv(f, j) = perfFuns{f}(yS, paramsSsI);
    end
end

resNorm = @(x) x./(x(:, 1)); % each row by its value at the intact state
effGsNoN = resNorm(effGsNoN);
effSsNoN = resNorm(effSsNoN);
effSsIndv = resNorm(effSsIndv);
effGsIndv = resNorm(effGsIndv);

end