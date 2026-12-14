function [T, edgeFlow, info] = gravityMdl(G, dCon, assignEdges, rshp)
%GRAVITYMDL  Gravity-model trips on a station graph, with optional link flows.
%
%   [T, edgeFlow, info] = GRAVITYMDL(G) synthesizes station-to-station trips
%   on the undirected graph G: productions = attractions = G.Nodes.rshp,
%   power-law deterrence f(d) = d^-1.5 on the shortest-path distances
%   d = distances(G) (edge weights G.Edges.Weight), and one global factor K
%   so that sum(T) = sum(P) (the unconstrained model).
%   [T, edgeFlow, info] = GRAVITYMDL(G, dCon) with dCon true balances the
%   trips doubly (Furness/IPF), T_ij = a_i * b_j * P_i * A_j * f(d_ij) with
%   row sums P and column sums A, to a tolerance of 1e-8 in at most 30,000
%   iterations: the Rev1 setting (bosWashMain.m Sections 3 and 6;
%   rev1ConnectedMetrics.m).
%   [T, edgeFlow, info] = GRAVITYMDL(G, dCon, assignEdges) with assignEdges
%   true also assigns the trips all-or-nothing to shortest paths and
%   returns the link flows edgeFlow.
%   [T, edgeFlow, info] = GRAVITYMDL(G, dCon, assignEdges, rshp) takes the
%   ridership rshp in place of G.Nodes.rshp (Rev1 Section 6: a layer's own
%   ridership column, NaN set to 1).
%
%   This is the Rev1 entry point. Since tracker row 18 the trips come from
%   gravityOD.m, the NEC's one gravity solver, whose code is this
%   function's former OD block line for line; this function adds
%   distances(G) and the edge assignment, and its results are unchanged
%   (decision D32, tier 1).
%
% INPUTS
%   G            undirected MATLAB graph with G.Edges.Weight (link costs)
%                and, unless rshp is given, G.Nodes.rshp (annual ons/offs
%                per station)
%   dCon         logical: true = doubly constrained; false or [] (default)
%                = unconstrained, one global factor K
%   assignEdges  logical: true = compute edgeFlow; false or [] (default) =
%                no edge assignment
%   rshp         n-by-1 ridership; [] or absent: G.Nodes.rshp. NaN entries
%                count as 0 (gravityOD.m)
%
% OUTPUTS
%   T         n-by-n OD matrix, T(i,j) = trips from i to j; diag(T) = 0,
%             unreachable pairs (d = Inf) 0, no symmetry enforced
%             (T(i,j) ~= T(j,i) allowed)
%   edgeFlow  m-by-1 link flows: every trip counted on each link of the
%             shortest path assigned to it, both directions together; []
%             when assignEdges is false
%   info      gravityOD.m's struct: alpha, model, dCon, K, totalTrips,
%             iters, converged, rowL1Err, colL1Err, form, scale,
%             betaPerDistance
%   Without positive ridership (or with no station), T = zeros(n),
%   edgeFlow = zeros(m,1) even when assignEdges is false, and info holds
%   only alpha (NaN), model, dCon, totalTrips (0), K (NaN) and converged
%   (true).
%
%   An assert stops the call (no error identifier) when G is not a graph,
%   lacks G.Edges.Weight, or lacks G.Nodes.rshp when rshp is not passed;
%   an error names any EndNodes not found in G.Nodes.Name.
%
% EDGE ASSIGNMENT
%   For each origin s, every reachable station v takes as its parent a
%   neighbour u with d(s,u) + w(u,v) = d(s,v), to within 1e-12 times the
%   largest finite distance: the one nearest s if several, and failing
%   any, the neighbour closest to that equality. The trips from s are then
%   passed from the farthest stations towards s along the parent links, so
%   each link carries the trips from s to every station beyond it. The
%   work is O(n*(n + m)) (one shortest-path tree per origin).
%
% See also GRAVITYOD, TRIPDEMAND, REV1CONNECTEDMETRICS, RWBC.

% ------------------------ argument checking ------------------------
if nargin < 2 || isempty(dCon)
    dCon = false;
end
if nargin < 3 || isempty(assignEdges)
    assignEdges = false;
end

assert(isa(G,'graph'), 'G must be a MATLAB graph (undirected).');
if nargin < 4
    assert(ismember('rshp',   G.Nodes.Properties.VariableNames), ...
        'G.Nodes.rshp (ridership) is required.');
end
assert(ismember('Weight', G.Edges.Properties.VariableNames), ...
    'G.Edges.Weight (edge distance) is required.');

n = numnodes(G);
m = numedges(G);
if nargin < 4 || isempty(rshp)
    P = double(G.Nodes.rshp(:)); % productions
else
    P = double(rshp);
end
totalP = sum(P); % attractions equal productions (gravityOD.m)
% No demand: no trips and zero link flows (Rev1's early return)
if totalP <= 0 || n == 0
    T = zeros(n); edgeFlow = zeros(m,1);
    info = struct('alpha',NaN,'model','gravity-power','dCon',dCon, ...
        'totalTrips',0,'K',NaN,'converged',true);
    return
end

% ------------------------ distances and trips ----------------------
% All-pairs shortest-path distances using edge weights
% (distances(G) uses G.Edges.Weight). The trips come from gravityOD.m, the
% NEC's one gravity solver (Rev2, tracker row 18), whose code is this
% function's former OD block line for line: power-law deterrence d^-1.5,
% doubly constrained Furness/IPF balancing with tolerance 1e-8 and at most
% 30,000 iterations, or one global scale factor when dCon is false.
D = distances(G);
[T, info] = gravityOD(D, P, dCon);

if ~assignEdges % no edge assignment requested
    edgeFlow = [];
    return
end

% Map undirected edge (u,v) -> edge index
ends = G.Edges.EndNodes; % m-by-2
if iscell(ends) || isstring(ends)
    % Require a Name column to map names -> indices
    assert(ismember('Name', G.Nodes.Properties.VariableNames), ...
        ['G.Nodes.Name is required to map EndNodes names to indices. ' ...
        'Add a unique Name for each node.']);

    nodeNames = string(G.Nodes.Name);
    endNames  = string(ends);

    [tfI, I] = ismember(endNames(:,1), nodeNames);
    [tfJ, J] = ismember(endNames(:,2), nodeNames);

    if ~all(tfI & tfJ)
        missing = unique([endNames(~tfI,1); endNames(~tfJ,2)]);
        error('EndNodes contain unknown names not found in G.Nodes.Name: %s', ...
            strjoin(cellstr(missing), ', '));
    end

    I = double(I); J = double(J);
else
    % Numeric indices
    I = ends(:,1); J = ends(:,2);
end

% EIdx(u,v) = EIdx(v,u) = index of the link u-v (sparse would add the
% indices of parallel links; the NEC graphs have none)
EIdx = sparse([I; J], [J; I], [(1:m)'; (1:m)'], n, n);

% Precompute distance tolerance for parent selection (to handle fp error)
Dfin = D(isfinite(D) & D>0);
if isempty(Dfin)
    distTol = 1e-12;
else
    distTol = 1e-12 * max(Dfin);
end

edgeFlow = zeros(m,1);

% For efficiency, reuse D for each origin s (single-source tree logic)
% Aggregate flows on shortest-path tree from s using subtree summation.
for s = 1:n
    d = D(s,:).';
    % Never true, since d(s) = D(s,s) = 0 (kept from Rev1); an isolated
    % origin is handled below, where every other station is unreachable.
    if ~isfinite(d(s))
        continue
    end

    % Build parent for each node using distance optimality:
    % parent(v) is neighbor u of v s.t. d(u) + w(u,v) == d(v) (within tol),
    % with preference for neighbor closer to s.
    parent = zeros(n,1); parent(s) = s;
    for v = 1:n
        if v == s || ~isfinite(d(v)), continue; end
        nbrs = neighbors(G, v);
        if isempty(nbrs), continue; end
        eids = findedge(G, v*ones(numel(nbrs),1), nbrs);
        w    = G.Edges.Weight(eids);
        cand = abs(d(nbrs) + w - d(v)) <= distTol & (d(nbrs) < d(v) + distTol);
        if any(cand)
            % choose the neighbor with smallest d (closer to s)
            nbrs_c = nbrs(cand);
            [~,k]  = min(d(nbrs_c));
            parent(v) = nbrs_c(k);
        else
            % if no candidate (rare due to numeric issues), pick the best approx
            [~,k] = min(abs(d(nbrs) + w - d(v)));
            parent(v) = nbrs(k);
        end
    end

    % Subtree aggregation: start with flows from s to each destination v
    subflow = T(s,:).';
    subflow(~isfinite(d)) = 0; % unreachable
    subflow(s) = 0;

    % Process nodes in decreasing distance from s (leaves to root)
    [~, ord] = sort(d, 'descend');
    for kk = 1:n
        v = ord(kk);
        if v == s || parent(v) == 0 || ~isfinite(d(v)), continue; end
        f = subflow(v);
        if f == 0, continue; end
        eid = EIdx(v, parent(v));

        if eid ~= 0
            edgeFlow(eid) = edgeFlow(eid) + f;
        end

        subflow(parent(v)) = subflow(parent(v)) + f;
    end

end

end
