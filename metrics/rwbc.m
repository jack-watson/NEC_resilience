function [bc, info] = rwbc(G, W, useParallel)
%RWBC  Ridership-weighted betweenness centrality of the nodes of a graph.
%
%   bc = RWBC(G, W) is the share of all trips of the OD matrix W whose
%   shortest paths on G pass through each node:
%
%       bc(v) = sum over ordered pairs (s,t), s ~= v ~= t, of
%               W(s,t) * sigma_st(v) / sigma_st, divided by sum(W),
%
%   where sigma_st is the number of shortest s-t paths by the edge costs
%   G.Edges.Weight and sigma_st(v) the number of those that pass through v.
%   Each pair's trips are split equally over its shortest paths, and a node
%   is credited with the trips that pass through it, never with those that
%   start or end there. Path costs that differ by at most tol (METHOD) are
%   equal. The diagonal of W (trips within a node) is ignored, and the
%   trips of pairs with no path count in sum(W) but pass through no node.
%   This is the RWBC station metric: stationMetrics.m calls it, serially,
%   on the corridor graph G with the corridor trips and on each layer S{k}
%   with the layer's own trips.
%
%   bc = RWBC(G, W, useParallel) with useParallel true runs the sources on
%   the workers of a parallel pool (parfor) when the Parallel Computing
%   Toolbox is licensed. The sources' values are then added by one sum, in
%   another order than the serial loop's, so bc can differ from the serial
%   result in the last bits.
%
%   [bc, info] = RWBC(...) also returns diagnostics.
%
% INPUT
%   G            MATLAB graph (an assertion fails otherwise) with edge
%                costs G.Edges.Weight, finite and >= 0; the path counts
%                assume positive costs (the NEC's lie in [1, 2]). Named
%                nodes are mapped through G.Nodes.Name.
%   W            n-by-n trips (passengers) from the row node to the column
%                node, n = numnodes(G); full or sparse, in any unit
%   useParallel  [false] logical, see above
%
% OUTPUT
%   bc    n-by-1 share of all trips whose shortest paths pass through each
%         node; zeros when W holds no trips
%   info  struct: totalPassengers (sum of W off the diagonal), orderedPairs
%         and normalized (both true), usedParallel, tol (NaN when W holds
%         no trips) and notes
%
% METHOD
%   Brandes's accumulation (2001) with pair weights. From each source s, a
%   Dijkstra search with a binary heap settles the nodes in order of
%   distance and counts the shortest paths sigma and the predecessors of
%   every node, two costs within tol = 1e-12 * max(1, max edge cost) *
%   max(1, n) being equal (a rounding margin that grows with path length).
%   The nodes are then taken in reverse order of settling: node w passes
%   (W(s,w) + delta(w)) / sigma(w) per shortest path to its predecessors,
%   so delta(v) collects the trips from s to the nodes beyond v, and v is
%   credited with delta(v); the source is not credited. The adjacency
%   lists are built once, so each source costs one Dijkstra search and one
%   accumulation; with 1,000 to 2,000 nodes, parfor can shorten the run.
%
% See also PEGBRANDES, PEGSTATIONCENTRALITY, STATIONMETRICS, CENTRALITY.

% Inputs. The first assertion's condition reduces to isa(G, 'graph'): an
% undirected graph object passes, a digraph does not.
if nargin < 3 || isempty(useParallel), useParallel = false; end
assert(isa(G,'graph') && ~issymmetric(adjacency(G)) || isa(G,'graph'), ...
    'G must be a MATLAB graph.');
assert(ismember('Weight', G.Edges.Properties.VariableNames), ...
    'G.Edges.Weight is required (nonnegative costs).');

n = numnodes(G);
% W: n-by-n, as a sparse double matrix without its diagonal (trips within
% a node are ignored).
assert(all(size(W) == [n, n]), 'W must be n-by-n where n = numnodes(G).');
if ~issparse(W), W = sparse(double(W)); else, W = double(W); end
W = W - spdiags(diag(W), 0, n, n);

% Total trips, the denominator of bc; without trips, bc is all zeros.
totalPassengers = full(sum(W(:)));
if totalPassengers <= 0
    bc = zeros(n,1);
    info = struct('totalPassengers',0,'orderedPairs',true,'normalized',true, ...
        'usedParallel',false,'tol',NaN,'notes',"Empty OD; returning zeros.");
    return
end

% Edge list as node indices (named nodes through G.Nodes.Name) and costs.
ends = G.Edges.EndNodes;
if iscell(ends) || isstring(ends)
    % EndNodes are names: map them to node indices
    assert(ismember('Name', G.Nodes.Properties.VariableNames), ...
        'G.Nodes.Name is required when EndNodes are names.');
    [I,J] = mapEndNodesToIdx(G, ends);
else
    I = ends(:,1); J = ends(:,2);
end
w = double(G.Edges.Weight);
assert(all(isfinite(w) & w >= 0), 'Edge weights must be finite and >= 0.');

% Adjacency lists: every edge enters the lists of both its end nodes.
nbrs = cell(n,1); wts = cell(n,1);
% Node degrees: not used, but kept, as every statement of this Rev1 file.
deg = accumarray([I; J], 1, [n,1]);
deg = deg + accumarray([J; I], 1, [n,1]); %#ok<NASGU> (unused; kept from Rev1)
% The lists grow edge by edge, fast enough for a few thousand edges.
for e = 1:numel(w)
    u = I(e); v = J(e); c = w(e);
    nbrs{u} = [nbrs{u}, v]; wts{u} = [wts{u}, c];
    nbrs{v} = [nbrs{v}, u]; wts{v} = [wts{v}, c];
end

% Tie tolerance of the path counts: costs within tol are equal. It grows
% with the largest edge cost and with n, the most edges a path can have.
maxW = max(1, max(w));
tol  = 1e-12 * maxW * max(1, n);  % conservative scale with path length

% Trips through each node, summed over the sources s = 1..n: on the
% workers of a parallel pool, one column per source added by one sum at
% the end, or in this session, source by source.
usedParallel = false;
if useParallel && license('test','Distrib_Computing_Toolbox')
    usedParallel = true;
    % Store per-source contributions, then reduce
    C_parts = zeros(n, n);   % n x n (OK for n ~ 2000; ~32 MB)
    parfor s = 1:n
        omega = full(W(s,:)).';  % trips from s to every node
        C_parts(:,s) = brandes_source_weighted(nbrs, wts, s, omega, tol);
    end
    C = sum(C_parts, 2);
else
    C = zeros(n,1);
    for s = 1:n
        omega = full(W(s,:)).';  % trips from s to every node
        C = C + brandes_source_weighted(nbrs, wts, s, omega, tol);
    end
end

% Share of all trips (the trips of unreachable pairs count in the total).
bc = C / totalPassengers;

% Diagnostics
info = struct();
info.totalPassengers = totalPassengers;
info.orderedPairs    = true;
info.normalized      = true;
info.usedParallel    = usedParallel;
info.tol             = tol;
info.notes           = "Deterministic geodesic; equal split across all shortest paths.";
end


% --------- helper: Brandes accumulation for one source with OD weights ---
function C_s = brandes_source_weighted(nbrs, wts, s, omega, tol)
    %BRANDES_SOURCE_WEIGHTED  Trips from one source through every node.
    %   C_s = BRANDES_SOURCE_WEIGHTED(nbrs, wts, s, omega, tol) runs the
    %   Dijkstra search from node s on the adjacency lists nbrs (n-by-1
    %   cell of neighbour indices) and wts (their edge costs), with costs
    %   within tol tied, and returns the n-by-1 dependencies
    %   C_s(v) = sum over targets t of omega(t) * sigma_st(v) / sigma_st,
    %   where omega(t) = W(s,t) (n-by-1). C_s(s) = 0, and omega(s) has no
    %   effect.
    n = numel(nbrs);
    % Dijkstra search from s: distances dist, path counts sigma and the
    % lists P of shortest-path predecessors (ties within tol).
    infv  = inf;
    dist  = infv(ones(n,1)); dist(s) = 0;
    sigma = zeros(n,1);      sigma(s) = 1;
    P     = cell(n,1);
    Sord  = zeros(n,1); top = 0; % stack of settled nodes (order of finalization)

    % Binary min-heap of tentative distances: node and key are the heap
    % arrays, pos(v) the place of v in them (0: not in the heap).
    heap.pos  = zeros(n,1);     % position in heap (0 = not in heap)
    heap.key  = zeros(n,1);
    heap.node = zeros(n,1);
    heap.size = 0;
    heap = heap_insert(heap, s, 0);

    while heap.size > 0
        [heap, u] = heap_pop(heap);            % settle u (min dist)
        top = top + 1; Sord(top) = u;

        nu = nbrs{u}; wu = wts{u};
        du = dist(u);

        % Relax u's edges: a path shorter by more than tol resets v's count
        % and predecessors; a path within tol of dist(v) adds u's paths.
        for k = 1:numel(nu)
            v = nu(k);  alt = du + wu(k);
            dv = dist(v);
            if alt + tol < dv
                dist(v)  = alt;
                sigma(v) = sigma(u);
                P{v}     = u;                  % reset predecessors
                if heap.pos(v) == 0
                    heap = heap_insert(heap, v, alt);
                else
                    heap = heap_decrease_key(heap, v, alt);
                end
            elseif abs(alt - dv) <= tol
                sigma(v) = sigma(v) + sigma(u);
                P{v}     = [P{v}, u];
            end
        end
    end

    % Accumulation (Brandes, 2001) with the trips omega(w) in place of
    % Brandes's 1 per target, over the settled nodes in reverse order:
    % delta(v) = sum over the w that v precedes of
    %            sigma(v) / sigma(w) * (omega(w) + delta(w)).
    delta = zeros(n,1);
    C_s   = zeros(n,1);

    for ii = top:-1:1
        w = Sord(ii);
        % Never true: every settled node has sigma >= 1, and unreachable
        % nodes are never settled (a Rev1 guard, kept).
        if sigma(w) == 0, continue; end

        coeff = (omega(w) + delta(w)) / sigma(w);
        % push dependencies to predecessors
        preds = P{w};
        for k = 1:numel(preds)
            v = preds(k);
            delta(v) = delta(v) + sigma(v) * coeff;
        end
        if w ~= s
            C_s(w) = C_s(w) + delta(w);  % trips ending at w are not in delta(w)
        end
    end
end


% ---------------------------- binary heap utils --------------------------
function heap = heap_insert(heap, node, key)
    %HEAP_INSERT  Add node with distance key to the heap; restore the order.
    %   heap is the struct of BRANDES_SOURCE_WEIGHTED (pos, key, node, size).
    heap.size = heap.size + 1;
    i = heap.size;
    heap.node(i) = node;
    heap.key(i)  = key;
    heap.pos(node) = i;
    heap = sift_up(heap, i);
end

function heap = heap_decrease_key(heap, node, newkey)
    %HEAP_DECREASE_KEY  Lower node's key to newkey (if smaller) and sift up.
    i = heap.pos(node);
    if newkey < heap.key(i)
        heap.key(i) = newkey;
        heap = sift_up(heap, i);
    end
end

function [heap, node] = heap_pop(heap)
    %HEAP_POP  Remove and return the node with the smallest key.
    node = heap.node(1);
    last = heap.size;
    heap.pos(node) = 0;

    if last == 1
        heap.size = 0;
        return
    end
    heap.node(1) = heap.node(last);
    heap.key(1)  = heap.key(last);
    heap.pos(heap.node(1)) = 1;

    heap.size = last - 1;
    heap = sift_down(heap, 1);
end

function heap = sift_up(heap, i)
    %SIFT_UP  Move entry i up until its parent's key is not larger.
    while i > 1
        p = floor(i/2);
        if heap.key(i) < heap.key(p)
            [heap.node(i), heap.node(p)] = deal(heap.node(p), heap.node(i));
            [heap.key(i),  heap.key(p)]  = deal(heap.key(p),  heap.key(i));
            heap.pos(heap.node(i)) = i;
            heap.pos(heap.node(p)) = p;
            i = p;
        else
            break
        end
    end
end

function heap = sift_down(heap, i)
    %SIFT_DOWN  Move entry i down until no child's key is smaller.
    while true
        l = 2*i; r = l + 1; m = i;
        if l <= heap.size && heap.key(l) < heap.key(m), m = l; end
        if r <= heap.size && heap.key(r) < heap.key(m), m = r; end
        if m ~= i
            [heap.node(i), heap.node(m)] = deal(heap.node(m), heap.node(i));
            [heap.key(i),  heap.key(m)]  = deal(heap.key(m),  heap.key(i));
            heap.pos(heap.node(i)) = i;
            heap.pos(heap.node(m)) = m;
            i = m;
        else
            break
        end
    end
end


% ----------- map EndNodes names to numeric indices (if needed) -----------
function [I,J] = mapEndNodesToIdx(G, ends)
    %MAPENDNODESTOIDX  Node indices of the end nodes of every edge, by name.
    %   [I, J] = MAPENDNODESTOIDX(G, ends) looks up the names in the m-by-2
    %   ends (G.Edges.EndNodes) in G.Nodes.Name and returns the m-by-1
    %   double indices of the first and second end nodes; an unknown name
    %   is an error.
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
end