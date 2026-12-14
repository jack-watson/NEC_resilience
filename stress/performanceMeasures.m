function [funs, labels, needs] = performanceMeasures(names, representation)
%PERFORMANCEMEASURES  Performance functions of the stress tests, by name.
%
%   [funs, labels] = PERFORMANCEMEASURES(names) returns, for each name in
%   the string array names, a function handle funs{i} = @(y, pms) ... in
%   the form seqFailRecovNEC.m calls it, with pms.G the graph of the
%   current step and pms.numNodes the station count of the intact graph,
%   and a display label labels(i):
%     "efficiency"     global efficiency, networkEfficiency(y, pms): the sum
%                      of 1/d_ij over ordered pairs of the step's stations,
%                      divided by N0*(N0-1) of the intact graph   ("Efficiency")
%     "gcc"            stations in the largest connected component of
%                      pms.G, 0 for an empty graph                ("GCC")
%     "accessibility"  demand-weighted accessibility (comment 6;
%                      tracker row 28), from raw trips: the sum of T_ij/d_ij
%                      over ordered pairs of the step's stations, with T the
%                      scope's gravity trips (pms.T, rows and columns in the
%                      node order of the intact graph, pms.present the nodes
%                      still present). It returns four values: the total
%                      A and, when pms.own marks the stations of the layer
%                      under test (the corridor scope), its parts over the
%                      trips with both ends in the layer (own), one end
%                      (cross) and neither (other), so that own + cross +
%                      other = A up to rounding. On a layer subgraph pms.own
%                      is empty: every trip is the layer's own, and the
%                      three parts are NaN.                       ("Accessibility")
%   These are the measures of the station graph G and of the layer
%   subgraphs S{k}, which the state engine of runStressTests.m evaluates
%   (and the PEG engine on S{k}). Rev1's engine (seqFailRecovNEC.m)
%   evaluates only efficiency and gcc.
%   The stress tests divide each curve by its value at the intact state;
%   the three parts of accessibility are divided by the intact total
%   A_G(0) instead, so that they add up to the corridor curve.
%
%   [funs, labels, needs] = PERFORMANCEMEASURES(names, "PEG") returns the
%   same measures at station level on the platform-expanded graph, for the
%   corridor scope of the PEG engine (stressTestPEG.m; tracker rows 24-25).
%   Each function takes pms with the state's station distances pms.D (the
%   stations still present, pms.stations, in station order), the component
%   of each pms.comp, and pms.numNodes = N0:
%     "efficiency"     the sum of 1/d_ij over ordered pairs of present
%                      stations, divided by N0*(N0-1), with the arithmetic
%                      of networkEfficiency.m (unreachable pairs and pairs
%                      at zero distance count 0), so that the same station
%                      distances give the same value bit for bit
%     "gcc"            present stations in the largest component; a
%                      station counts once, however many platforms remain
%     "accessibility"  the sum of T_ij/d_ij(tau) over ordered pairs of
%                      present stations, with T the run's corridor trips
%                      (pms.T, N0-by-N0) and pms.own the stations of the
%                      layer under test: four values, as above. Under
%                      layer-only removal a station stays while any of its
%                      platforms does, and so do its trips.
%   needs says what the functions read:
%     distances   station distances (efficiency, accessibility)
%     components  station components (gcc)
%     trips       the scope's trips and the layer's stations (accessibility)
%     width       1-by-F, the values each function returns (4 for
%                 accessibility, 1 otherwise), so the engines know the rows
%                 of each measure
%   For "G" distances and components are false (each function computes
%   what it needs from pms.G); trips and width are set as for "PEG".
%
%   Both representations compute accessibility with accessibilitySums.m.
%   The trips are the run's baseline trips of the intact network: they are
%   not re-balanced as stations fail, and they are the gravity model's raw
%   trips, never the rescaled flows of networkEfficiency.m's weightByRshpTF
%   branch.
%
%   "gcc" is Rev1's gcc_size.m without its type checks, whose isa tests
%   take class names and are never true; on the calls the stress tests
%   make (a struct of parameters with the graph in pms.G) it returns the
%   same value (tracker row 20; gcc_size.m, kept in tests/testStressTests.m
%   as the reference, D48).
%
%   An unknown name is the error performanceMeasures:unknown, an unknown
%   representation performanceMeasures:representation.
%
%   Example
%       [f, lbl] = performanceMeasures(["efficiency" "gcc"]);
%       pms = struct("G", G, "numNodes", numnodes(G), "isWeighted", true, ...
%           "resOpts", struct("weightByRshpTF", false));
%       f{1}(ones(numnodes(G), 1), pms)   % efficiency of G
%
% See also RUNSTRESSTESTS, STRESSTESTPEG, SEQFAILRECOVNEC, NETWORKEFFICIENCY,
%          ACCESSIBILITYSUMS, ACCESSIBILITYDECOMPOSITION.

% The representation: "G" (the default) or "PEG"
if nargin < 2 || isempty(representation)
    representation = "G";
end
representation = string(representation);
if ~ismember(representation, ["G", "PEG"])
    error("performanceMeasures:representation", ...
        "Unknown representation ""%s""; use ""G"" or ""PEG"".", representation);
end
peg = representation == "PEG";

% One function, label and width per name; needs collects what the PEG
% engine computes for the functions
names = string(names);
funs = cell(1, numel(names));
labels = strings(1, numel(names));
needs = struct("distances", false, "components", false, "trips", false, ...
    "width", ones(1, numel(names)));
for i = 1:numel(names)
    switch names(i)
        case "efficiency"
            if peg
                funs{i} = @(~, pms) local_pegEfficiency(pms);
                needs.distances = true;
            else
                funs{i} = @(y, pms) networkEfficiency(y, pms);
            end
            labels(i) = "Efficiency";
        case "gcc"
            if peg
                funs{i} = @(~, pms) local_pegGcc(pms);
                needs.components = true;
            else
                funs{i} = @(y, pms) local_gcc(y, pms);
            end
            labels(i) = "GCC";
        case "accessibility"
            if peg
                funs{i} = @(~, pms) accessibilitySums(pms.D, pms.stations, pms.T, pms.own);
                needs.distances = true;
            else
                funs{i} = @(~, pms) accessibilitySums(distances(pms.G), pms.present, pms.T, pms.own);
            end
            needs.trips = true;
            needs.width(i) = 4;
            labels(i) = "Accessibility";
        otherwise
            error("performanceMeasures:unknown", ...
                "Unknown performance measure ""%s""; use ""efficiency"", ""gcc"" or ""accessibility"".", names(i));
    end
end
end


function v = local_gcc(~, pms)
%LOCAL_GCC  Number of stations in the largest connected component of pms.G.
%   The node states (first input) are not used; an empty graph gives 0, as
%   in gcc_size.m.
G = pms.G;
if numnodes(G) == 0
    v = 0;
    return
end
[~, binSizes] = conncomp(G);
v = max(binSizes);
end


function E = local_pegEfficiency(pms)
%LOCAL_PEGEFFICIENCY  Station-level efficiency from the station distances of
%   a PEG state, with networkEfficiency.m's arithmetic: the same matrix of
%   inverse distances (0 on the diagonal, for unreachable pairs and for
%   pairs at zero distance), summed as sum(invD(:)), over N0*(N0-1).
%   pms holds D (n-by-n, the present stations) and numNodes (N0).
n = size(pms.D, 1);
if n < 2                      % fewer than two stations: efficiency 0
    E = 0;
    return
end
N = pms.numNodes;
invD = 1 ./ pms.D;            % unreachable pairs: 1/Inf = 0
invD(1:n + 1:end) = 0;        % no self-pairs
invD(isinf(invD)) = 0;        % pairs at zero distance, as networkEfficiency.m
E = sum(invD(:)) / (N * (N - 1));
end


function v = local_pegGcc(pms)
%LOCAL_PEGGCC  Stations present in the largest component of a PEG state.
%   pms.comp is the component of each present station (stressTestPEG.m);
%   with no station present the value is 0.
if isempty(pms.comp)
    v = 0;
    return
end
v = max(accumarray(pms.comp(:), 1));
end
