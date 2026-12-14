function [runSummary, tripLengthTbl, systemShareTbl, out] = gravityMdlSensitivity(G, varargin)
%GRAVITYMDLSENSITIVITY  Rev1 gravity sweep: trips and first-stage diagnostics for a grid of distance-decay models.
%
%   [runSummary, tripLengthTbl, systemShareTbl, out] = GRAVITYMDLSENSITIVITY(G)
%   solves the gravity model of gravityMdl.m on the graph G for every
%   deterrence form and every value of the decay parameter theta,
%     power        f(d_ij) = d_ij^(-theta), the model of the analysis
%                  (theta = 1.5)
%     exponential  f(d_ij) = exp(-theta*d_ij/d0)
%   by default at the 11 values 0.5:0.25:3.0, 22 runs, with productions =
%   attractions = G.Nodes.rshp, doubly constrained by Furness/IPF
%   balancing. The scale d0 is by default the median positive finite
%   off-diagonal distance, so that theta is dimensionless and the two
%   forms are comparable; the exponential rate is beta = theta/d0. Each
%   run reports the first-stage diagnostics: demand conservation, the row
%   (production) and column (attraction) residuals, the trip-length
%   distribution (trip-weighted mean and quantiles, binned shares and their
%   distance from the baseline run's) and the shares of trips within and
%   across rail systems.
%
%   This is the first stage of the Rev1 gravity-model sensitivity analysis
%   (bosWashSensitivity.m; Supplementary Tables 3-4, Figs. 5-7), and
%   gravityResilienceSensitivity.m calls it for the corridor and for each
%   layer. The experiment runner's gravity configurations
%   (NEC_runExperiments.m; tracker row 35) use gravityOD.m and
%   gravityDiagnostics.m instead, which reproduce the solver and the
%   diagnostics below bit for bit (tests/testExperimentRunner.m). This file
%   stays until output functions draw Supplementary Figs. 5-7 (D48).
%
%   ___ = GRAVITYMDLSENSITIVITY(G, Name, Value, ...) sets the options
%   below.
%
% INPUT
%   G  undirected graph with
%        G.Nodes.rshp    station ridership: the productions P and the
%                        attractions A; finite, nonnegative, positive sum
%        G.Edges.Weight  edge cost; the OD distances are distances(G)
%      and, for the system shares, layer lists (G.Nodes.layers) or a
%      system variable (SystemVar).
%
% NAME-VALUE OPTIONS  [default]
%   ThetaGrid          [0.5:0.25:3.0] positive finite values of theta
%   DeterrenceModels   [["power" "exponential"]] "power" and/or
%                      "exponential" (any case); the runs take the forms in
%                      this order, theta varying fastest
%   DoublyConstrained  [true] Furness/IPF balancing to both P and A; false
%                      scales one factor K so that sum(T) = sum(P)
%   AssignEdges        [false] all-or-nothing assignment of each run's
%                      trips to the edges of shortest paths (slow); kept in
%                      out.edgeFlow with StoreEdgeFlows
%   SystemVar          [""] node variable of the station labels for the
%                      within/cross-system shares. "" detects one: for a
%                      graph with layer lists (graphs from 24 Oct 2026),
%                      the layer key of a station in one layer and
%                      "Multiple systems" for any other (the 15 layers of
%                      splitByLayers.m; tracker row 19); otherwise the
%                      first of 15 usual names found in G.Nodes ("system"
%                      on the Rev1 graph); none: the shares are NaN, with
%                      a warning
%   ExpDistanceScale   [median positive finite off-diagonal distance] d0
%   TripLengthEdges    [30 equal bins from 0 to the largest positive finite
%                      distance] bin edges of the trip-length distribution;
%                      repeated values are dropped, and the rest must
%                      increase
%   Tolerance          [1e-8] balancing stops when the largest row and
%                      column errors relative to max(1, sum(P)) are below it
%   MaxIter            [30000] most balancing iterations
%   BaselineTheta      [1.5] the baseline run is the power-law run with
%                      theta closest to it, or the closest run of any form
%                      if no power law is run
%   StoreODMatrices    [false] keep each run's trips in out.T
%   StoreEdgeFlows     [false] keep each run's edge flows in out.edgeFlow
%   MakePlots          [true] draw the three diagnostic figures
%   SaveFigures        [false] with MakePlots, write each figure to
%                      FigureDir as gravity_sensitivity_NN.png and .fig
%   FigureDir          [pwd at the call] folder of the figures, created if
%                      absent
%   OutputMatFile      [""] if not empty, a .mat file (-v7.3) for the four
%                      outputs
%
% OUTPUT
%   runSummary      table, one row per run (runID 1, 2, ...): runID,
%                   deterrence, theta, betaPerDistance (theta/d0; NaN for
%                   the power law), expDistanceScale (d0, every run),
%                   doublyConstrained, converged, iters, K (NaN when doubly
%                   constrained), totalDemand, totalTrips, demandAbsErr,
%                   demandRelErr, rowL1Err, colL1Err, rowRelL1Err,
%                   colRelL1Err, maxRowAbsErr, maxColAbsErr, rmseRowErr,
%                   rmseColErr, meanTripLength, p10TripLength,
%                   p50TripLength, p90TripLength, withinSystemFlow,
%                   crossSystemFlow, withinSystemShare, crossSystemShare,
%                   edgeAssignmentComputed, and the distance of the run's
%                   binned trip-length shares from the baseline's:
%                   tldL1FromBaseline (sum of absolute differences) and
%                   tldKSFromBaseline (largest absolute difference of the
%                   cumulative shares)
%   tripLengthTbl   table, one row per run and bin: runID, deterrence,
%                   theta, binLow, binHigh, binMid, tripFlow, tripShare
%   systemShareTbl  table, one row per run: runID, deterrence, theta,
%                   withinSystemFlow, crossSystemFlow, withinSystemShare,
%                   crossSystemShare
%   out             struct: options (as parsed), thetaGrid,
%                   deterrenceModels, expDistanceScale (d0),
%                   tripLengthEdges, systemVar, nNodes, nEdges,
%                   totalDemand, zeroCostPairs, baseline (runID,
%                   deterrence, theta, tripLengthShare); T and edgeFlow,
%                   nRuns-by-1 cells, with StoreODMatrices and
%                   StoreEdgeFlows; figHandles with MakePlots
%
%   Distances, trip lengths and d0 are in the units of G.Edges.Weight. The
%   diagnostics cover the ordered pairs of distinct stations at a finite
%   distance; a pair at zero distance gets no trips (a warning; counted in
%   out.zeroCostPairs). Two stations with equal labels count as one system
%   (Rev1's rule), so two interchanges ("Multiple systems") do too;
%   crossSystemShare.m reports this rule beside the shared-layer rule
%   (D21).
%
%   Errors (assertions): G without nodes, rshp or Weight; rshp not finite
%   and nonnegative, or summing to zero; no positive finite distance;
%   forms other than "power" and "exponential"; TripLengthEdges with fewer
%   than two values or not increasing; a SystemVar that G.Nodes lacks.
%
% EXAMPLE
%   G = loadNetwork(necConfig("rev2").graphFile).Ghav;   % as bosWashSensitivity.m
%   [runSummary, tripLengthTbl, systemShareTbl] = GRAVITYMDLSENSITIVITY(G, MakePlots=false);
%
% REFERENCES
%   Wilson, A. G. (1967). A statistical theory of spatial distribution models.
%       Transportation Research, 1(3), 253-269. doi:10.1016/0041-1647(67)90035-4
%   Wilson, A. G. (1971). A family of spatial interaction models, and associated
%       developments. Environment and Planning A, 3(1), 1-32.
%   Furness, K. P. (1965). Time function iteration. Traffic Engineering and
%       Control, 7(7), 458-460.
%   Sinkhorn, R., & Knopp, P. (1967). Concerning nonnegative matrices and doubly
%       stochastic matrices. Pacific Journal of Mathematics, 21(2), 343-348.
%   Saltelli, A. et al. (2008). Global Sensitivity Analysis: The Primer. Wiley.
%   Chen, Y. (2015). The distance-decay function of geographical gravity model:
%       power law or exponential law? Chaos, Solitons & Fractals, 77, 174-189.
%
% See also GRAVITYRESILIENCESENSITIVITY, GRAVITYOD, GRAVITYDIAGNOSTICS,
%          GRAVITYSWEEPTABLE, TRIPDEMAND, CROSSSYSTEMSHARE, GRAVITYMDL.

% ----------------------------- inputs ------------------------------
p = inputParser;
p.addRequired('G', @(x) isa(x, 'graph'));
p.addParameter('ThetaGrid', 0.5:0.25:3.0, @(x) isnumeric(x) && isvector(x) && all(isfinite(x(:))) && all(x(:) > 0));
p.addParameter('DeterrenceModels', ["power", "exponential"]);
p.addParameter('DoublyConstrained', true, @(x) islogical(x) && isscalar(x));
p.addParameter('AssignEdges', false, @(x) islogical(x) && isscalar(x));
p.addParameter('SystemVar', "");
p.addParameter('ExpDistanceScale', [], @(x) isempty(x) || (isnumeric(x) && isscalar(x) && isfinite(x) && x > 0));
p.addParameter('TripLengthEdges', [], @(x) isempty(x) || (isnumeric(x) && isvector(x) && numel(x) >= 2 && all(isfinite(x(:)))));
p.addParameter('Tolerance', 1e-8, @(x) isnumeric(x) && isscalar(x) && x > 0);
p.addParameter('MaxIter', 30000, @(x) isnumeric(x) && isscalar(x) && x >= 1);
p.addParameter('BaselineTheta', 1.5, @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0);
p.addParameter('StoreODMatrices', false, @(x) islogical(x) && isscalar(x));
p.addParameter('StoreEdgeFlows', false, @(x) islogical(x) && isscalar(x));
p.addParameter('MakePlots', true, @(x) islogical(x) && isscalar(x));
p.addParameter('SaveFigures', false, @(x) islogical(x) && isscalar(x));
p.addParameter('FigureDir', pwd);
p.addParameter('OutputMatFile', "");
p.parse(G, varargin{:});
opt = p.Results;

% The grid as a column; the forms in lower case, checked against the two
% supported ones.
thetaGrid = double(opt.ThetaGrid(:));
deterrenceModels = lower(string(opt.DeterrenceModels(:))).';
validModels = ["power", "exponential"];
assert(all(ismember(deterrenceModels, validModels)), ...
    'DeterrenceModels must contain only "power" and/or "exponential".');

% Required variables. The productions P and attractions A are both the
% station ridership G.Nodes.rshp, as in gravityMdl.m.
nodeVars = string(G.Nodes.Properties.VariableNames);
edgeVars = string(G.Edges.Properties.VariableNames);
assert(ismember("rshp", nodeVars), 'G.Nodes.rshp is required.');
assert(ismember("Weight", edgeVars), 'G.Edges.Weight is required.');

n = numnodes(G);
m = numedges(G);
P = double(G.Nodes.rshp(:));
A = P;
totalDemand = sum(P);
assert(n > 0, 'G has no nodes.');
assert(numel(P) == n, 'G.Nodes.rshp must have one entry per node.');
assert(all(isfinite(P)) && all(P >= 0), 'G.Nodes.rshp must be finite and nonnegative.');
assert(totalDemand > 0, 'Total demand sum(G.Nodes.rshp) must be positive.');

% All-pairs network distances/costs. MATLAB graph/distances uses G.Edges.Weight.
D = distances(G);
% OD pairs: distinct stations at a finite distance (odMask); those at a
% positive distance (posDistMask, distances dFinite) get a deterrence weight.
diagMask = logical(eye(n));
odMask = isfinite(D) & ~diagMask;
posDistMask = odMask & D > 0;
dFinite = D(posDistMask);
assert(~isempty(dFinite), 'No positive finite off-diagonal distances were found.');

% Scale distance d0 of the exponential form (recorded for every run).
if isempty(opt.ExpDistanceScale)
    d0 = median(dFinite);
else
    d0 = double(opt.ExpDistanceScale);
end

% Trip-length bins: 30 equal bins from 0 to the largest positive finite
% distance, or the given edges.
if isempty(opt.TripLengthEdges)
    maxD = max(dFinite);
    tripLengthEdges = linspace(0, maxD, 31);
else
    tripLengthEdges = unique(double(opt.TripLengthEdges(:)).', 'stable');
    assert(numel(tripLengthEdges) >= 2, 'TripLengthEdges must contain at least two unique values.');
    assert(all(diff(tripLengthEdges) > 0), 'TripLengthEdges must be strictly increasing.');
end
nb = numel(tripLengthEdges) - 1;
binLow = tripLengthEdges(1:end-1).';
binHigh = tripLengthEdges(2:end).';
binMid = 0.5 * (binLow + binHigh);

% The OD pairs in column order, with their distances; pairs at zero
% distance get no deterrence weight and so no trips.
[odI, odJ] = find(odMask);
odDist = D(odMask);
zeroCostPairs = nnz(odMask & D <= 0);
if zeroCostPairs > 0
    warning(['%d finite off-diagonal OD pairs have zero/nonpositive distance. ' ...
        'They are assigned zero deterrence weight to avoid singular flows.'], zeroCostPairs);
end

% Station labels for the within/cross-system shares.
[systemVar, nodeSystem] = resolveSystemVariable(G, string(opt.SystemVar));
hasSystem = strlength(systemVar) > 0;
if ~hasSystem
    warning(['No system/agency node attribute was detected. Within-system and ' ...
        'cross-system shares will be returned as NaN. Supply ''SystemVar'' to enable them.']);
end

% ----------------------------- sweep -------------------------------
% Run records, the two tables (grown run by run) and out.
nRuns = numel(thetaGrid) * numel(deterrenceModels);
runRecords = repmat(emptyRunRecord(), nRuns, 1);
tripLengthTbl = table();
systemShareTbl = table();

out = struct();
out.options = opt;
out.thetaGrid = thetaGrid;
out.deterrenceModels = deterrenceModels;
out.expDistanceScale = d0;
out.tripLengthEdges = tripLengthEdges;
out.systemVar = systemVar;
out.nNodes = n;
out.nEdges = m;
out.totalDemand = totalDemand;
out.zeroCostPairs = zeroCostPairs;
out.baseline = struct();
if opt.StoreODMatrices
    out.T = cell(nRuns, 1);
end
if opt.StoreEdgeFlows
    out.edgeFlow = cell(nRuns, 1);
end

% One run per form and theta, theta varying fastest: deterrence, trips,
% diagnostics and, with AssignEdges, edge flows; then the run's record and
% its rows of the two tables.
runID = 0;
for model = deterrenceModels
    for theta = thetaGrid.'
        runID = runID + 1;
        [F, betaPerDistance] = buildDeterrence(D, posDistMask, model, theta, d0);
        [T, balInfo] = synthesizeGravity(P, A, F, opt.DoublyConstrained, opt.Tolerance, opt.MaxIter);
        metrics = computeDiagnostics(T, P, A, D, odMask, odI, odJ, odDist, ...
            tripLengthEdges, nodeSystem, hasSystem);

        edgeFlow = [];
        if opt.AssignEdges
            edgeFlow = assignAllOrNothing(G, T, D);
        end

        rec = emptyRunRecord();
        rec.runID = runID;
        rec.deterrence = model;
        rec.theta = theta;
        rec.betaPerDistance = betaPerDistance;
        rec.expDistanceScale = d0;
        rec.doublyConstrained = opt.DoublyConstrained;
        rec.converged = balInfo.converged;
        rec.iters = balInfo.iters;
        rec.K = balInfo.K;
        rec.totalDemand = totalDemand;
        rec.totalTrips = metrics.totalTrips;
        rec.demandAbsErr = metrics.demandAbsErr;
        rec.demandRelErr = metrics.demandRelErr;
        rec.rowL1Err = metrics.rowL1Err;
        rec.colL1Err = metrics.colL1Err;
        rec.rowRelL1Err = metrics.rowRelL1Err;
        rec.colRelL1Err = metrics.colRelL1Err;
        rec.maxRowAbsErr = metrics.maxRowAbsErr;
        rec.maxColAbsErr = metrics.maxColAbsErr;
        rec.rmseRowErr = metrics.rmseRowErr;
        rec.rmseColErr = metrics.rmseColErr;
        rec.meanTripLength = metrics.meanTripLength;
        rec.p10TripLength = metrics.p10TripLength;
        rec.p50TripLength = metrics.p50TripLength;
        rec.p90TripLength = metrics.p90TripLength;
        rec.withinSystemFlow = metrics.withinSystemFlow;
        rec.crossSystemFlow = metrics.crossSystemFlow;
        rec.withinSystemShare = metrics.withinSystemShare;
        rec.crossSystemShare = metrics.crossSystemShare;
        rec.edgeAssignmentComputed = opt.AssignEdges;
        runRecords(runID) = rec;

        oneTripTbl = table( ...
            repmat(runID, nb, 1), ...
            repmat(model, nb, 1), ...
            repmat(theta, nb, 1), ...
            binLow, binHigh, binMid, ...
            metrics.tripLengthFlow(:), metrics.tripLengthShare(:), ...
            'VariableNames', {'runID','deterrence','theta','binLow','binHigh','binMid','tripFlow','tripShare'});
        tripLengthTbl = [tripLengthTbl; oneTripTbl]; %#ok<AGROW> one block per run (22)

        oneSysTbl = table(runID, model, theta, metrics.withinSystemFlow, metrics.crossSystemFlow, ...
            metrics.withinSystemShare, metrics.crossSystemShare, ...
            'VariableNames', {'runID','deterrence','theta','withinSystemFlow','crossSystemFlow', ...
            'withinSystemShare','crossSystemShare'});
        systemShareTbl = [systemShareTbl; oneSysTbl]; %#ok<AGROW> one row per run (22)

        if opt.StoreODMatrices
            out.T{runID} = T;
        end
        if opt.StoreEdgeFlows
            out.edgeFlow{runID} = edgeFlow;
        end
    end
end

runSummary = struct2table(runRecords);

% Compare every trip-length distribution with the baseline's: the power-law
% run with theta closest to BaselineTheta (1.5, the hard-coded model of
% gravityMdl.m), or the closest run of any form if no power law was run.
baselineRows = find(runSummary.deterrence == "power");
if isempty(baselineRows)
    baselineRows = 1:height(runSummary);
end
[~, kBase] = min(abs(runSummary.theta(baselineRows) - opt.BaselineTheta));
baselineRunID = runSummary.runID(baselineRows(kBase));
baseShare = tripLengthTbl.tripShare(tripLengthTbl.runID == baselineRunID);
baseCDF = cumsum(baseShare(:));

% L1 distance of each run's binned shares from the baseline's, and the
% largest difference of their cumulative shares (KS-like).
tldL1 = nan(height(runSummary), 1);
tldKS = nan(height(runSummary), 1);
for r = 1:height(runSummary)
    s = tripLengthTbl.tripShare(tripLengthTbl.runID == runSummary.runID(r));
    s = s(:);
    tldL1(r) = sum(abs(s - baseShare(:)));
    tldKS(r) = max(abs(cumsum(s) - baseCDF));
end
runSummary.tldL1FromBaseline = tldL1;
runSummary.tldKSFromBaseline = tldKS;
out.baseline.runID = baselineRunID;
out.baseline.deterrence = runSummary.deterrence(runSummary.runID == baselineRunID);
out.baseline.theta = runSummary.theta(runSummary.runID == baselineRunID);
out.baseline.tripLengthShare = baseShare;

% Figures, written to FigureDir with SaveFigures.
if opt.MakePlots
    figHandles = plotGravitySensitivity(runSummary, tripLengthTbl, systemShareTbl);
    out.figHandles = figHandles;
    if opt.SaveFigures
        figDir = char(opt.FigureDir);
        if ~exist(figDir, 'dir')
            mkdir(figDir);
        end
        for i = 1:numel(figHandles)
            f = figHandles(i);
            pngFile = fullfile(figDir, sprintf('gravity_sensitivity_%02d.png', i));
            figFile = fullfile(figDir, sprintf('gravity_sensitivity_%02d.fig', i));
            saveas(f, pngFile);
            savefig(f, figFile);
        end
    end
end

% Optional .mat file of the four outputs.
if strlength(string(opt.OutputMatFile)) > 0
    save(char(opt.OutputMatFile), 'runSummary', 'tripLengthTbl', 'systemShareTbl', 'out', '-v7.3');
end

end

% =====================================================================
% Local helper functions
% =====================================================================
% tests/testExperimentRunner.m cuts resolveSystemVariable,
% buildDeterrence, synthesizeGravity, computeDiagnostics and
% weightedQuantile out of this file, each from its function line to the
% next line that starts with "function ", and checks gravityOD.m and
% gravityDiagnostics.m against them bit for bit: their function lines and
% statements stay as they are.

function rec = emptyRunRecord()
%EMPTYRUNRECORD  A run record with every field at its placeholder value.
%   rec holds the fields of a runSummary row in column order, each NaN, ""
%   or false, so that repmat preallocates the records and struct2table
%   gives the columns in this order.
rec = struct( ...
    'runID', NaN, ...
    'deterrence', "", ...
    'theta', NaN, ...
    'betaPerDistance', NaN, ...
    'expDistanceScale', NaN, ...
    'doublyConstrained', false, ...
    'converged', false, ...
    'iters', NaN, ...
    'K', NaN, ...
    'totalDemand', NaN, ...
    'totalTrips', NaN, ...
    'demandAbsErr', NaN, ...
    'demandRelErr', NaN, ...
    'rowL1Err', NaN, ...
    'colL1Err', NaN, ...
    'rowRelL1Err', NaN, ...
    'colRelL1Err', NaN, ...
    'maxRowAbsErr', NaN, ...
    'maxColAbsErr', NaN, ...
    'rmseRowErr', NaN, ...
    'rmseColErr', NaN, ...
    'meanTripLength', NaN, ...
    'p10TripLength', NaN, ...
    'p50TripLength', NaN, ...
    'p90TripLength', NaN, ...
    'withinSystemFlow', NaN, ...
    'crossSystemFlow', NaN, ...
    'withinSystemShare', NaN, ...
    'crossSystemShare', NaN, ...
    'edgeAssignmentComputed', false);
end

function [systemVar, nodeSystem] = resolveSystemVariable(G, requestedVar)
%RESOLVESYSTEMVARIABLE  The node variable that labels each station's system, and the labels.
%   requestedVar is the SystemVar option ("" to detect one). systemVar is
%   the variable used ("layers" for a graph with layer lists; "" if none)
%   and nodeSystem the N-by-1 string labels, all "" without a variable.
nodeVars = string(G.Nodes.Properties.VariableNames);
n = numnodes(G);
nodeSystem = strings(n, 1);
systemVar = "";

% A requested variable must exist; otherwise layer lists come first.
if strlength(requestedVar) > 0
    assert(ismember(requestedVar, nodeVars), 'Requested SystemVar "%s" was not found in G.Nodes.', char(requestedVar));
    systemVar = requestedVar;
elseif ismember("layers", nodeVars)
    % Rev2 (tracker row 19): the systems are the 15 layers of splitByLayers.m,
    % so MBTA commuter rail and subway, and SEPTA Regional Rail and Metro,
    % count as different systems, as in the rest of the analysis. A station
    % in one layer is labeled with its layer key, one in several layers
    % "Multiple systems", the label the Rev1 rule gives interchanges. The
    % system field is not read: the Rev1 code below labeled every station
    % whose entry is a cell "Multiple systems", including one-system
    % stations stored as one-element cells (numel(x{:}) counts characters).
    systemVar = "layers";
    keys = cellfun(@(x) unique(string(x(:))), G.Nodes.layers, 'UniformOutput', false);
    one = cellfun(@numel, keys) == 1;
    nodeSystem(one) = vertcat(keys{one});
    nodeSystem(~one) = "Multiple systems";
    return
else
    % Graph without layer lists (the Rev1 graph): the first of these names
    % found in G.Nodes.
    candidates = ["system", "System", "sys", "Sys", "sysAbrv", "systemName", ...
        "SystemName", "agency", "Agency", "operator", "Operator", ...
        "modeSystem", "scaleSys", "rshpSys", "rshp_system"];
    tf = ismember(candidates, nodeVars);
    if any(tf)
        systemVar = candidates(find(tf, 1, 'first'));
    end
end

% No variable: the labels stay "" and the shares are NaN.
if strlength(systemVar) == 0
    return
end

% Labels from the variable's values, by type.
raw = G.Nodes.(char(systemVar));
if iscategorical(raw)
    nodeSystem = string(raw);
elseif iscell(raw)
    % Rev1's code, unchanged: numel(x{:}) counts the characters of a
    % one-element cell, so every cell entry, one-system stations included,
    % becomes "Multiple systems" (crossSystemShare.m, D21).
    isMultiSys = cellfun(@(x) iscell(x) && numel(x{:}) > 1, raw);
    raw(isMultiSys) = deal({"Multiple systems"});
    nodeSystem = string(raw);
elseif isstring(raw)
    nodeSystem = raw;
elseif isnumeric(raw) || islogical(raw)
    nodeSystem = string(raw);
else
    nodeSystem = string(raw);
end
% A column; missing and empty labels become "<missing>".
nodeSystem = reshape(nodeSystem, [], 1);
nodeSystem(ismissing(nodeSystem) | strlength(nodeSystem) == 0) = "<missing>";
end

function [F, betaPerDistance] = buildDeterrence(D, posDistMask, model, theta, d0)
%BUILDDETERRENCE  Deterrence matrix of one model.
%   F(i,j) = D(i,j)^(-theta) for "power" and exp(-(theta/d0)*D(i,j)) for
%   "exponential", on the pairs of posDistMask (distinct stations at a
%   positive finite distance); 0 elsewhere and wherever the value is not
%   finite. betaPerDistance is theta/d0 for the exponential form, NaN for
%   the power law.
F = zeros(size(D));
betaPerDistance = NaN;
switch lower(string(model))
    case "power"
        F(posDistMask) = D(posDistMask) .^ (-theta);
    case "exponential"
        betaPerDistance = theta / d0;
        F(posDistMask) = exp(-betaPerDistance .* D(posDistMask));
    otherwise
        error('Unknown deterrence model: %s', model);
end
F(~isfinite(F)) = 0;
end

function [T, info] = synthesizeGravity(P, A, F, dCon, tol, maxIter)
%SYNTHESIZEGRAVITY  Gravity-model trips T(i,j) = a_i P_i b_j A_j F(i,j).
%   With dCon, Furness/IPF balancing of the factors a and b until the
%   largest row and column errors relative to max(1, sum(P)) are below
%   tol, or for maxIter iterations; without, one factor K scales
%   (P*A').*F to sum(P). diag(T) = 0. info holds converged, iters and K
%   (NaN with dCon).
n = numel(P);
totalP = sum(P);
% Unconstrained: one factor K so that the trips sum to sum(P).
if ~dCon
    base = (P * A.') .* F;
    S = sum(base(:));
    if S <= 0
        T = zeros(n);
        K = 0;
    else
        K = totalP / S;
        T = K * base;
    end
    T(1:n+1:end) = 0;
    info = struct('converged', true, 'iters', 0, 'K', K);
    return
end

% Doubly constrained Furness/IPF balancing. Rows target P; columns target A.
% Each iteration sets a from b, then b from a, then T, and stops once both
% relative errors are below tol.
a = ones(n, 1); %#ok<PREALL> set from b before any use; Rev1 statement kept (D49)
b = ones(n, 1);
posP = P > 0;
posA = A > 0;
T = zeros(n);
converged = false;
iters = 0; %#ok<NASGU> the for loop assigns iters; Rev1 statement kept (D49)

for iters = 1:maxIter
    denomRow = F * (b .* A);
    aNew = zeros(n, 1);
    idx = (denomRow > 0) & posP;
    aNew(idx) = 1 ./ denomRow(idx);
    a = aNew;

    denomCol = F.' * (a .* P);
    bNew = zeros(n, 1);
    idx = (denomCol > 0) & posA;
    bNew(idx) = 1 ./ denomCol(idx);
    b = bNew;

    T = ((a .* P) * (b .* A).') .* F;
    T(1:n+1:end) = 0;

    rowErr = max(abs(sum(T, 2) - P)) / max(1, totalP);
    colErr = max(abs(sum(T, 1).' - A)) / max(1, totalP);
    if max(rowErr, colErr) < tol
        converged = true;
        break
    end
end

info = struct('converged', converged, 'iters', iters, 'K', NaN);
end

function metrics = computeDiagnostics(T, P, A, D, odMask, odI, odJ, odDist, tripLengthEdges, nodeSystem, hasSystem) %#ok<INUSD> D unused; signature kept (D49)
%COMPUTEDIAGNOSTICS  First-stage diagnostics of one run's trips.
%   T the n-by-n trips; P and A the productions and attractions; odMask the
%   pairs of distinct stations at a finite distance, and odI, odJ and
%   odDist their rows, columns and distances in column order;
%   tripLengthEdges the bin edges; nodeSystem the station labels, used if
%   hasSystem. D is not used. metrics holds the runSummary fields from
%   totalTrips to crossSystemShare, and tripLengthFlow and tripLengthShare,
%   one value per bin.
% Demand conservation and the row (production) and column (attraction)
% residuals.
totalDemand = sum(P);
totalTrips = sum(T(:));
rowResidual = sum(T, 2) - P;
colResidual = sum(T, 1).' - A;
% Trips of the OD pairs; the trip lengths count the pairs with trips.
flow = T(odMask);
valid = flow > 0 & isfinite(odDist);
flowValid = flow(valid);
distValid = odDist(valid);

% Trip-weighted mean and 10th, 50th and 90th percentiles of trip length.
if isempty(flowValid) || sum(flowValid) <= 0
    meanTripLength = NaN;
    q = [NaN; NaN; NaN];
else
    meanTripLength = sum(flowValid .* distValid) / sum(flowValid);
    q = weightedQuantile(distValid, flowValid, [0.10; 0.50; 0.90]);
end

% Trip flow and share per bin; lengths outside the edges are not binned.
[~, ~, binIdx] = histcounts(distValid, tripLengthEdges);
nb = numel(tripLengthEdges) - 1;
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

% Within one system: the two stations have the same label (Rev1's rule).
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
    withinSystemFlow = NaN;
    crossSystemFlow = NaN;
    withinSystemShare = NaN;
    crossSystemShare = NaN;
end

metrics = struct();
metrics.totalTrips = totalTrips;
metrics.demandAbsErr = abs(totalTrips - totalDemand);
metrics.demandRelErr = abs(totalTrips - totalDemand) / max(1, totalDemand);
metrics.rowL1Err = norm(rowResidual, 1);
metrics.colL1Err = norm(colResidual, 1);
metrics.rowRelL1Err = norm(rowResidual, 1) / max(1, totalDemand);
metrics.colRelL1Err = norm(colResidual, 1) / max(1, totalDemand);
metrics.maxRowAbsErr = max(abs(rowResidual));
metrics.maxColAbsErr = max(abs(colResidual));
metrics.rmseRowErr = sqrt(mean(rowResidual .^ 2));
metrics.rmseColErr = sqrt(mean(colResidual .^ 2));
metrics.meanTripLength = meanTripLength;
metrics.p10TripLength = q(1);
metrics.p50TripLength = q(2);
metrics.p90TripLength = q(3);
metrics.tripLengthFlow = tripLengthFlow;
metrics.tripLengthShare = tripLengthShare;
metrics.withinSystemFlow = withinSystemFlow;
metrics.crossSystemFlow = crossSystemFlow;
metrics.withinSystemShare = withinSystemShare;
metrics.crossSystemShare = crossSystemShare;
end

function qValues = weightedQuantile(x, w, probs)
%WEIGHTEDQUANTILE  Weighted quantiles of x, by linear interpolation of the cumulative weights.
%   qValues(k) is the value of x at the cumulative weight share probs(k),
%   over the points with finite x and finite positive w; at or below the
%   first share it is the smallest x, at or above the last the largest.
%   NaN if no point remains.
x = x(:);
w = w(:);
probs = probs(:);
% Points with finite values and finite positive weights.
use = isfinite(x) & isfinite(w) & w > 0;
x = x(use);
w = w(use);
if isempty(x)
    qValues = NaN(size(probs));
    return
end
% Sorted by value, with the cumulative weight shares cw.
[xs, ord] = sort(x);
ws = w(ord);
cw = cumsum(ws) ./ sum(ws);

% interp1 needs distinct sample points: where a weight too small to change
% the running sum repeats a value of cw, keep the first point of each run
% of equal values (cw is sorted, so accumarray keeps the positions in order).
if numel(cw) ~= numel(unique(cw))  
    [~,~,idx] = unique(cw);
    idy = 1:numel(cw);
    Z = accumarray(idx(:),idy(:),[],@(n){n});
    dupIdx = cellfun(@(x) x(2:end), Z(cellfun(@(z) numel(z) > 1, Z)), 'UniformOutput', false);
    dupIdx = vertcat(dupIdx{:});
    cw(dupIdx) = [];
    xs(dupIdx) = [];
end

% Interpolated quantiles; probabilities outside [cw(1), cw(end)] take the
% smallest or the largest value.
qValues = interp1(cw, xs, probs, 'linear', 'extrap');
qValues(probs <= cw(1)) = xs(1);
qValues(probs >= cw(end)) = xs(end);

end

function edgeFlow = assignAllOrNothing(G, T, D)
%ASSIGNALLORNOTHING  All-or-nothing assignment of the trips T to the edges of G.
%   For each origin s, every reachable station gets a parent on a shortest
%   path to s: a neighbor whose distance plus the edge weight equals the
%   station's own within 1e-12 of the largest distance (the one closest to
%   s), or else the neighbor closest to that equality. The trips from s are
%   then pushed from the farthest stations inwards along the parents.
%   edgeFlow(e), m-by-1, sums the trips over edge e in both directions and
%   from all origins. D is distances(G). After the assignment of
%   gravityMdl.m.
n = numnodes(G);
m = numedges(G);
ends = G.Edges.EndNodes;

% End nodes as indices; named end nodes through G.Nodes.Name.
if iscell(ends) || isstring(ends) || iscategorical(ends)
    assert(ismember('Name', G.Nodes.Properties.VariableNames), ...
        'G.Nodes.Name is required to map named EndNodes to node indices.');
    nodeNames = string(G.Nodes.Name);
    endNames = string(ends);
    [tfI, I] = ismember(endNames(:, 1), nodeNames);
    [tfJ, J] = ismember(endNames(:, 2), nodeNames);
    if ~all(tfI & tfJ)
        missing = unique([endNames(~tfI, 1); endNames(~tfJ, 2)]);
        error('EndNodes contain unknown names not found in G.Nodes.Name: %s', strjoin(cellstr(missing), ', '));
    end
    I = double(I);
    J = double(J);
else
    I = ends(:, 1);
    J = ends(:, 2);
end

% Edge index of each adjacent pair, both directions, and the tolerance for
% equal distances.
EIdx = sparse([I; J], [J; I], [(1:m)'; (1:m)'], n, n);
Dfin = D(isfinite(D) & D > 0);
if isempty(Dfin)
    distTol = 1e-12;
else
    distTol = 1e-12 * max(Dfin);
end
edgeFlow = zeros(m, 1);

% For each origin: a shortest-path parent for every station, then its trips.
for s = 1:n
    d = D(s, :).';
    if ~isfinite(d(s))
        continue
    end

    % Parent of each reachable station: a neighbor on a shortest path to s.
    parent = zeros(n, 1);
    parent(s) = s;
    for v = 1:n
        if v == s || ~isfinite(d(v))
            continue
        end
        nbrs = neighbors(G, v);
        if isempty(nbrs)
            continue
        end
        eids = findedge(G, v * ones(numel(nbrs), 1), nbrs);
        w = G.Edges.Weight(eids);
        cand = abs(d(nbrs) + w - d(v)) <= distTol & (d(nbrs) < d(v) + distTol);
        if any(cand)
            nbrsC = nbrs(cand);
            [~, k] = min(d(nbrsC));
            parent(v) = nbrsC(k);
        else
            [~, k] = min(abs(d(nbrs) + w - d(v)));
            parent(v) = nbrs(k);
        end
    end

    % From the farthest station inwards: each station's trips, with those of
    % the stations beyond it, cross the edge to its parent.
    subflow = T(s, :).';
    subflow(~isfinite(d)) = 0;
    subflow(s) = 0;
    [~, ord] = sort(d, 'descend');
    for kk = 1:n
        v = ord(kk);
        if v == s || parent(v) == 0 || ~isfinite(d(v))
            continue
        end
        f = subflow(v);
        if f == 0
            continue
        end
        eid = EIdx(v, parent(v));
        if eid ~= 0
            edgeFlow(eid) = edgeFlow(eid) + f;
        end
        subflow(parent(v)) = subflow(parent(v)) + f;
    end
end
end

function figHandles = plotGravitySensitivity(runSummary, tripLengthTbl, systemShareTbl)
%PLOTGRAVITYSENSITIVITY  The sweep's three diagnostic figures, one line per deterrence form.
%   Figure 1 (2-by-2), against theta: demand conservation, relative row and
%   column residuals, mean and median trip length, within- and
%   cross-system shares. Figure 2: the trip-length distribution of every
%   run, one image per form (theta by bin). Figure 3: the L1 and KS-like
%   distances from the baseline distribution. figHandles is 1-by-3.
uModels = unique(runSummary.deterrence, 'stable');
figHandles = gobjects(0);

% Figure 1: four diagnostics against theta.
fig = figure('Name', 'Gravity sensitivity diagnostics', 'Color', 'w');
figHandles(end + 1) = fig;
tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

nexttile;
hold on;
for model = uModels.'
    S = sortrows(runSummary(runSummary.deterrence == model, :), 'theta');
    plot(S.theta, S.demandRelErr, '-o', 'DisplayName', char(model));
end
xlabel('$\theta$', 'Interpreter', 'latex');
ylabel('$|\sum T - \sum P| / \sum P$', 'Interpreter', 'latex');
title('Demand conservation', 'Interpreter', 'none');
grid on;
legend('Location', 'best', 'Interpreter', 'none');

nexttile;
hold on;
for model = uModels.'
    S = sortrows(runSummary(runSummary.deterrence == model, :), 'theta');
    semilogy(S.theta, max(S.rowRelL1Err, eps), '-o', 'DisplayName', model + " row");
    semilogy(S.theta, max(S.colRelL1Err, eps), '--s', 'DisplayName', model + " col");
end
xlabel('$\theta$', 'Interpreter', 'latex');
ylabel('relative L1 residual', 'Interpreter', 'none');
title('Production / attraction consistency', 'Interpreter', 'none');
grid on;
legend('Location', 'best', 'Interpreter', 'none');

nexttile;
hold on;
for model = uModels.'
    S = sortrows(runSummary(runSummary.deterrence == model, :), 'theta');
    plot(S.theta, S.meanTripLength, '-o', 'DisplayName', model + " mean");
    plot(S.theta, S.p50TripLength, '--s', 'DisplayName', model + " median");
end
xlabel('$\theta$', 'Interpreter', 'latex');
ylabel('distance units of G.Edges.Weight', 'Interpreter', 'none');
title('Trip length response', 'Interpreter', 'none');
grid on;
legend('Location', 'best', 'Interpreter', 'none');

nexttile;
hold on;
for model = uModels.'
    S = sortrows(systemShareTbl(systemShareTbl.deterrence == model, :), 'theta');
    plot(S.theta, S.withinSystemShare, '-o', 'DisplayName', model + " within");
    plot(S.theta, S.crossSystemShare, '--s', 'DisplayName', model + " cross");
end
xlabel('$\theta$', 'Interpreter', 'latex');
ylabel('share of OD flow', 'Interpreter', 'none');
title('Within-system vs cross-system', 'Interpreter', 'none');
grid on;
legend('Location', 'best', 'Interpreter', 'none');

% Figure 2: share of trips by bin and theta, one tile per form.
fig = figure('Name', 'Trip length distributions by deterrence model', 'Color', 'w');
figHandles(end + 1) = fig;
tiledlayout(numel(uModels), 1, 'TileSpacing', 'compact', 'Padding', 'compact');
for model = uModels.'
    nexttile;
    rows = tripLengthTbl(tripLengthTbl.deterrence == model, :);
    thetaVals = unique(rows.theta, 'stable');
    binVals = unique(rows.binMid, 'stable');
    M = NaN(numel(thetaVals), numel(binVals));
    for i = 1:numel(thetaVals)
        r = rows(rows.theta == thetaVals(i), :);
        [~, ord] = sort(r.binMid);
        M(i, :) = r.tripShare(ord).';
    end
    imagesc(binVals, thetaVals, M);
    set(gca, 'YDir', 'normal');
    xlabel('OD shortest-path distance', 'Interpreter', 'none');
    ylabel('$\theta$', 'Interpreter', 'latex');
    title(sprintf('%s deterrence: trip length distribution', char(model)), 'Interpreter', 'none');
    cb = colorbar;
    cb.Label.String = 'share of OD flow';
end

% Figure 3: distance of each run's distribution from the baseline's.
fig = figure('Name', 'Trip length distribution change from baseline', 'Color', 'w');
figHandles(end + 1) = fig;
tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

nexttile;
hold on;
for model = uModels.'
    S = sortrows(runSummary(runSummary.deterrence == model, :), 'theta');
    plot(S.theta, S.tldL1FromBaseline, '-o', 'DisplayName', char(model));
end
xlabel('$\theta$', 'Interpreter', 'latex');
ylabel('$L_1$ distance from baseline histogram', 'Interpreter', 'latex');
title('Distributional change: L1', 'Interpreter', 'none');
grid on;
legend('Location', 'best', 'Interpreter', 'none');

nexttile;
hold on;
for model = uModels.'
    S = sortrows(runSummary(runSummary.deterrence == model, :), 'theta');
    plot(S.theta, S.tldKSFromBaseline, '-o', 'DisplayName', char(model));
end
xlabel('$\theta$', 'Interpreter', 'latex');
ylabel('max CDF difference from baseline', 'Interpreter', 'none');
title('Distributional change: KS-like', 'Interpreter', 'none');
grid on;
legend('Location', 'best', 'Interpreter', 'none');
end
