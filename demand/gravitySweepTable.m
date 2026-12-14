function [runSummary, tripLengthTbl, systemShareTbl] = gravitySweepTable(runs, opts)
%GRAVITYSWEEPTABLE  The gravity sweep's three tables from several gravity runs.
%
%   [runSummary, tripLengthTbl, systemShareTbl] = GRAVITYSWEEPTABLE(runs)
%   assembles, from one element of runs per gravity model, the three tables
%   of the Rev1 sweep (gravityMdlSensitivity.m) in its layout and column
%   order, so that the experiment runner's gravity configurations (tracker
%   rows 35 and 45) give Supplementary Table 3 and the S4.1 numbers:
%     runSummary      one row per run: runID, deterrence, theta,
%                     betaPerDistance, expDistanceScale, doublyConstrained,
%                     converged, iters, K, the demand and residual checks,
%                     the trip-length mean and quantiles, the within- and
%                     cross-system flows and shares (gravityDiagnostics.m),
%                     edgeAssignmentComputed (false), and the distance of
%                     each binned trip-length distribution from the
%                     baseline's: tldL1FromBaseline (sum of absolute share
%                     differences) and tldKSFromBaseline (largest absolute
%                     difference of the cumulative shares), NaN for a run
%                     with another number of bins than the baseline.
%                     runSummary.Properties.UserData.baselineRunID is the
%                     baseline's runID.
%     tripLengthTbl   one row per run and bin: runID, deterrence, theta,
%                     binLow, binHigh, binMid, tripFlow, tripShare
%     systemShareTbl  one row per run: runID, deterrence, theta and the four
%                     within/cross columns
%   expDistanceScale is the run's own d0 (info.scale) where it is finite,
%   and otherwise the median positive distance (diagnostics.scaleMedian),
%   which the sweep wrote for every run; betaPerDistance is NaN where info
%   has no such field.
%   The baseline is the power-law run whose theta is closest to 1.5, as in
%   the sweep (the hard-coded model of gravityMdl.m): the first such run if
%   several are equally close, and the closest run of any form if no run
%   is power law.
%
%   ___ = GRAVITYSWEEPTABLE(runs, BaselineTheta=t) takes the power-law run
%   closest to t as the baseline.
%
% INPUT
%   runs  struct array, one element per gravity run, with fields
%           deterrence   "power" or "exponential" (cfg.gravity.form; any
%                        case, written in lower case)
%           theta        deterrence parameter (cfg.gravity.alpha)
%           info         gravityOD.m's info (dCon, converged, iters and K;
%                        scale and betaPerDistance where present)
%           diagnostics  gravityDiagnostics.m's struct
%         and optionally runID (default 1, 2, ... in the order given; the
%         ids should be distinct, since the distances from the baseline
%         find each run's bins by runID). The runs should share the
%         distance matrix, so that the trip-length bins agree.
%
% ERRORS
%   gravitySweepTable:empty  runs has no element.
%
% See also GRAVITYDIAGNOSTICS, GRAVITYOD, TRIPDEMAND.

arguments
    runs struct
    opts.BaselineTheta (1,1) double = 1.5
end

n = numel(runs);
if n == 0
    error("gravitySweepTable:empty", "No gravity runs given.");
end
% Columns of the sweep's run summary, in its order; 10-29 are diagnostics
cols = ["runID", "deterrence", "theta", "betaPerDistance", "expDistanceScale", ...
    "doublyConstrained", "converged", "iters", "K", "totalDemand", "totalTrips", ...
    "demandAbsErr", "demandRelErr", "rowL1Err", "colL1Err", "rowRelL1Err", "colRelL1Err", ...
    "maxRowAbsErr", "maxColAbsErr", "rmseRowErr", "rmseColErr", "meanTripLength", ...
    "p10TripLength", "p50TripLength", "p90TripLength", "withinSystemFlow", ...
    "crossSystemFlow", "withinSystemShare", "crossSystemShare", "edgeAssignmentComputed"];
diagCols = cols(10:29);
rows = cell(n, 1);
tl = cell(n, 1);
ss = cell(n, 1);
% One row per run in runSummary and systemShareTbl, one per bin in
% tripLengthTbl
for i = 1:n
    r = runs(i);
    id = i;
    if isfield(r, "runID") && ~isempty(r.runID)
        id = double(r.runID);
    end
    model = lower(string(r.deterrence));
    d = r.diagnostics;
    in = r.info;
    d0 = d.scaleMedian;                  % the sweep's expDistanceScale, every run
    if isfield(in, "scale") && isfinite(in.scale)
        d0 = in.scale;                   % an exponential run's own scale
    end
    beta = NaN;
    if isfield(in, "betaPerDistance")
        beta = in.betaPerDistance;
    end
    v = {id, model, double(r.theta), beta, d0, logical(in.dCon), logical(in.converged), ...
        double(in.iters), double(in.K)};
    for c = diagCols
        v{end + 1} = d.(c); %#ok<AGROW>
    end
    v{end + 1} = false; %#ok<AGROW>
    rows{i} = cell2table(v, VariableNames=cols);
    nb = numel(d.tripLengthShare);
    tl{i} = table(repmat(id, nb, 1), repmat(model, nb, 1), repmat(double(r.theta), nb, 1), ...
        d.binLow(:), d.binHigh(:), d.binMid(:), d.tripLengthFlow(:), d.tripLengthShare(:), ...
        VariableNames=["runID", "deterrence", "theta", "binLow", "binHigh", "binMid", ...
        "tripFlow", "tripShare"]);
    ss{i} = table(id, model, double(r.theta), d.withinSystemFlow, d.crossSystemFlow, ...
        d.withinSystemShare, d.crossSystemShare, VariableNames=["runID", "deterrence", ...
        "theta", "withinSystemFlow", "crossSystemFlow", "withinSystemShare", "crossSystemShare"]);
end
runSummary = vertcat(rows{:});
tripLengthTbl = vertcat(tl{:});
systemShareTbl = vertcat(ss{:});

% Distances of every trip-length distribution from the baseline's (the sweep's
% rule: the power-law run with theta closest to the baseline theta; any run
% if none is power law)
baselineRows = find(runSummary.deterrence == "power");
if isempty(baselineRows)
    baselineRows = (1:height(runSummary)).';
end
[~, kBase] = min(abs(runSummary.theta(baselineRows) - opts.BaselineTheta));
baselineRunID = runSummary.runID(baselineRows(kBase));
baseShare = tripLengthTbl.tripShare(tripLengthTbl.runID == baselineRunID);
baseCDF = cumsum(baseShare(:));
tldL1 = nan(height(runSummary), 1);
tldKS = nan(height(runSummary), 1);
for r = 1:height(runSummary)
    s = tripLengthTbl.tripShare(tripLengthTbl.runID == runSummary.runID(r));
    s = s(:);
    if numel(s) ~= numel(baseShare)
        continue                         % bins of another distance matrix
    end
    tldL1(r) = sum(abs(s - baseShare(:)));
    tldKS(r) = max(abs(cumsum(s) - baseCDF));
end
runSummary.tldL1FromBaseline = tldL1;
runSummary.tldKSFromBaseline = tldKS;
runSummary.Properties.UserData = struct("baselineRunID", baselineRunID);
end
