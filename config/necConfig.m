function cfg = necConfig(preset, varargin)
%NECCONFIG  Settings of one NEC run: a preset, with overrides by name.
%
%   cfg = NECCONFIG() returns the rev2 preset.
%   cfg = NECCONFIG(preset) returns the preset "rev1" or "rev2":
%     rev1   Rev1 as published: the graph of 21 June 2026, the station
%            graph G and the Rev1 settings. Restructured code run with it
%            must reproduce the Rev1 reference runs (tracker row 16) bit for
%            bit (decision D32, tier 1).
%     rev2   The Rev2 analysis: the graph of 4 November 2026, the
%            platform-expanded graph (D30) and decisions D17-D37.
%   preset is a string scalar or character vector; empty gives "rev2".
%   cfg = NECCONFIG(preset, Name, Value, ...) overrides fields by name.
%   Nested fields take dotted names, e.g.
%       cfg = necConfig("rev1", "performance", "gcc");
%       cfg = necConfig("rev1", "performance", ["efficiency" "gcc"]);
%       cfg = necConfig("rev2", "ranking.ties", "index");
%   An override must name an existing setting and give a value of the
%   preset's type: text for text (stored as a string), a number for a
%   number, a logical or a number (stored as logical) for a logical.
%   Errors: necConfig:preset (unknown preset), necConfig:pairs (overrides
%   not in Name, Value pairs), necConfig:unknownName (no such setting) and
%   necConfig:type (a value of another type).
%
% FIELDS  (rev1 value | rev2 value; decision; tracker rows that build it)
%   preset              "rev1" | "rev2"
%   graphFile           data/BosWash_graph_21Jun2026.mat |
%                       data/BosWash_graph_04Nov2026.mat (D24, D25; row 15);
%                       the runner's graphs configurations (row 44) take the
%                       graphs of 21 June, 24 October and 27 October.
%                       Relative paths are taken from the repository root.
%   representation      "G" | "PEG" (D30; rows 23-24)
%   tau                 transfer penalty in cost units: 0 | 0; the runner
%                       adds 1, 2, 4 and 8 (D4; row 47)
%   edgeWeights         "segment" | "segment": costs rescale(segment_km, 1, 2)
%   efficiencyWeights   weights of the connected-lens efficiency loss:
%                       "haversine", as Rev1 ran it | "segment" (D18; row 23)
%   ridership.connected "sum" | "sum"; "largest" in the runner's ridership
%                       runs (D17; rows 27, 48): the station totals, or
%                       each multi-system station's largest system value
%                       (ridershipVectors.m; refused on the Rev1 graph,
%                       whose totals are not the sums of its system values)
%   ridership.layerMissing  value given to a layer station without
%                       ridership in its layer model: 1 | 1 (Rev1 Section 6)
%   ridership.layerMissingRule  which layer values are missing: "nan" |
%                       "nan" (Rev1 Section 6); "nonpositive", also zero and
%                       negative values, as the Rev1 sweep's isolated runs,
%                       in the runner's regression against run D (row 35)
%   gravity             the gravity model of the trips (tripDemand.m,
%                       gravityOD.m), the same in both presets. The
%                       runner's gravity configurations (row 45; D43) set
%                       .form "power" or "exponential" with .alpha 0.5 to
%                       3.0 in steps of 0.25 (for RWBC alone under D43,
%                       for all six metrics since D78); its regression
%                       against run D (set rev1gravity, row 35) runs the
%                       same grid under the rev1 preset with .firstStage
%                       "haversine" and ridership.layerMissingRule
%                       "nonpositive".
%     .form             deterrence form: "power", F = d^-alpha, Rev1's model
%                       (both); or "exponential", F = exp(-(alpha/d0)*d)
%     .alpha            deterrence parameter theta: 1.5 (both)
%     .doublyConstrained  true (both)
%     .tol, .maxIter    balancing tolerance 1e-8 and at most 30,000
%                       balancing iterations (both)
%     .scale            the exponential form's scale distance d0 of the
%                       corridor: NaN (both), the median positive station
%                       distance (gravityOD.m)
%     .layerScale       the layers' d0: "localMedian" (both), each layer's
%                       own median, as the Rev1 sweep; or "corridor"
%     .firstStage       "none" (both); "haversine" also solves the corridor
%                       model on the haversine weights, the first stage of
%                       the Rev1 sweep as run D ran it (tripDemand.m; D44)
%   ranking.significantDigits   values rounded to this many significant
%                       digits before ranking: Inf (no rounding) | 12 (D20;
%                       row 23)
%   ranking.ties        tied stations in node order, "index" (Rev1) |
%                       uniformly at random, "random" (D19; rows 23, 35)
%   ranking.permutations  random orders per layer, metric and lens under
%                       "random": 0 | 100 (D19; 1,000 until 6 Nov, D35)
%   ranking.seed        seed of the random orders, recorded with the run:
%                       0 | 1 (rankStations.m; row 23)
%   domirank            DomiRank (domirankStation.m; tracker row 31), the same
%                       in the G and PEG paths:
%     .adjacency        "weighted", the costs of G, as Rev1 | "binary" (D22);
%                       "weighted" in one run (row 50)
%     .solver           "iterative", Rev1's Euler recursion | "analytical",
%                       the sparse solve of the steady state (D34)
%     .bound            top of the sigma grid: "lambdaMin", 1/|lambda_min|,
%                       the paper's bound (both; D34) or "lambdaMax", the
%                       authors' Python code
%     .gridIntervals, .gridStart, .gridSafety   the sigma grid: 101 values
%                       from 1e-6 to 0.9999 times the bound (both)
%     .sampling, .objective   the search objective: largest-component
%                       sizes under the DomiRank-ordered attack, every
%                       removal below 100 stations and every floor(N/100)
%                       otherwise (0), added up ("sum") (both)
%     .search           ties in the search: "port", the port's and the
%                       authors' code: raw scores, floating-point sums |
%                       "rounded": the attack follows the scores rounded to
%                       12 significant digits and the objective is compared
%                       in whole stations, so ties do not depend on solver
%                       noise (D37)
%     .dt, .epsilon, .maxIter, .checkStep   the Euler recursion, used
%                       with "iterative": 0.1, 1e-5, 1000, 10 (both)
%   removal             what fails on the corridor when a station of the
%                       layer under test fails: "station", every platform
%                       of the station (Rev1) | "station"; "layer", only
%                       the layer's own platform (comment 4; needs the PEG),
%                       in two runs (rows 24-25, 49; runStressTests.m)
%   performance         measures of the stress tests, evaluated on the same
%                       graph states in one pass (performanceMeasures.m):
%                       "efficiency" (run A; "gcc" for run B, or both) |
%                       ["efficiency" "gcc" "accessibility"] (rows 20, 28).
%                       "accessibility", the demand-weighted common-unit
%                       outcome of comment 6, runs on the state and PEG
%                       engines only (runStressTests.m)
%   gccDenominator      giant-component curves relative to the largest
%                       component of the intact graph: "intact" | "intact"
%                       (audit item 18, decided 5 Nov, D33: the code's rule;
%                       the text follows it). MBTA Commuter Rail, NJ Transit
%                       and Amtrak are split at baseline in both graphs.
%   crossSystemShare    "rev1" | "sharedSystem", both reported (D21; row 23)
%   parallel            stress tests on the workers of a parallel pool:
%                       false | true. Workers sum with one computational
%                       thread, so their results differ from the client's in
%                       the last bits (tier 2); the rev1 preset runs serially,
%                       which tier 1 needs (row 23). The runner's rev1gravity
%                       runs set true (tier 2; D44)
%   topk.k              fixed list sizes of the top-k tables: 10 | [5 10 20]
%                       (D26; row 21)
%   topk.p              list shares p, k = max(floor, ceil(p*N)): [] |
%                       [0.05 0.10 0.20]
%   topk.floor          [] | 3 stations
%                       Rank shifts are kept for every position, so one run
%                       gives both Rev1's full-list and top-10 arrays (Rev1's
%                       tK and tKallTF, retired in row 21). The top-k
%                       summaries report the positional statistics under
%                       ranking.ties = "index" (the Rev1 values) and the
%                       tie-aware ones under "random" (D19).
%   reporting           "meanPercent", Rev1's arrays only | "absoluteFirst",
%                       Rev1's arrays and the Rev2 tables: the reporting
%                       rule of D27 with weighted means (reportingStats.m)
%                       and the quadrant counts of comment 6
%                       (quadrantCounts.m) (rows 29, 30; compareLenses.m)
%   epsilon             rule of the quadrants' indifference band: "none" |
%                       "twiceMaxGravityChange" (D28; rows 29, 45)
%   epsilonValue        the band itself, one value or [corridor local]: 0 |
%                       NaN until row 45 computes it under the rule. The
%                       comparison step always counts at 0 (exact signs)
%                       and, once the band is set and positive, at the band
%   benefitCost         true | false (comment 6; row 20)
%   outputs.donut       station counts of Supplementary Fig. 8: "rev1"
%                       (Rev1's plotScaleSystemDonut.m, which reads the
%                       scale and system fields and leaves out stations
%                       whose scale is a one-element cell) | "layers" (the
%                       layer lists; every station counted once; row 22)
%   paths.results       folder for saved runs, from the repository root
%                       unless absolute (saveRun.m): "results" | "results";
%                       the runner sets results/<set>, or <set> under its
%                       ResultsRoot
%
%   The runner's metric subsets and task stores (tracker row 35) are
%   options of runPipeline.m (Metrics, TaskStore, ReuseStores), not
%   settings.
%
%   Steps check the settings they use and stop with an error that names
%   the tracker row when a setting is not built yet.
%
% See also NECNAMES, RUNPIPELINE, NECPATHS, EXPERIMENTTABLE.

% The preset, rev2 by default; overrides come in Name, Value pairs
if nargin < 1 || isempty(preset)
    preset = "rev2";
end
preset = string(preset);
if mod(numel(varargin), 2) ~= 0
    error("necConfig:pairs", "Overrides must be Name, Value pairs.");
end

% --- Settings shared by both presets --------------------------------------
% Where the rev2 preset changes a value below, the value here is Rev1's;
% "" marks a setting that each preset sets
cfg = struct();
cfg.preset = preset;
cfg.graphFile = "";
cfg.representation = "";
cfg.tau = 0;
cfg.edgeWeights = "segment";
cfg.efficiencyWeights = "";
cfg.ridership = struct("connected", "sum", "layerMissing", 1, "layerMissingRule", "nan");
cfg.gravity = struct("form", "power", "alpha", 1.5, "doublyConstrained", true, ...
    "tol", 1e-8, "maxIter", 30000, "scale", NaN, "layerScale", "localMedian", ...
    "firstStage", "none");
cfg.ranking = struct("significantDigits", Inf, "ties", "index", "permutations", 0, "seed", 0);
cfg.domirank = struct("adjacency", "", "solver", "", "bound", "lambdaMin", ...
    "gridIntervals", 100, "gridStart", 1e-6, "gridSafety", 0.9999, "sampling", 0, ...
    "objective", "sum", "search", "port", "dt", 0.1, "epsilon", 1e-5, "maxIter", 1000, ...
    "checkStep", 10);
cfg.removal = "station";
cfg.performance = "efficiency";
cfg.gccDenominator = "intact";
cfg.crossSystemShare = "";
cfg.parallel = false;
cfg.topk = struct("k", 10, "p", [], "floor", []);
cfg.reporting = "";
cfg.epsilon = "";
cfg.epsilonValue = 0;
cfg.benefitCost = true;
cfg.outputs = struct("donut", "rev1");
cfg.paths = struct("results", "results");

% --- Preset values ---------------------------------------------------------
switch preset
    case "rev1"
        % Rev1 as published (D32, tier 1)
        cfg.graphFile = "data/BosWash_graph_21Jun2026.mat";
        cfg.representation = "G";
        cfg.efficiencyWeights = "haversine";
        cfg.domirank.adjacency = "weighted";
        cfg.domirank.solver = "iterative";
        cfg.crossSystemShare = "rev1";
        cfg.reporting = "meanPercent";
        cfg.epsilon = "none";
    case "rev2"
        % The 4 Nov graph (D24, D25) on the platform-expanded graph (D30),
        % the efficiency loss on segment weights (D18)
        cfg.graphFile = "data/BosWash_graph_04Nov2026.mat";
        cfg.representation = "PEG";
        cfg.efficiencyWeights = "segment";
        % Rounding to 12 digits (D20) and random tie-breaking (D19)
        cfg.ranking = struct("significantDigits", 12, "ties", "random", ...
            "permutations", 100, "seed", 1);     % D19 with 100 permutations (D35)
        cfg.domirank.adjacency = "binary";      % D22
        cfg.domirank.solver = "analytical";     % D34
        cfg.domirank.search = "rounded";        % D37
        % All three measures in one pass (rows 20, 28), the shared-system
        % rule (D21), the stress tests on a parallel pool (tier 2)
        cfg.performance = ["efficiency", "gcc", "accessibility"];
        cfg.crossSystemShare = "sharedSystem";
        cfg.parallel = true;
        % Top-k lists (D26), the Rev2 tables (D27, D28), no benefit-cost
        % ratios (comment 6), Supplementary Fig. 8 from the layer lists
        % (row 22)
        cfg.topk = struct("k", [5 10 20], "p", [0.05 0.10 0.20], "floor", 3);
        cfg.reporting = "absoluteFirst";
        cfg.epsilon = "twiceMaxGravityChange";
        cfg.epsilonValue = NaN;       % computed from the 22 gravity runs in row 45 (D28)
        cfg.benefitCost = false;
        cfg.outputs.donut = "layers";
    otherwise
        error("necConfig:preset", "Unknown preset ""%s""; use ""rev1"" or ""rev2"".", preset);
end

% --- Overrides by name --------------------------------------------------------
% Each override: the setting must exist and the value must have its type;
% text becomes a string and a number given for a logical becomes logical
for i = 1:2:numel(varargin)
    name = string(varargin{i});
    value = varargin{i + 1};
    parts = cellstr(split(name, "."));
    if ~local_hasPath(cfg, parts)
        error("necConfig:unknownName", "Unknown setting ""%s"".", name);
    end
    old = getfield(cfg, parts{:});
    if isstring(old) && (ischar(value) || iscellstr(value))
        value = string(value);
    end
    if ~(isstring(old) && isstring(value)) && ~(isnumeric(old) && isnumeric(value)) ...
            && ~(islogical(old) && (islogical(value) || isnumeric(value)))
        error("necConfig:type", "Setting ""%s"" takes a %s value, not a %s.", ...
            name, class(old), class(value));
    end
    if islogical(old)
        value = logical(value);
    end
    cfg = setfield(cfg, parts{:}, value);
end
end


function tf = local_hasPath(s, parts)
%LOCAL_HASPATH  True if the nested field s.parts{1}.parts{2}... exists.
%   tf = LOCAL_HASPATH(s, parts) walks the struct s down the field names
%   in the cell array parts; tf is a logical scalar.
tf = true;
for j = 1:numel(parts)
    if ~isstruct(s) || ~isfield(s, parts{j})
        tf = false;
        return
    end
    s = s.(parts{j});
end
end
