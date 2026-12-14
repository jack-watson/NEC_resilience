function [T, F, P, info] = topkDiagnostics(A, B, opts)
%TOPKDIAGNOSTICS  Top-k agreement of the lenses' station rankings, with chance levels.
%
%   [T, F, P, info] = TOPKDIAGNOSTICS(pS) compares, for every constituent
%   system S_k and every importance metric h held in pS, the isolated
%   ranking (pS(k).<h>.indv: computed on S_k with its own OD matrix) with
%   the connected ranking (pS(k).<h>.NoN: computed on the corridor graph G
%   and restricted to V_k). pS is the struct array returned by
%   splitByScaleSys.m and filled in bosWashMain.m Section 6.
%
%   [T, F, P, info] = TOPKDIAGNOSTICS(scoresI, scoresC) does the same for
%   one metric supplied as two cell arrays with one score vector per
%   system, e.g. RWBC from one gravity-model run, or connected scores from
%   one transfer-penalty configuration (comment 3). scoresI{k} and
%   scoresC{k} must list the same stations in the same order. Any two
%   rankings can be compared this way; the first plays the role of the
%   isolated lens ("I"), the second that of the connected lens ("C").
%   compareLenses.m and compareConfigurations.m call it in this form on
%   the values that rankStations.m ranks (tracker rows 21 and 34).
%
%   [___] = TOPKDIAGNOSTICS(___, Name=Value) sets the options listed below.
%
%   Purpose (comment 5). A list of k = 10 stations is 77% of
%   PATH (N = 13) but 2.4% of the NYC Subway (N = 423), so raw top-10
%   agreement mixes near-chance small systems with informative large ones.
%   Every list statistic is therefore reported with its expected value
%   under random ranking and a chance-corrected form, at several fixed and
%   proportional list sizes, and size-free statistics are computed on the
%   full rankings. aggregateBySystem.m adds unweighted, node-weighted and
%   ridership-weighted means by scale.
%
% -------------------------------------------------------------------------
% DEFINITIONS  (system with N stations; I = isolated, C = connected)
% -------------------------------------------------------------------------
%   Ranks    r_I(i), r_C(i): position of station i when the scores are
%            sorted in descending order with MATLAB's stable sort, so tied
%            scores keep node order. These are the orders used in Rev1
%            (bosWashMain.m Section 7, alluvTopk.m,
%            gravityResilienceSensitivity.m) and, under ranking.ties =
%            "index", in the stress tests (rankStations.m). Non-finite
%            scores are ranked last, with a warning (rankStations.m ranks
%            a NaN first).
%   Lists    T_I(k) = {i : r_I(i) <= k}, T_C(k) likewise; a list is
%            evaluated only if k < N, and a system with fewer than 2
%            stations is skipped, with a warning.
%              fixed         k in FixedK (default 5, 10, 20)
%              proportional  k = max(MinK, ceil(p*N)) for p in PropShares
%                            (default 5%, 10%, 20%; MinK = 3; the
%                            option Rounding can replace ceil by round
%                            or floor)
%   Overlap  X = |T_I(k) & T_C(k)| (stations in both lists), overlap
%            O = X/k. Two independent random k-subsets of N stations
%            share k^2/N stations on average (hypergeometric mean), so the
%            chance level is k/N and
%                kappa = (O - k/N) / (1 - k/N)
%            is 1 for identical lists, 0 at chance level and negative below
%            it. O cannot fall below max(0, 2k - N)/k (overlapMin; 0.7 for
%            PATH at k = 10). pHyper = P(X' >= X), X' ~ Hypergeometric(N,
%            k, k), is a descriptive tail probability under random ranking,
%            not a test: the 15 systems are a census, not a sample.
%   Shift    As in the Methods, Delta r_{I->C}(i) = r_I(i) - r_C(i) for i
%            in T_I(k) (negative: the station falls under the connected
%            lens) and Delta r_{C->I}(i) = r_C(i) - r_I(i) for i in T_C(k).
%            shiftI2C and shiftC2I are their means divided by N, as in
%            Rev1 (Fig. 3a; text: -14.1% and -23.4% of N at k = 10).
%            Under random ranking the other-lens rank is uniform on 1..N,
%            so the expected shift is (k - N)/(2N): -0.12 for N = 13 but
%            -0.49 for N = 423 at k = 10. The shift is also bounded below
%            by -(1 - k/N). Neither bound depends on agreement, so the
%            normalized shift is not comparable across system sizes.
%   AUC      aucI2C = probability that the connected lens ranks a station
%            of T_I(k) above a station outside T_I(k) (aucC2I: the
%            isolated lens and T_C(k)). Exactly,
%                aucI2C = 1 - (mean of r_C over T_I(k) - (k+1)/2) / (N - k),
%            and the chance-corrected shift is
%                ccShiftI2C = 1 - shiftI2C / ((k - N)/(2N)) = 2*aucI2C - 1,
%            Somers' D of list membership on the other ranking: 1 when the
%            two lists hold the same stations, 0 at chance level, -1 when
%            the other lens ranks the list last, for every N.
%   Ties     Ties are ordered by node index, identically in both lenses,
%            which inflates agreement when a tied block straddles the
%            cutoff (common for degree and unweighted betweenness, rare for
%            RWBC, absent for closeness, efficiency and DomiRank in the
%            NEC data). The *Tie columns give expected values when tied
%            stations are ordered at random, independently in each lens.
%            Scores within TieTol * max|score| of each other are tied.
%   Correlation
%            spearman, kendall: positional ranks (the Rev1 values).
%            spearmanTie, kendallTie: ties at mid-ranks (Kendall tau-b).
%   RBO      Rank-biased overlap (Webber et al. 2010),
%                RBO = (1 - p) * sum_{d >= 1} p^(d-1) * A_d,
%            with agreement A_d = |T_I(d) & T_C(d)| / d. For two complete
%            rankings of the same N stations A_d = 1 for every d >= N, so
%                RBO = (1 - p) * sum_{d=1}^{N-1} p^(d-1) * A_d + p^(N-1),
%            which cannot fall below p^(N-1) (rboFloor). With E[A_d] = d/N
%            under random ranking, the chance level is
%                rboChance = (1 - p) * sum_{d=1}^{N-1} p^(d-1) * d/N + p^(N-1),
%            0.57 for N = 13 and 0.02 for N = 423 at p = 0.9, so raw RBO is
%            not size-free here; rboCC = (RBO - rboChance)/(1 - rboChance).
%
% -------------------------------------------------------------------------
% INPUTS
% -------------------------------------------------------------------------
%   pS       Struct array (bosWashMain.m Sections 4 and 6). For each metric
%            field h, pS(k).(h).indv and pS(k).(h).NoN are numeric vectors
%            over the stations of S{k}, in the node order of pS(k).G.
%            pS(k).G (the subgraph S{k}), if present, supplies station
%            names, the system's (scale, system) labels, its display name
%            and its station ridership.
%   scoresI  Cell array of isolated score vectors, one per system (a
%            numeric vector is read as a single system).
%   scoresC  Cell array of connected score vectors, same sizes.
%
% -------------------------------------------------------------------------
% NAME-VALUE OPTIONS  (default in brackets)
% -------------------------------------------------------------------------
%   Metrics         [all known fields present] pS fields to evaluate:
%                   "degree", "closeness", "efficiencyDelta",
%                   "betweenness", "rwBetweenness", "domirank" (labels
%                   Degree, Closeness, Efficiency, Betweenness, RWBC,
%                   DomiRank), or any other field with indv and NoN.
%   MetricName      ["score"] Metric label in score mode.
%   Subgraphs       [{}] Score mode: cell array of the subgraphs S{k}, used
%                   like pS(k).G (station names, labels, ridership).
%   SystemNames     [from the (scale, system) labels] One per system.
%   Scale           [from the (scale, system) labels] One per system.
%   ScaleMap        [Commuter->Regional, National->Intercity,
%                   Urban->Urban] Two-column string array mapping
%                   G.Nodes.scale labels to manuscript names.
%   Ridership       [station data] System ridership weights, one per
%                   system. Default: the sum over S{k} of the system's own
%                   station ridership column rshp_<code> (FY2019 unlinked
%                   trips, the gravity-model input; units differ by
%                   agency, see the Supplement). NaN where unavailable.
%   RshpVarNames    [by (scale, system)] Node variable holding each
%                   system's station ridership, one per system.
%   FixedK          [[5 10 20]] Fixed list sizes.
%   PropShares      [[0.05 0.10 0.20]] Shares p for proportional lists.
%   MinK            [3] Smallest proportional list.
%   Rounding        ["ceil"] Rounding of p*N: "ceil", "round" or "floor".
%   RBOPersistence  [[0.9 0.98]] RBO persistence values p in (0, 1). In an
%                   indefinite ranking the first 10 ranks carry 86% of the
%                   weight at p = 0.9, and the first 50 at p = 0.98 (Webber
%                   et al. 2010).
%   TieTol          [1e-9] Relative tolerance for tied scores.
%   PositionDepth   ["lists"] Positions written to P: "lists" (up to the
%                   largest list evaluated for the system), "all", or a
%                   nonnegative integer.
%   Labels          [none] Scalar struct or one-row table of configuration
%                   labels, e.g. struct("tau", 2, "delta", 1), prepended as
%                   columns to T, F and P so that runs can be stacked.
%   Verbose         [false] Print a short summary.
%
% -------------------------------------------------------------------------
% OUTPUTS  (every column is described in info.columns)
% -------------------------------------------------------------------------
%   T     Top-k table, one row per system x metric x list.
%           identifiers  [Labels], system, systemIndex, scale, N,
%                        ridership, metric, listType ("fixed" |
%                        "proportional"), listParam (k, or the share p),
%                        k, kShare (= k/N), kFloored (k raised to MinK)
%           overlap      nOverlap, overlap, overlapChance (= k/N),
%                        overlapMin, kappa, jaccard, pHyper
%           shifts       shiftI2C, shiftC2I (mean signed shift / N),
%                        absShiftI2C, absShiftC2I (mean |shift| / N),
%                        shiftChance, absShiftChance (random ranking),
%                        aucI2C, aucC2I, ccShiftI2C, ccShiftC2I
%                        (= 2*AUC - 1), asymShift (= shiftC2I -
%                        shiftI2C), asymCCShift (= ccShiftC2I -
%                        ccShiftI2C)
%           ties         tieBlockI, tieBlockC (stations in a tied block
%                        that straddles the cutoff; 0 if none), and the
%                        expectations under random tie-breaking:
%                        overlapTie, kappaTie, shiftI2CTie, shiftC2ITie,
%                        ccShiftI2CTie, ccShiftC2ITie
%   F     Full-ranking table, one row per system x metric, with the
%         identifiers of T up to metric: spearman, kendall (positional,
%         Rev1), spearmanTie, kendallTie (mid-rank), absShiftAll,
%         absShiftAllChance, nTiedI, nTiedC, nNonFiniteI, nNonFiniteC, and
%         for each RBO persistence p (tag pXX, e.g. p90): rbo_pXX,
%         rboChance_pXX, rboCC_pXX, rboFloor_pXX.
%   P     Position table, one row per system x metric x direction x
%         position: direction ("I2C": the list T_I ranked by C; "C2I": the
%         reverse), position (rank in the listing lens), stationIndex,
%         station, rankOther (rank in the other lens), shift (= position -
%         rankOther) and shiftNorm (= shift/N). Averaging shiftNorm over
%         systems by position gives the bars of Fig. 3a.
%   info  Struct: mode, options, systems (names, scales, N, ridership and
%         their sources), metrics, lists (every list considered, with the
%         reason for any exclusion), columns (data dictionary), warnings.
%
%   T, F and P store their grouping and value variables in
%   Properties.UserData, which aggregateBySystem.m reads.
%
% -------------------------------------------------------------------------
% EXAMPLES
% -------------------------------------------------------------------------
%   % bosWashMain.m, once Section 6 has filled pS for all six metrics
%   [Tk, Fk, Pk, tkInfo] = topkDiagnostics(pS);
%   Ak = aggregateBySystem(Tk);   % by metric, list and scale; 3 weightings
%   Af = aggregateBySystem(Fk);   % Spearman, Kendall, RBO
%
%   % Rev1 values: RWBC, k = 10
%   r = Tk.metric == "RWBC" & Tk.listType == "fixed" & Tk.k == 10;
%   [mean(Tk.overlap(r)), mean(Tk.kappa(r))]     % 0.467, 0.276
%
%   % Fig. 3a: mean normalized shift by position, all systems and by scale
%   q = Pk.metric == "RWBC" & Pk.position <= 10;
%   A3 = aggregateBySystem(Pk(q, :), Vars="shiftNorm");
%
%   % Gravity-model runs (out from gravityResilienceSensitivity.m)
%   G = out.params.G;  S = out.S;  runs = out.gmRunSummary;
%   Tg = table();
%   for r = 1:height(runs)
%       sI = cellfun(@(x) x(:, r), out.localRWBC, UniformOutput=false);
%       sC = cellfun(@(Sk) out.rwbcNoNAll(findnode(G, Sk.Nodes.Name), r), ...
%                    S, UniformOutput=false);
%       lab = struct("runID", runs.runID(r), ...
%                    "deterrence", string(runs.deterrence(r)), ...
%                    "theta", runs.theta(r));
%       Tg = [Tg; topkDiagnostics(sI, sC, Subgraphs=S, MetricName="RWBC", ...
%                                 Labels=lab)]; %#ok<AGROW>
%   end
%
% -------------------------------------------------------------------------
% NOTES
% -------------------------------------------------------------------------
%   * Reproduction: on the Rev1 rankings (variable pS in
%     data\GCC_workspace_24July2026.mat) the RWBC rows at k = 10 give mean
%     overlap 0.467, mean Spearman 0.505, shiftI2C -0.141 and shiftC2I
%     -0.234, and match results\GMRSA_rankShiftTbl.csv (baseline run)
%     system by system; see tests\testTopkDiagnostics.m.
%   * Comment 3 (transfer penalty tau, ridership deflation delta) leaves
%     the isolated scores unchanged; pass the same scoresI with each
%     configuration's scoresC and a Labels struct.
%   * RBO uses the positional ranks; it does not resolve ties.
%   * Inputs that do not fit are errors with the identifiers
%     topkDiagnostics:inputs, :metrics, :systemNames, :scale, :ridership,
%     :labels, :rbo and :positionDepth. The warnings :subgraph, :ridership,
%     :small and :nonFinite, and the note on missing ridership in score
%     mode without subgraphs (no warning), are returned in info.warnings.
%   * No toolbox is required.
%
% REFERENCES
%   Webber, W., Moffat, A. & Zobel, J. (2010). A similarity measure for
%       indefinite rankings. ACM Trans. Inf. Syst. 28(4), 20.
%   Fagin, R., Kumar, R. & Sivakumar, D. (2003). Comparing top k lists.
%       SIAM J. Discrete Math. 17(1), 134-160.
%   Somers, R. H. (1962). A new asymmetric measure of association for
%       ordinal variables. Am. Sociol. Rev. 27(6), 799-811.
%
% See also AGGREGATEBYSYSTEM, RANKSHIFTARRAYS, COMPARELENSES, SPLITBYSCALESYS,
%          ALLUVTOPK.


% =========================================================================
% 0. ARGUMENTS
% =========================================================================
arguments
    % pS struct array (pS mode), or cell array of isolated score vectors
    % (score mode; a numeric vector is read as a single system).
    A
    % Score mode only: cell array of connected score vectors.
    B = {}
    % Name-value options; see the header for full descriptions.
    opts.Metrics string = strings(1, 0)
    opts.MetricName (1,1) string = "score"
    opts.Subgraphs cell = {}
    opts.SystemNames string = strings(1, 0)
    opts.Scale string = strings(1, 0)
    opts.ScaleMap (:,2) string = ["Commuter", "Regional"; ...
        "National", "Intercity"; "Urban", "Urban"]
    opts.Ridership double = []
    opts.RshpVarNames string = strings(1, 0)
    opts.FixedK double {mustBeInteger, mustBePositive} = [5 10 20]
    opts.PropShares double {mustBePositive, ...
        mustBeLessThanOrEqual(opts.PropShares, 1)} = [0.05 0.10 0.20]
    opts.MinK (1,1) double {mustBeInteger, mustBePositive} = 3
    opts.Rounding (1,1) string {mustBeMember(opts.Rounding, ...
        ["ceil", "round", "floor"])} = "ceil"
    opts.RBOPersistence double {mustBeGreaterThan(opts.RBOPersistence, 0), ...
        mustBeLessThan(opts.RBOPersistence, 1)} = [0.9 0.98]
    opts.TieTol (1,1) double {mustBeNonnegative, mustBeFinite} = 1e-9
    opts.PositionDepth = "lists"
    opts.Labels = struct()
    opts.Verbose (1,1) logical = false
end

warns = strings(0, 1);   % warnings issued, returned in info.warnings

% --- 0.1 Input mode --------------------------------------------------------
if isstruct(A)
    mode = "pS";
    if ~(iscell(B) && isempty(B))
        error("topkDiagnostics:inputs", ...
            "With a pS struct array as first input, pass no second positional input.");
    end
    pS = A(:);
    nSys = numel(pS);
    Sg = cell(nSys, 1);                  % subgraph S{k} of each system, if stored
    if isfield(pS, "G")
        for s = 1:nSys
            if isa(pS(s).G, "graph")
                Sg{s} = pS(s).G;
            end
        end
    end
elseif iscell(A) || isnumeric(A)
    mode = "scores";
    if isnumeric(A), A = {A}; end
    if isnumeric(B), B = {B}; end
    if isempty(A) || ~iscell(B) || numel(B) ~= numel(A)
        error("topkDiagnostics:inputs", ...
            "scoresC must be a cell array with one score vector per system, like scoresI.");
    end
    A = A(:);
    B = B(:);
    nSys = numel(A);
    Sg = opts.Subgraphs(:);
    if isempty(Sg)
        Sg = cell(nSys, 1);
    elseif numel(Sg) ~= nSys
        error("topkDiagnostics:inputs", ...
            "Subgraphs must have one entry per system (%d), not %d.", nSys, numel(Sg));
    end
else
    error("topkDiagnostics:inputs", ...
        "The first input must be a pS struct array or a cell array of score vectors.");
end

% --- 0.2 Metrics -------------------------------------------------------------
mcat = local_metricCatalog();            % known pS fields and manuscript labels
if mode == "pS"
    if isempty(opts.Metrics)
        metricFields = mcat.field(ismember(mcat.field, string(fieldnames(pS))));
    else
        metricFields = opts.Metrics(:);
    end
    if isempty(metricFields)
        error("topkDiagnostics:metrics", ...
            "pS has none of the metric fields %s.", strjoin(mcat.field, ", "));
    end
    [known, loc] = ismember(metricFields, mcat.field);
    metricLabels = metricFields;
    metricLabels(known) = mcat.label(loc(known));
else
    metricFields = opts.MetricName;
    metricLabels = opts.MetricName;
end
nMet = numel(metricFields);

% --- 0.3 Score vectors: XI{s,m}, XC{s,m} (columns) ---------------------------
XI = cell(nSys, nMet);
XC = cell(nSys, nMet);
for s = 1:nSys
    for m = 1:nMet
        if mode == "pS"
            f = metricFields(m);
            if ~isfield(pS, f) || ~isstruct(pS(s).(f)) || ...
                    ~all(isfield(pS(s).(f), ["indv", "NoN"]))
                error("topkDiagnostics:metrics", ...
                    "pS(%d).%s must be a struct with fields indv and NoN.", s, f);
            end
            xi = pS(s).(f).indv;
            xc = pS(s).(f).NoN;
        else
            xi = A{s};
            xc = B{s};
        end
        if ~(isnumeric(xi) || islogical(xi)) || ~(isnumeric(xc) || islogical(xc)) || ...
                ~isvector(xi) || ~isvector(xc) || numel(xi) ~= numel(xc)
            error("topkDiagnostics:inputs", ...
                "System %d, %s: isolated and connected scores must be numeric vectors of equal length.", ...
                s, metricLabels(m));
        end
        XI{s, m} = double(xi(:));
        XC{s, m} = double(xc(:));
    end
end
Nsys = cellfun(@numel, XI(:, 1));         % stations per system
if any(cellfun(@numel, XI) ~= Nsys, "all")
    error("topkDiagnostics:inputs", ...
        "Every metric of a system must score the same stations.");
end

% --- 0.4 System names, scales and ridership --------------------------------
% Systems are identified by the (scale, system) labels that all their
% stations share (as in splitByScaleSys.m), never by position.
scat = local_systemCatalog();
sysName = "System " + string((1:nSys)');
nameSource = repmat("index", nSys, 1);
scaleRaw = strings(nSys, 1);             % G.Nodes.scale label of the system
shortCode = strings(nSys, 1);            % e.g. "NJT"
rshpVar = strings(nSys, 1);              % node variable with its station ridership
stationNames = cell(nSys, 1);
for s = 1:nSys
    g = Sg{s};
    stationNames{s} = strings(Nsys(s), 1);
    if isempty(g)
        continue
    end
    if ~isa(g, "graph") || numnodes(g) ~= Nsys(s)
        warns(end+1) = local_warn("topkDiagnostics:subgraph", ...
            "System %d: subgraph ignored (not a graph with %d nodes).", s, Nsys(s)); %#ok<AGROW>
        Sg{s} = [];
        continue
    end
    nv = string(g.Nodes.Properties.VariableNames);
    if ismember("Name", nv)
        stationNames{s} = string(g.Nodes.Name);
    end
    if all(ismember(["scale", "system"], nv))
        [sc, sy] = local_commonPair(g.Nodes.scale, g.Nodes.system);
        scaleRaw(s) = sc;
        hit = find(strcmpi(scat.scale, sc) & strcmpi(scat.system, sy), 1);
        if ~isempty(hit)
            sysName(s) = scat.name(hit);
            nameSource(s) = "catalog";
            shortCode(s) = scat.short(hit);
            rshpVar(s) = scat.rshpVar(hit);
        elseif strlength(sy) > 0
            sysName(s) = sy;
            nameSource(s) = "subgraph";
        end
    end
end
if ~isempty(opts.SystemNames)
    if numel(opts.SystemNames) ~= nSys
        error("topkDiagnostics:systemNames", "SystemNames must have %d entries.", nSys);
    end
    sysName = opts.SystemNames(:);
    nameSource(:) = "input";
end

% Scale: manuscript names through ScaleMap, unless given.
scale = scaleRaw;
for r = 1:size(opts.ScaleMap, 1)
    scale(strcmpi(scaleRaw, opts.ScaleMap(r, 1))) = opts.ScaleMap(r, 2);
end
if ~isempty(opts.Scale)
    if numel(opts.Scale) ~= nSys
        error("topkDiagnostics:scale", "Scale must have %d entries.", nSys);
    end
    scale = opts.Scale(:);
end

% Ridership weights.
rider = nan(nSys, 1);
riderSource = repmat("unavailable", nSys, 1);
if ~isempty(opts.Ridership)
    if numel(opts.Ridership) ~= nSys
        error("topkDiagnostics:ridership", "Ridership must have %d entries.", nSys);
    end
    rider = opts.Ridership(:);
    riderSource(:) = "input";
else
    if ~isempty(opts.RshpVarNames)
        if numel(opts.RshpVarNames) ~= nSys
            error("topkDiagnostics:ridership", "RshpVarNames must have %d entries.", nSys);
        end
        rshpVar = opts.RshpVarNames(:);
    end
    for s = 1:nSys
        g = Sg{s};
        if strlength(rshpVar(s)) > 0 && ~isempty(g) && ...
                ismember(rshpVar(s), string(g.Nodes.Properties.VariableNames))
            v = double(g.Nodes.(rshpVar(s)));
            rider(s) = sum(v, "omitnan");
            riderSource(s) = sprintf("sum of %s (%d NaN)", rshpVar(s), sum(isnan(v)));
        end
    end
    if any(isnan(rider))
        msg = sprintf("No ridership for %d of %d systems; ridership-weighted means will be NaN.", ...
            sum(isnan(rider)), nSys);
        if any(~cellfun(@isempty, Sg))
            warns(end+1) = local_warn("topkDiagnostics:ridership", "%s", msg);
        else
            warns(end+1) = msg;          % score mode without subgraphs: expected
        end
    end
end

% --- 0.5 Configuration labels ----------------------------------------------
if isstruct(opts.Labels) && isscalar(opts.Labels)
    if isempty(fieldnames(opts.Labels))
        L = table();
    else
        L = struct2table(opts.Labels, AsArray=true);
    end
elseif istable(opts.Labels) && height(opts.Labels) == 1
    L = opts.Labels;
else
    error("topkDiagnostics:labels", "Labels must be a scalar struct or a one-row table.");
end
for v = string(L.Properties.VariableNames)
    if ischar(L.(v)) || iscellstr(L.(v)) %#ok<ISCLSTR> (strings need no conversion)
        L.(v) = string(L.(v));
    end
end
labelVars = string(L.Properties.VariableNames);

% --- 0.6 RBO tags, candidate lists and position depth ----------------------
pTags = string(arrayfun(@local_pTag, opts.RBOPersistence(:)', UniformOutput=false));
if numel(unique(pTags)) < numel(pTags)
    error("topkDiagnostics:rbo", "RBOPersistence values must be distinct.");
end
dict = local_dictionary(pTags);          % data dictionary of all output columns
clash = intersect(labelVars, dict.variable);
if ~isempty(clash)
    error("topkDiagnostics:labels", ...
        "Label names clash with output columns: %s.", strjoin(clash, ", "));
end

lists = local_listDefs(Nsys, opts);      % every (system, list) considered
depth = zeros(nSys, 1);                  % positions written to P per system
pd = opts.PositionDepth;
for s = 1:nSys
    kIn = lists.k(lists.systemIndex == s & lists.included);
    if (isstring(pd) || ischar(pd)) && strcmpi(pd, "lists")
        if ~isempty(kIn), depth(s) = max(kIn); end
    elseif (isstring(pd) || ischar(pd)) && strcmpi(pd, "all")
        depth(s) = Nsys(s);
    elseif isnumeric(pd) && isscalar(pd) && pd >= 0 && pd == round(pd)
        depth(s) = min(pd, Nsys(s));
    else
        error("topkDiagnostics:positionDepth", ...
            "PositionDepth must be ""lists"", ""all"" or a nonnegative integer.");
    end
end


% =========================================================================
% 1. STATISTICS FOR EVERY METRIC AND SYSTEM
% =========================================================================
Tparts = cell(nMet*nSys, 1);              % one struct of columns per (metric, system)
Fparts = cell(nMet*nSys, 1);
Pparts = cell(nMet*nSys, 1);
nonFin = zeros(nSys, nMet, 2);            % non-finite scores (I, C)
nDone = 0;
for m = 1:nMet
    for s = 1:nSys
        N = Nsys(s);
        if N < 2
            if m == 1
                warns(end+1) = local_warn("topkDiagnostics:small", ...
                    "System %d (%s) has fewer than 2 stations; skipped.", s, sysName(s)); %#ok<AGROW>
            end
            continue
        end
        Ls = lists(lists.systemIndex == s & lists.included, :);
        nL = height(Ls);
        R = local_compare(XI{s, m}, XC{s, m}, Ls.k, depth(s), opts.TieTol, ...
            opts.RBOPersistence, pTags);
        nonFin(s, m, :) = [R.full.nNonFiniteI, R.full.nNonFiniteC];
        nDone = nDone + 1;

        % --- 1.1 Top-k rows (one per list) ---------------------------------
        Tp = struct();
        Tp.system = repmat(sysName(s), nL, 1);
        Tp.systemIndex = repmat(s, nL, 1);
        Tp.scale = repmat(scale(s), nL, 1);
        Tp.N = repmat(N, nL, 1);
        Tp.ridership = repmat(rider(s), nL, 1);
        Tp.metric = repmat(metricLabels(m), nL, 1);
        Tp.listType = Ls.listType;
        Tp.listParam = Ls.listParam;
        Tp.k = Ls.k;
        Tp.kShare = Ls.k / N;
        Tp.kFloored = Ls.kFloored;
        for f = string(fieldnames(R.topk))'
            Tp.(f) = R.topk.(f);
        end
        Tparts{nDone} = Tp;

        % --- 1.2 Full-ranking row ------------------------------------------
        Fp = struct("system", sysName(s), "systemIndex", s, "scale", scale(s), ...
            "N", N, "ridership", rider(s), "metric", metricLabels(m));
        for f = string(fieldnames(R.full))'
            Fp.(f) = R.full.(f);
        end
        Fparts{nDone} = Fp;

        % --- 1.3 Position rows (both directions) ---------------------------
        D = depth(s);
        Pp = struct();
        Pp.system = repmat(sysName(s), 2*D, 1);
        Pp.systemIndex = repmat(s, 2*D, 1);
        Pp.scale = repmat(scale(s), 2*D, 1);
        Pp.N = repmat(N, 2*D, 1);
        Pp.metric = repmat(metricLabels(m), 2*D, 1);
        Pp.direction = [repmat("I2C", D, 1); repmat("C2I", D, 1)];
        Pp.position = [(1:D)'; (1:D)'];
        Pp.stationIndex = [R.pos.listI; R.pos.listC];
        Pp.station = stationNames{s}(Pp.stationIndex);
        Pp.rankOther = [R.pos.otherI; R.pos.otherC];
        Pp.shift = Pp.position - Pp.rankOther;
        Pp.shiftNorm = Pp.shift / N;
        Pparts{nDone} = Pp;
    end
end
if any(nonFin(:) > 0)
    [sBad, mBad] = find(any(nonFin > 0, 3));
    warns(end+1) = local_warn("topkDiagnostics:nonFinite", ...
        "Non-finite scores ranked last in %d system-metric pair(s), e.g. %s, %s.", ...
        numel(sBad), sysName(sBad(1)), metricLabels(mBad(1)));
end


% =========================================================================
% 2. OUTPUT TABLES
% =========================================================================
T = local_stackParts(Tparts(1:nDone));
F = local_stackParts(Fparts(1:nDone));
P = local_stackParts(Pparts(1:nDone));
if width(L) > 0
    T = [repmat(L, height(T), 1), T];
    F = [repmat(L, height(F), 1), F];
    P = [repmat(L, height(P), 1), P];
end

% Grouping and value variables, read by aggregateBySystem.m.
ud = struct("source", "topkDiagnostics", "labelVars", labelVars, ...
    "systemVar", "system", "scaleVar", "scale", ...
    "nodeWeightVar", "N", "ridershipWeightVar", "ridership");
ud.output = "T";
ud.groupVars = [labelVars, "metric", "listType", "listParam"];
ud.valueVars = ["k", "kShare", dict.variable(dict.output == "T" & dict.role == "value")'];
T.Properties.UserData = ud;
ud.output = "F";
ud.groupVars = [labelVars, "metric"];
ud.valueVars = dict.variable(dict.output == "F" & dict.role == "value")';
F.Properties.UserData = ud;
ud.output = "P";
ud.groupVars = [labelVars, "metric", "direction", "position"];
ud.valueVars = ["shift", "shiftNorm"];
ud.ridershipWeightVar = "";            % P carries no ridership column
P.Properties.UserData = ud;

% Information.
info = struct();
info.mode = mode;
info.options = rmfield(opts, "Subgraphs");
info.options.Labels = L;
info.systems = table((1:nSys)', sysName, shortCode, scaleRaw, scale, Nsys, rider, ...
    riderSource, nameSource, VariableNames=["systemIndex", "system", "short", ...
    "scaleLabel", "scale", "N", "ridership", "ridershipSource", "nameSource"]);
info.metrics = table(metricFields(:), metricLabels(:), VariableNames=["field", "label"]);
info.lists = [table(sysName(lists.systemIndex), VariableNames="system"), lists];
info.columns = dict;
info.warnings = warns;

if opts.Verbose && height(T) > 0
    fprintf("topkDiagnostics: %d systems x %d metrics; %d lists per metric (%d excluded, k >= N).\n", ...
        nSys, nMet, sum(lists.included), sum(~lists.included));
    for m = 1:nMet
        q = T.metric == metricLabels(m) & T.listType == "fixed" & T.k == 10;
        if any(q)
            fprintf("  %-12s k = 10: overlap %.3f (chance %.3f), kappa %.3f, shift I->C %.3f, C->I %.3f; unweighted means over %d systems\n", ...
                metricLabels(m), mean(T.overlap(q)), mean(T.overlapChance(q)), ...
                mean(T.kappa(q)), mean(T.shiftI2C(q)), mean(T.shiftC2I(q)), sum(q));
        end
    end
end
end


% =========================================================================
% LOCAL FUNCTIONS
% =========================================================================

function R = local_compare(xI, xC, kList, D, tieTol, persistence, pTags)
%LOCAL_COMPARE  All statistics for one system and one metric. xI and xC
%   are the isolated and connected score columns, kList holds the list
%   sizes to evaluate (all < N), D the number of positions to return, and
%   tieTol, persistence and pTags are TieTol, RBOPersistence and their
%   column tags. R holds topk (one entry per list), full (the full-ranking
%   statistics) and pos (the stations at positions 1..D of each lens and
%   their ranks in the other).
N = numel(xI);
nfI = ~isfinite(xI);
nfC = ~isfinite(xC);
xI(nfI) = -Inf;                          % non-finite scores rank last
xC(nfC) = -Inf;

% --- Positional ranks: stable descending sort, as in Rev1 ---------------------
[~, oI] = sort(xI, "descend");           % oI(r): station at isolated rank r
[~, oC] = sort(xC, "descend");
rI = zeros(N, 1);  rI(oI) = (1:N)';      % rI(i): isolated rank of station i
rC = zeros(N, 1);  rC(oC) = (1:N)';

% --- Tie groups and mid-ranks ----------------------------------------------
tI = local_ties(xI, oI, tieTol);
tC = local_ties(xC, oC, tieTol);

% --- Full rankings ---------------------------------------------------------
F = struct();
d = rI - rC;
F.spearman = 1 - 6*sum(d.^2) / (N*(N^2 - 1));
F.kendall = sum(sign(rI - rI') .* sign(rC - rC'), "all") / (N*(N - 1));
F.spearmanTie = local_pearson(tI.mid, tC.mid);
sgI = sign(tI.mid - tI.mid');
sgC = sign(tC.mid - tC.mid');
F.kendallTie = sum(sgI .* sgC, "all") / sqrt(sum(sgI ~= 0, "all") * sum(sgC ~= 0, "all"));
F.absShiftAll = mean(abs(d)) / N;
F.absShiftAllChance = (N^2 - 1) / (3*N^2);
F.nTiedI = tI.nTied;
F.nTiedC = tC.nTied;
F.nNonFiniteI = sum(nfI);
F.nNonFiniteC = sum(nfC);

% Rank-biased overlap. A station is in both top-d lists iff max(rI, rC) <= d.
Xd = cumsum(accumarray(max(rI, rC), 1, [N 1]));  % |T_I(d) & T_C(d)|, d = 1..N
dd = (1:N)';
for j = 1:numel(persistence)
    p = persistence(j);
    w = (1 - p) * p.^(dd(1:N-1) - 1);      % weights of depths 1..N-1
    tail = p^(N - 1);                       % weight of depths >= N, where A_d = 1
    rbo = sum(w .* Xd(1:N-1) ./ dd(1:N-1)) + tail;
    rboChance = sum(w .* dd(1:N-1) / N) + tail;
    F.("rbo_" + pTags(j)) = rbo;
    F.("rboChance_" + pTags(j)) = rboChance;
    F.("rboCC_" + pTags(j)) = (rbo - rboChance) / (1 - rboChance);
    F.("rboFloor_" + pTags(j)) = tail;
end

% --- Top-k lists -----------------------------------------------------------
nL = numel(kList);
z = nan(nL, 1);
Tk = struct("nOverlap", z, "overlap", z, "overlapChance", z, "overlapMin", z, ...
    "kappa", z, "jaccard", z, "pHyper", z, ...
    "shiftI2C", z, "shiftC2I", z, "absShiftI2C", z, "absShiftC2I", z, ...
    "shiftChance", z, "absShiftChance", z, "aucI2C", z, "aucC2I", z, ...
    "ccShiftI2C", z, "ccShiftC2I", z, "asymShift", z, "asymCCShift", z, ...
    "tieBlockI", z, "tieBlockC", z, "overlapTie", z, "kappaTie", z, ...
    "shiftI2CTie", z, "shiftC2ITie", z, "ccShiftI2CTie", z, "ccShiftC2ITie", z);
for j = 1:nL
    k = kList(j);
    TI = oI(1:k);                            % isolated top-k list
    TC = oC(1:k);                            % connected top-k list
    inC = false(N, 1);
    inC(TC) = true;
    X = sum(inC(TI));                        % |T_I(k) & T_C(k)|
    c = k / N;                               % chance overlap share
    mid = (k + 1) / 2;                       % mean of positions 1..k

    Tk.nOverlap(j) = X;
    Tk.overlap(j) = X / k;
    Tk.overlapChance(j) = c;
    Tk.overlapMin(j) = max(0, 2*k - N) / k;
    Tk.kappa(j) = (X/k - c) / (1 - c);
    Tk.jaccard(j) = X / (2*k - X);
    Tk.pHyper(j) = local_hyperTail(X, N, k);

    dI2C = rI(TI) - rC(TI);                  % Delta r_{I->C} over T_I(k)
    dC2I = rC(TC) - rI(TC);                  % Delta r_{C->I} over T_C(k)
    pos = (1:k)';
    Tk.shiftI2C(j) = mean(dI2C) / N;
    Tk.shiftC2I(j) = mean(dC2I) / N;
    Tk.absShiftI2C(j) = mean(abs(dI2C)) / N;
    Tk.absShiftC2I(j) = mean(abs(dC2I)) / N;
    Tk.shiftChance(j) = (k - N) / (2*N);
    % E|r - U| for U uniform on 1..N, averaged over r = 1..k, divided by N
    Tk.absShiftChance(j) = mean((pos.*(pos - 1) + (N - pos).*(N - pos + 1)) / (2*N)) / N;
    Tk.aucI2C(j) = 1 - (mean(rC(TI)) - mid) / (N - k);
    Tk.aucC2I(j) = 1 - (mean(rI(TC)) - mid) / (N - k);
    Tk.ccShiftI2C(j) = 2*Tk.aucI2C(j) - 1;
    Tk.ccShiftC2I(j) = 2*Tk.aucC2I(j) - 1;
    Tk.asymShift(j) = Tk.shiftC2I(j) - Tk.shiftI2C(j);
    Tk.asymCCShift(j) = Tk.ccShiftC2I(j) - Tk.ccShiftI2C(j);

    % Expectations when tied stations are ordered at random, independently
    % in each lens: inclusion probabilities and mid-ranks.
    [pI, bI] = local_inclusion(tI, k);
    [pC, bC] = local_inclusion(tC, k);
    Tk.tieBlockI(j) = bI;
    Tk.tieBlockC(j) = bC;
    Tk.overlapTie(j) = sum(pI .* pC) / k;
    Tk.kappaTie(j) = (Tk.overlapTie(j) - c) / (1 - c);
    mI2C = sum(pI .* tC.mid) / k;            % expected mean C-rank of T_I(k)
    mC2I = sum(pC .* tI.mid) / k;            % expected mean I-rank of T_C(k)
    Tk.shiftI2CTie(j) = (mid - mI2C) / N;
    Tk.shiftC2ITie(j) = (mid - mC2I) / N;
    Tk.ccShiftI2CTie(j) = 1 - 2*(mI2C - mid) / (N - k);
    Tk.ccShiftC2ITie(j) = 1 - 2*(mC2I - mid) / (N - k);
end

% --- Positions -------------------------------------------------------------
Pos = struct();
Pos.listI = oI(1:D);                         % stations at isolated ranks 1..D
Pos.otherI = rC(Pos.listI);                  % their connected ranks
Pos.listC = oC(1:D);
Pos.otherC = rI(Pos.listC);

R = struct("topk", Tk, "full", F, "pos", Pos);
end

function t = local_ties(x, ord, tolRel)
%LOCAL_TIES  Tie groups of scores x (sorted order ord, descending): group
%   of each station, group sizes and first positions, mid-ranks. Adjacent
%   sorted scores within tolRel * max|finite score| are tied. t holds gS
%   (group of each sorted position), gSize, gStart, grp (group of each
%   station), mid (mid-rank of each station) and nTied.
N = numel(x);
xs = x(ord);
fin = isfinite(xs);
scl = max(abs(xs(fin)));
if isempty(scl) || scl == 0
    scl = 1;
end
same = (xs(2:end) == xs(1:end-1)) | (abs(xs(2:end) - xs(1:end-1)) <= tolRel*scl);
gS = cumsum([true; ~same]);                  % group of each sorted position
nG = gS(end);
gSize = accumarray(gS, 1, [nG 1]);
gStart = [1; cumsum(gSize(1:end-1)) + 1];    % first sorted position of each group
gMid = gStart + (gSize - 1) / 2;             % mean position of each group
t = struct();
t.gS = gS;
t.gSize = gSize;
t.gStart = gStart;
t.grp = zeros(N, 1);
t.grp(ord) = gS;                             % group of each station
t.mid = gMid(t.grp);                         % mid-rank of each station
t.nTied = sum(gSize(gSize > 1));             % stations sharing their score
end

function [pin, block] = local_inclusion(t, k)
%LOCAL_INCLUSION  Probability that each station is in the top-k list when
%   tied stations are ordered at random, and the size of the tied block
%   that straddles the cutoff (0 if none). t is a tie structure of
%   local_ties; pin is N-by-1.
g = t.gS(k);                                 % group holding position k
a = t.gStart(g) - 1;                         % stations in higher groups
b = t.gSize(g);
pin = double(t.grp < g);
pin(t.grp == g) = (k - a) / b;
block = b * (a + b > k);
end

function r = local_pearson(a, b)
%LOCAL_PEARSON  Pearson correlation; NaN if either vector is constant.
%   a and b are vectors of one length.
a = a - mean(a);
b = b - mean(b);
den = sqrt(sum(a.^2) * sum(b.^2));
if den == 0
    r = NaN;
else
    r = sum(a .* b) / den;
end
end

function p = local_hyperTail(x, N, k)
%LOCAL_HYPERTAIL  P(X >= x) for X ~ Hypergeometric(N stations, k listed,
%   k drawn): the chance of an overlap of at least x under random ranking.
lo = max(0, 2*k - N);
if x <= lo
    p = 1;
    return
end
j = (x:k)';
lnC = @(n, r) gammaln(n + 1) - gammaln(r + 1) - gammaln(n - r + 1);
p = min(1, sum(exp(lnC(k, j) + lnC(N - k, k - j) - lnC(N, k))));
end

function L = local_listDefs(Nsys, opts)
%LOCAL_LISTDEFS  Every candidate list considered for each system: fixed k
%   and proportional k = max(MinK, rounding(p*N)); included if k < N.
%   Nsys holds the stations of each system and opts the options; L has one
%   row per system and list: systemIndex, N, listType, listParam, k,
%   kFloored, included and reason.
fixedK = opts.FixedK(:);
shares = opts.PropShares(:);
nPer = numel(fixedK) + numel(shares);
n = numel(Nsys) * nPer;
systemIndex = zeros(n, 1);
listType = strings(n, 1);
listParam = zeros(n, 1);
k = zeros(n, 1);
kFloored = false(n, 1);
r = 0;
for s = 1:numel(Nsys)
    for kk = fixedK'
        r = r + 1;
        systemIndex(r) = s;
        listType(r) = "fixed";
        listParam(r) = kk;
        k(r) = kk;
    end
    for p = shares'
        r = r + 1;
        kRaw = round(p * Nsys(s), 9);    % drop floating-point noise (0.07*100 = 7.0000000000000009)
        switch opts.Rounding
            case "ceil"
                kp = ceil(kRaw);
            case "round"
                kp = round(kRaw);
            otherwise
                kp = floor(kRaw);
        end
        systemIndex(r) = s;
        listType(r) = "proportional";
        listParam(r) = p;
        kFloored(r) = kp < opts.MinK;
        k(r) = max(opts.MinK, kp);
    end
end
N = Nsys(systemIndex);
N = N(:);
included = k < N;
reason = strings(n, 1);
reason(~included) = "k >= N";
L = table(systemIndex, N, listType, listParam, k, kFloored, included, reason);
end

function Tab = local_stackParts(parts)
%LOCAL_STACKPARTS  Stack structs of equal-height columns into one table.
%   parts is a cell of structs with the same fields; Tab has one variable
%   per field (an empty table if parts is empty).
Tab = table();
if isempty(parts)
    return
end
for f = string(fieldnames(parts{1}))'
    cols = cellfun(@(p) p.(f), parts, UniformOutput=false);
    Tab.(f) = vertcat(cols{:});
end
end

function [sc, sy] = local_commonPair(scaleCol, systemCol)
%LOCAL_COMMONPAIR  Scale and system labels shared by every station of a
%   subgraph (interchanges list several), as in splitByScaleSys.m.
%   scaleCol and systemCol are the subgraph's node variables scale and
%   system; sc and sy are "" where no single label is shared.
sc = local_common(local_entries(scaleCol));
sy = local_common(local_entries(systemCol));
end

function v = local_common(entries)
%LOCAL_COMMON  The single label (original case) present in every entry, or
%   "" if there is none or more than one. entries is a cell of string
%   vectors, one per station.
common = lower(entries{1});
for i = 2:numel(entries)
    common = intersect(common, lower(entries{i}), "stable");
end
v = "";
if isscalar(common)
    orig = entries{1};
    v = orig(find(lower(orig) == common, 1));
end
end

function E = local_entries(col)
%LOCAL_ENTRIES  One string vector of labels per station from a node
%   variable whose entries are char, string or cell arrays of char. E is
%   a cell with one string vector per row of col.
n = size(col, 1);
E = cell(n, 1);
for i = 1:n
    if iscell(col)
        val = col{i};
    else
        val = col(i, :);
    end
    if iscell(val)
        E{i} = string(val(:));
    else
        E{i} = string(val);
    end
end
end

function tag = local_pTag(p)
%LOCAL_PTAG  Column tag for an RBO persistence: 0.9 -> "p90", 0.98 ->
%   "p98", 0.995 -> "p995".
if abs(100*p - round(100*p)) < 1e-9
    tag = sprintf("p%02d", round(100*p));
else
    tag = "p" + extractAfter(string(sprintf("%.6g", p)), "0.");
end
end

function msg = local_warn(id, fmt, varargin)
%LOCAL_WARN  Issue a warning and return its text for info.warnings.
%   id is the warning identifier, fmt and varargin its message as for
%   sprintf; msg is the message.
msg = string(sprintf(fmt, varargin{:}));
warning(id, "%s", msg);
end

function C = local_metricCatalog()
%LOCAL_METRICCATALOG  pS fields of the six importance metrics, in the order
%   of E_lbls_all in bosWashMain.m, with their manuscript labels. C has
%   the fields field and label.
C.field = ["degree"; "closeness"; "efficiencyDelta"; "betweenness"; ...
    "rwBetweenness"; "domirank"];
C.label = ["Degree"; "Closeness"; "Efficiency"; "Betweenness"; "RWBC"; "DomiRank"];
end

function C = local_systemCatalog()
%LOCAL_SYSTEMCATALOG  The 15 NEC systems keyed by the (scale, system)
%   labels of G.Nodes; same as local_defaultLayerInfo in buildPEG.m. Short
%   codes match the rshp_<code> node variables (rshpVarNames in
%   bosWashMain.m); names match sysNames in bosWashMain.m. C has the
%   fields scale, system, short, name and rshpVar.
C.scale  = ["Commuter"; "Commuter"; "Commuter"; "Commuter"; "Commuter"; ...
            "Commuter"; "Commuter"; "Commuter"; "National"; "Urban"; ...
            "Urban"; "Urban"; "Urban"; "Urban"; "Urban"];
C.system = ["CT Line"; "LIRR"; "MARC"; "MBTA"; "MetroNorth"; ...
            "NJT"; "Philadelphia"; "VRE"; "Amtrak"; "Baltimore"; ...
            "MBTA"; "NYC"; "PATH"; "Philadelphia"; "WMATA"];
C.short  = ["CTRail"; "LIRR"; "MARC"; "MBTACom"; "MNR"; ...
            "NJT"; "SEPTAReg"; "VRE"; "Amtrak"; "Baltimore"; ...
            "T"; "NYC"; "PATH"; "SEPTAMetro"; "WMATA"];
C.name   = ["CT Rail"; "LIRR"; "MARC"; "MBTA Commuter"; "Metro-North"; ...
            "NJ Transit"; "SEPTA Regional"; "VRE"; "Amtrak"; "MTA (Baltimore)"; ...
            "MBTA Subway"; "NYC Subway"; "PATH"; "SEPTA Metro"; "Washington Metro"];
C.rshpVar = "rshp_" + C.short;
end

function D = local_dictionary(pTags)
%LOCAL_DICTIONARY  Description of every output column (info.columns).
%   role: "id" (identifier), "list" (list definition), "value" (statistic).
%   pTags are the RBO column tags; D has the variables output, role,
%   variable and description.
r = [ ...
 "T", "id",    "system",        "System display name";
 "T", "id",    "systemIndex",   "Position of the system in the input";
 "T", "id",    "scale",         "Scale (Urban, Regional, Intercity)";
 "T", "id",    "N",             "Stations in the system";
 "T", "id",    "ridership",     "System ridership weight (default: sum of its FY2019 station ridership)";
 "T", "id",    "metric",        "Importance metric";
 "T", "list",  "listType",      "fixed (k given) or proportional (k = max(MinK, ceil(p*N)))";
 "T", "list",  "listParam",     "k for fixed lists; the share p for proportional lists";
 "T", "list",  "k",             "List size";
 "T", "list",  "kShare",        "k/N";
 "T", "list",  "kFloored",      "True if a proportional k was raised to MinK";
 "T", "value", "nOverlap",      "X = |T_I(k) & T_C(k)|, stations in both lists";
 "T", "value", "overlap",       "X/k (Rev1 top-k overlap)";
 "T", "value", "overlapChance", "k/N, expected overlap of two random top-k lists";
 "T", "value", "overlapMin",    "max(0, 2k - N)/k, smallest possible overlap";
 "T", "value", "kappa",         "(overlap - k/N)/(1 - k/N): 1 identical, 0 chance, <0 below chance";
 "T", "value", "jaccard",       "X/(2k - X)";
 "T", "value", "pHyper",        "P(X' >= X), X' ~ Hypergeometric(N, k, k); descriptive";
 "T", "value", "shiftI2C",      "Mean of r_I - r_C over T_I(k), divided by N (negative: falls under C)";
 "T", "value", "shiftC2I",      "Mean of r_C - r_I over T_C(k), divided by N (negative: falls under I)";
 "T", "value", "absShiftI2C",   "Mean |r_I - r_C| over T_I(k), divided by N";
 "T", "value", "absShiftC2I",   "Mean |r_C - r_I| over T_C(k), divided by N";
 "T", "value", "shiftChance",   "(k - N)/(2N), expected shiftI2C and shiftC2I under random ranking";
 "T", "value", "absShiftChance","Expected absShiftI2C and absShiftC2I under random ranking";
 "T", "value", "aucI2C",        "P(C ranks a station of T_I(k) above a station outside it)";
 "T", "value", "aucC2I",        "P(I ranks a station of T_C(k) above a station outside it)";
 "T", "value", "ccShiftI2C",    "2*aucI2C - 1 = 1 - shiftI2C/shiftChance: 1 same set, 0 chance, -1 ranked last";
 "T", "value", "ccShiftC2I",    "2*aucC2I - 1 = 1 - shiftC2I/shiftChance";
 "T", "value", "asymShift",     "shiftC2I - shiftI2C (negative: connected lists lose more rank)";
 "T", "value", "asymCCShift",   "ccShiftC2I - ccShiftI2C";
 "T", "value", "tieBlockI",     "Stations in the isolated tied block straddling the cutoff (0 if none)";
 "T", "value", "tieBlockC",     "Stations in the connected tied block straddling the cutoff (0 if none)";
 "T", "value", "overlapTie",    "Expected overlap with ties ordered at random, independently per lens";
 "T", "value", "kappaTie",      "kappa computed from overlapTie";
 "T", "value", "shiftI2CTie",   "Expected shiftI2C with ties ordered at random";
 "T", "value", "shiftC2ITie",   "Expected shiftC2I with ties ordered at random";
 "T", "value", "ccShiftI2CTie", "Expected ccShiftI2C with ties ordered at random";
 "T", "value", "ccShiftC2ITie", "Expected ccShiftC2I with ties ordered at random";
 "F", "id",    "system",        "System display name";
 "F", "id",    "systemIndex",   "Position of the system in the input";
 "F", "id",    "scale",         "Scale (Urban, Regional, Intercity)";
 "F", "id",    "N",             "Stations in the system";
 "F", "id",    "ridership",     "System ridership weight";
 "F", "id",    "metric",        "Importance metric";
 "F", "value", "spearman",      "Spearman correlation of positional ranks (Rev1; ties in node order)";
 "F", "value", "kendall",       "Kendall tau of positional ranks (Rev1)";
 "F", "value", "spearmanTie",   "Spearman correlation, ties at mid-ranks";
 "F", "value", "kendallTie",    "Kendall tau-b, ties at mid-ranks";
 "F", "value", "absShiftAll",   "Mean |r_I - r_C| over all stations, divided by N";
 "F", "value", "absShiftAllChance", "(N^2 - 1)/(3N^2), expected absShiftAll under random ranking";
 "F", "value", "nTiedI",        "Stations whose isolated score is tied with another";
 "F", "value", "nTiedC",        "Stations whose connected score is tied with another";
 "F", "value", "nNonFiniteI",   "Non-finite isolated scores (ranked last)";
 "F", "value", "nNonFiniteC",   "Non-finite connected scores (ranked last)"];
for t = pTags
    pv = "p = 0." + extractAfter(t, "p");
    r = [r; ...
     "F", "value", "rbo_" + t,       "Rank-biased overlap of the complete rankings, " + pv; ...
     "F", "value", "rboChance_" + t, "Expected RBO under random ranking, " + pv; ...
     "F", "value", "rboCC_" + t,     "(RBO - rboChance)/(1 - rboChance), " + pv; ...
     "F", "value", "rboFloor_" + t,  "p^(N-1), smallest possible RBO of complete rankings, " + pv]; %#ok<AGROW>
end
r = [r; ...
 "P", "id",    "system",        "System display name";
 "P", "id",    "systemIndex",   "Position of the system in the input";
 "P", "id",    "scale",         "Scale (Urban, Regional, Intercity)";
 "P", "id",    "N",             "Stations in the system";
 "P", "id",    "metric",        "Importance metric";
 "P", "id",    "direction",     "I2C: list T_I ranked by C; C2I: list T_C ranked by I";
 "P", "id",    "position",      "Rank in the listing lens";
 "P", "id",    "stationIndex",  "Node index of the station in S_k";
 "P", "id",    "station",       "Station name";
 "P", "id",    "rankOther",     "Rank in the other lens";
 "P", "value", "shift",         "position - rankOther";
 "P", "value", "shiftNorm",     "shift/N"];
D = table(r(:, 1), r(:, 2), r(:, 3), r(:, 4), ...
    VariableNames=["output", "role", "variable", "description"]);
end
