function compare = compareLenses(R, cfg)
%COMPARELENSES  Connected against isolated lens: scores, best metrics and ratios.
%
%   compare = COMPARELENSES(R, cfg) is the comparison step of the pipeline
%   (NEC_main.m Section 8; bosWashMain.m Sections 9-11 and the arrays of
%   its supplementary displacement plots). For every performance measure
%   of R.scores (resilienceScores.m) it computes, from FRmatAll and the
%   stress-test curves, the arrays Rev1 computed, under Rev1's names, as
%   fields of compare.<measure>:
%
%   Section 9, scores by lens (rows: layers; columns: metrics)
%     FRmat_rGpGrec, FRmat_rGpLrec, FRmat_rLpGrec, FRmat_rLpLrec   rho_r of
%                 G_C, G_I, S_C, S_I ("rG" corridor, "rL" layer; "pG"
%                 connected, "pL" isolated order)
%     FRmat_rGpGfail, FRmat_rGpLfail, FRmat_rLpGfail, FRmat_rLpLfail  D_f
%     maxv_*, maxi_*   best value and metric index of each layer, for each
%                 of the eight matrices above
%     pctIncrGrec_all, pctIncrGfail_all   100*(G_C - G_I)/G_I, by layer and
%                 metric
%     pctDecrLrec_all, pctDecrLfail_all   100*(S_C - S_I)/S_I
%     pctIncrGrec, pctIncrGfail   the same for each layer's best connected
%                 metric; *_scaleAvg their means by scale (urban, regional,
%                 intercity)
%     maxPctIncGrec, miPctIncGrec, maxPctIncGfail, miPctIncGfail   largest
%                 corridor gain by layer (failure: the first five metrics)
%   Benefit-cost ratios, only if cfg.benefitCost (rev1 preset; comment 6
%   removes them from Rev2):
%     incGr_decLr_rec, incGr_decLr_fail   pctIncrG*_all ./ pctDecrL*_all
%     avgByMetricRec, avgByMetricFail     their mean magnitude by metric
%     maxIncToDecRec    |largest gain / the corresponding local change|,
%                       which Rev1 printed
%     bcrUrbanBetweenness, bcrUrbanRWBC   the two urban BCRs Rev1 printed:
%                       (mean G_C - mean G_I) / (mean S_C - mean S_I) over
%                       the urban layers, in recovery
%   Section 10, the tables of the results workbook
%     avgRes      mean scores of RWBC by lens, scope and phase (sheet
%                 Mean_all), with the largest corridor gain G_maxPctInc and
%                 local loss S_maxPctDec over layers and metrics, in percent
%     Tb          best metric of each layer (sheet Best_metrics), with
%                 oSrecv, oSreci, oSfailv, oSfaili: the value and index of
%                 the metric that minimizes (best G_C - G_C + 1) x
%                 (best S_I - S_C + 1), in recovery and in failure
%     T_rGpGrec, T_rLpGrec, T_rGpGfail, T_rLpGfail, T_rGpLrec, T_rLpLrec,
%     T_rGpLfail, T_rLpLfail   the eight matrices as tables (sheets
%                 rhor_GC, rhor_SC, Df_GC, Df_SC, rhor_GI, rhor_SI, Df_GI,
%                 Df_SI)
%   Section 11, ratios of the recovery sums
%     nNodesS     stations of each layer
%     GsRatio<short>, SsRatio<short>   C/I ratio of the recovery sums of
%                 the corridor and of the layer curves, by layer
%   and, with the layers in the order eOrd:
%     AaAb_<short>   [SsRatio, GsRatio]; AaAb_all the six along dim 3
%     miAaAb      metric of the largest ratio (columns S, G); AaBb_max
%                 both ratios of the metric with the largest G ratio, and
%                 GMaxStrats its label above the layer's name
%     AaAb_max_reg, AaAb_max_urb, AaAb_rwbc_reg, AaAb_rwbc_urb,
%     AaAb_dmrk_urb, AaAb_dmrk_reg   means over the regional and the urban
%                 layers of AaBb_max, AaAb_rwbc and AaAb_dmrk
%     rhor_<short>   rho_r of S_C and G_C; rhor_all, miRhor, rhorGs_max and
%                 rhorSs_max as for AaAb (the pair of the metric with the
%                 largest G_C, and with the largest S_C)
%   Supplementary displacement plots
%     pctChg_GRec, pctChg_GFail, pctChg_SRec, pctChg_SFail   100*(C/I - 1)
%                 by layer and metric, for G and S, recovery and failure
%     pctChgScaleMean  table of their means over layers and metrics by
%                 scale (regional, urban, intercity), the values the text
%                 quotes ("Calculate final metrics in paper")
%   and compare.eOrd, the Rev1 display order of the layers (Amtrak, then
%   the regional and urban systems), with compare.measures, labels, metrics.
%
%   compare.topk compares the two lenses' station orders, which do not
%   depend on the performance measure (topkDiagnostics.m and
%   aggregateBySystem.m; tracker row 21, decisions D19 and D26):
%     T, F, P, info   topkDiagnostics's tables for the run's metrics
%                 (labels necNames().metrics.abbrev): top-k lists (T) of
%                 the sizes cfg.topk.k and of the shares cfg.topk.p, the
%                 latter of at least cfg.topk.floor stations; full rankings
%                 (F); the rank shift at every position (P). info is the
%                 last metric's, with the data dictionary in info.columns,
%                 the run's metrics (info.metrics) and the warnings of all
%     byScale     aggregateBySystem of T, F and of P at positions 1-10:
%                 means over all systems and by scale, unweighted, by
%                 stations and by ridership
%     reported    the columns of T and F that the summaries report: the
%                 positional ones (Rev1's values) under cfg.ranking.ties =
%                 "index", the tie-aware expectations under "random" (D19)
%     shift       Rev1's rank-shift arrays from P (rankShiftArrays.m), one
%                 field per metric suffix (dc, cc, ed, bc, rwbc, dmrk), each
%                 a K-by-2 cell laid out as dChg_arr_<short>: {k,1} C->I,
%                 {k,2} I->C, every station of the layer
%     fig3a       the RWBC arrays of Fig. 3a under their Rev1 names
%                 (bosWashMain.m Section 13): dChgTop10, dChgTop10norm,
%                 dChgAvg, dChgAvgUrb, dChgAvgReg, dChgAvgNorm,
%                 dChgAvgUrbNorm, dChgAvgRegNorm, dChgAvgAll, and k (10)
%   The top-k tables see the values that rankStations.m ranks: rounded to
%   cfg.ranking.significantDigits (D20), with exact equality as the tie
%   rule (TieTol 0), so their tie-aware statistics and the stress tests'
%   permutations (D19) share one definition of a tie. Without rounding
%   (rev1 preset) they see the values as computed, with topkDiagnostics's
%   default tolerance.
%
%   compare.crossSystem is the share of the corridor's modeled trips that
%   cross between rail systems, under both rules of D21
%   (crossSystemShare.m), with the one cfg.crossSystemShare names reported.
%
%   compare.decomposition, when the run measured accessibility (comment 6;
%   tracker row 28), is the common-unit decomposition of
%   accessibilityDecomposition.m: for every layer, metric and phase the
%   change from the isolated to the connected order of the corridor's
%   demand-weighted accessibility, split into the layer's own trips, the
%   trips with one end in the layer and all other trips, all over the same
%   corridor baseline A_G(0), with the secondary check on S{k};
%   compare.decompositionInfo holds A_G(0) and the largest residual of the
%   split. compare.accessibility holds that measure's arrays, as
%   compare.<measure> does for every measure.
%
%   Under cfg.reporting = "absoluteFirst" (the rev2 preset) the step also
%   writes the Rev2 tables:
%     reporting   the reporting rule of D27 (reportingStats.m; tracker row
%                 30): for each measure, phase, scope, metric and scale
%                 group the isolated and connected means, their absolute
%                 difference, the ratio of means, the median and range and
%                 the mean of the per-case changes, unweighted, by stations
%                 and by ridership (comments 2 and 5)
%     quadrants   the sign comparison of comment 6 (quadrantCounts.m;
%                 tracker row 29): rule (cfg.epsilon), epsilon
%                 (cfg.epsilonValue), exact (cases and counts at epsilon =
%                 0) and band (at cfg.epsilonValue once it is set and
%                 positive, else empty); the cases are the system-level
%                 table
%   Under "meanPercent" (the rev1 preset) it writes Rev1's arrays only; the
%   same functions run on any saved run's scores.
%
%   A run of some metrics only (the experiment runner's RWBC-only gravity
%   runs, decision D43; tracker row 35) gets compare.subset = true and the
%   tables that do not need all six metrics, for its own metrics: topk
%   (fig3a only with RWBC), crossSystem, decomposition and, under
%   "absoluteFirst", reporting and quadrants. Rev1's arrays of Sections
%   9-11 compare the six metrics with each other and are left out.
%
%   The avgRes table fills its Metric column with "Efficiency" whatever the
%   measure, as Rev1's did, under "meanPercent", and with the measure's
%   label under "absoluteFirst". The rev1 preset reproduces these arrays of
%   runs A (efficiency) and B (giant component), the rank-shift arrays of
%   runs A (full lists) and C (top 10) and the Fig. 3a arrays bit for bit
%   (decision D32, tier 1).
%
%   R is the run state after the scores step (runPipeline.m): net, rep,
%   od, metrics, curves and scores. cfg is its configuration (necConfig),
%   of which the step reads reporting, benefitCost, crossSystemShare,
%   epsilon, epsilonValue, topk and ranking. An unknown cfg.reporting is
%   the error compareLenses:reporting; an unknown cfg.ranking.ties, the
%   error compareLenses:ties.
%
% See also RESILIENCESCORES, RUNSTRESSTESTS, TOPKDIAGNOSTICS, RANKSHIFTARRAYS,
%          AGGREGATEBYSYSTEM, CROSSSYSTEMSHARE, ACCESSIBILITYDECOMPOSITION,
%          REPORTINGSTATS, QUADRANTCOUNTS, NECNAMES.

% The reporting rule (D27): Rev1's arrays only, or with the Rev2 tables
if ~ismember(cfg.reporting, ["meanPercent", "absoluteFirst"])
    error("compareLenses:reporting", ...
        "Unknown reporting rule ""%s""; use ""meanPercent"" (Rev1) or ""absoluteFirst"" (D27).", cfg.reporting);
end
rev2Tables = cfg.reporting == "absoluteFirst";
nm = necNames();
E_lbls_all = nm.metrics.label.';    % metric labels (bosWashMain.m Section 2)
sysNames = nm.layers.name.';        % layer display names (Section 7)
eOrd = [9 1:8 10:15];               % Amtrak, regional, urban (Section 8)
sysCats = categorical("$\quad$" + sysNames(eOrd));
sysCats = reordercats(sysCats, "$\quad$" + sysNames(eOrd));
S = R.net.S;

% Fields of every run; a run of some metrics only (D43) stops after its
% tables
compare = struct("measures", R.scores.measures, "labels", R.scores.labels, ...
    "metrics", R.scores.metrics, "eOrd", eOrd);
subset = ~all(ismember(nm.metrics.name, string(R.scores.metrics)));
if subset
    % A run of some metrics only: the tables that need no comparison of the
    % six metrics with each other
    compare.subset = true;
    compare.topk = local_topk(R, cfg, nm);
    compare.crossSystem = crossSystemShare(R.od.corridor.T, R.net, cfg.crossSystemShare, R.rep.D);
    if any(R.scores.measures == "accessibility")
        [compare.decomposition, compare.decompositionInfo] = accessibilityDecomposition(R.curves, R.net.layers);
    end
    if rev2Tables
        compare.reporting = reportingStats(R.scores, R.net);
        e = double(cfg.epsilonValue);
        compare.quadrants = struct("rule", cfg.epsilon, "epsilon", e, ...
            "exact", quadrantCounts(R.scores, R.net.layers, 0), "band", []);
        if ~isempty(e) && all(isfinite(e)) && any(e > 0)
            compare.quadrants.band = quadrantCounts(R.scores, R.net.layers, e);
        end
    end
    return
end
% Rev1's arrays of Sections 9-11 and of the displacement plots, by measure;
% E holds the curves under Rev1's suffixes (E_arr_<short>)
for f = 1:numel(R.scores.measures)
    m = R.scores.measures(f);
    FRmatAll = R.scores.(m).FR;
    E = struct();
    for j = 1:height(nm.metrics)
        E.(nm.metrics.short(j)) = R.curves.(m).(nm.metrics.name(j));
    end
    label = "Efficiency";                % Rev1 labelled every measure so
    if rev2Tables
        label = R.scores.labels(f);
    end
    c = local_section9(FRmatAll, cfg.benefitCost);
    c = local_section10(c, E_lbls_all, sysNames, label);
    c = local_section11(c, E, S, eOrd, E_lbls_all, sysCats);
    c = local_displacementArrays(c, FRmatAll, sysNames);
    compare.(m) = c;
end
% The top-k tables (row 21) and the cross-system share (D21), which do not
% depend on the measure; with accessibility, its decomposition (row 28);
% under "absoluteFirst", the reporting rule (row 30) and the quadrant
% counts at 0 and at the band (row 29)
compare.topk = local_topk(R, cfg, nm);
compare.crossSystem = crossSystemShare(R.od.corridor.T, R.net, cfg.crossSystemShare, R.rep.D);
if any(R.scores.measures == "accessibility")
    % Not compare.accessibility: the loop above put that measure's arrays there
    [compare.decomposition, compare.decompositionInfo] = accessibilityDecomposition(R.curves, R.net.layers);
end
if rev2Tables
    compare.reporting = reportingStats(R.scores, R.net);
    e = double(cfg.epsilonValue);
    compare.quadrants = struct("rule", cfg.epsilon, "epsilon", e, ...
        "exact", quadrantCounts(R.scores, R.net.layers, 0), "band", []);
    if ~isempty(e) && all(isfinite(e)) && any(e > 0)
        compare.quadrants.band = quadrantCounts(R.scores, R.net.layers, e);
    end
end
end


function tk = local_topk(R, cfg, nm)
%LOCAL_TOPK  Top-k agreement and rank shifts of the connected and isolated
%   station orders (tracker row 21; replaces the rank-shift block of
%   bosWashMain.m Section 7 and the arithmetic of Section 13). R is the
%   run state, cfg its configuration and nm = necNames(); tk is
%   compare.topk (see the header).

kFig3a = 10;                    % list size of Fig. 3a and Supplementary Fig. 1
L = R.net.layers;
M = nm.metrics;
M = M(ismember(M.name, string(R.metrics.names)), :);   % all six but in a subset run
K = height(L);
opts = {"Subgraphs", R.net.S, "SystemNames", L.name, "Scale", L.scaleLabel, ...
    "RshpVarNames", L.rshpVar, "FixedK", cfg.topk.k, "PropShares", cfg.topk.p, ...
    "PositionDepth", "all"};
if ~isempty(cfg.topk.floor)
    opts = [opts, {"MinK", cfg.topk.floor}];
end
digits = cfg.ranking.significantDigits;
if isinf(digits)
    prep = @(v) v;                                  % Rev1: values as computed
else
    prep = @(v) round(v, digits, "significant");    % D20, as rankStations.m
    opts = [opts, {"TieTol", 0}];
end
[T, F, P, warns] = deal(cell(height(M), 1));
for j = 1:height(M)
    sI = arrayfun(@(k) prep(R.metrics.isolated(k).(M.name(j))), (1:K)', "UniformOutput", false);
    sC = arrayfun(@(k) prep(R.metrics.connectedInLayer(k).(M.name(j))), (1:K)', "UniformOutput", false);
    [T{j}, F{j}, P{j}, info] = topkDiagnostics(sI, sC, opts{:}, "MetricName", M.abbrev(j));
    warns{j} = info.warnings(:);
end
udT = T{1}.Properties.UserData;
udF = F{1}.Properties.UserData;
udP = P{1}.Properties.UserData;
T = vertcat(T{:});  T.Properties.UserData = udT;
F = vertcat(F{:});  F.Properties.UserData = udF;
P = vertcat(P{:});  P.Properties.UserData = udP;
info.metrics = table(M.name, M.abbrev, VariableNames=["field", "label"]);
info.warnings = unique(vertcat(warns{:}), "stable");

% Statistics the summaries report (D19): positional ranks with ties in node
% order (Rev1), or the expectations under random tie-breaking.
switch cfg.ranking.ties
    case "index"
        reported = struct("T", ["overlap", "kappa", "shiftI2C", "shiftC2I", "ccShiftI2C", "ccShiftC2I"], ...
            "F", ["spearman", "kendall", "rboCC_p90", "rboCC_p98"]);
    case "random"
        reported = struct("T", ["overlapTie", "kappaTie", "shiftI2CTie", "shiftC2ITie", ...
            "ccShiftI2CTie", "ccShiftC2ITie"], ...
            "F", ["spearmanTie", "kendallTie", "rboCC_p90", "rboCC_p98"]);
    otherwise
        error("compareLenses:ties", "Unknown ranking.ties ""%s"".", cfg.ranking.ties);
end

tk = struct("T", T, "F", F, "P", P, "info", info, "reported", reported);
tk.byScale = struct("T", aggregateBySystem(T), "F", aggregateBySystem(F), ...
    "P", aggregateBySystem(P(P.position <= kFig3a, :)));

% Rev1's rank-shift arrays, every station (dChg_arr_<short>)
tk.shift = struct();
for j = 1:height(M)
    tk.shift.(M.short(j)) = rankShiftArrays(P, M.abbrev(j));
end
if ~isfield(tk.shift, "rwbc")
    return                      % Fig. 3a is RWBC's
end

% Fig. 3a: RWBC, top 10 (bosWashMain.m Section 13, its arithmetic unchanged)
dChg_arr_rwbc = tk.shift.rwbc;
S = R.net.S;
% dChg_arr_rwbc: Col 1 = C2I, Col 2 = I2C
dChgTop10 = cellfun(@(x,y) [y(1:10), x(1:10)], dChg_arr_rwbc(:,1), dChg_arr_rwbc(:,2),  'UniformOutput', false);
dChgTop10 = cat(3, dChgTop10{:});
% Normalize rank shift magnitudes by number of stations (nodes) in each RTN
dChgTop10norm = cellfun(@(x,y,z) [y(1:10), x(1:10)]./height(z.Nodes), dChg_arr_rwbc(:,1), dChg_arr_rwbc(:,2), S,  'UniformOutput', false);
dChgTop10norm = cat(3, dChgTop10norm{:});
dChgAvg = mean(dChgTop10, 3); % Get average rank shifts across all RTNs
dChgAvgUrb = mean(dChgTop10(:, :, 10:end), 3); % Avg rank shifts by scale: urban (10-15), regional (1-8)
dChgAvgReg = mean(dChgTop10(:, :, 1:8), 3);
dChgAvgNorm = mean(dChgTop10norm, 3);
dChgAvgUrbNorm = mean(dChgTop10norm(:, :, 10:end), 3);
dChgAvgRegNorm = mean(dChgTop10norm(:, :, 1:8), 3);
dChgAvgAll = 100.*mean(dChgAvgNorm, 1); % Cited in body of paper
% Avg I->C rank shift: -14.13%; C->I: -23.35% (run A; the text's -14.1% and
% -23.4%). Rev1's comment here (-29.97% and -8.00%) matched no run of the
% Rev1 reference (stale, like the published Fig. 3a).
tk.fig3a = struct("dChgTop10", dChgTop10, "dChgTop10norm", dChgTop10norm, ...
    "dChgAvg", dChgAvg, "dChgAvgUrb", dChgAvgUrb, "dChgAvgReg", dChgAvgReg, ...
    "dChgAvgNorm", dChgAvgNorm, "dChgAvgUrbNorm", dChgAvgUrbNorm, ...
    "dChgAvgRegNorm", dChgAvgRegNorm, "dChgAvgAll", dChgAvgAll, "k", kFig3a);
end


function c = local_section9(FRmatAll, benefitCost)
%LOCAL_SECTION9  bosWashMain.m Section 9, Analysis of results.
%   FRmatAll is K-by-4-by-6-by-2 (resilienceScores.m); benefitCost adds
%   the benefit-cost ratios; c holds the arrays of Section 9 (header).

% FR: double of size [(num systems) X (G_global, G_local, S_global,
% S_local) X (num strategies/metrics) X (recov phase, fail phase)]. In the
% names below, R-G and R-L (rG, rL) are the corridor and the layer score,
% S-G and S-L (pG, pL) the connected (global) and the isolated (local)
% station order.
FRmat_rGpGrec = squeeze(FRmatAll(:,1,:,1)); % R-G + S-G + recovery
FRmat_rGpLrec = squeeze(FRmatAll(:,2,:,1)); % R-G + S-L + recovery
FRmat_rGpGfail = squeeze(FRmatAll(:,1,:,2)); % R-G + S-G + failure
FRmat_rGpLfail = squeeze(FRmatAll(:,2,:,2)); % R-G + S-L + failure

FRmat_rLpGrec = squeeze(FRmatAll(:,3,:,1)); % R-L + S-G + recovery
FRmat_rLpLrec = squeeze(FRmatAll(:,4,:,1)); % R-L + S-L + recovery
FRmat_rLpGfail = squeeze(FRmatAll(:,3,:,2)); % R-L + S-G + failure
FRmat_rLpLfail = squeeze(FRmatAll(:,4,:,2)); % R-L + S-L + failure

% Metrics that maximize R-G
[maxv_rGpGrec, maxi_rGpGrec] = max(FRmat_rGpGrec, [], 2);
[maxv_rGpLrec, maxi_rGpLrec] = max(FRmat_rGpLrec, [], 2);
[maxv_rGpGfail, maxi_rGpGfail] = max(FRmat_rGpGfail, [], 2);
[maxv_rGpLfail, maxi_rGpLfail] = max(FRmat_rGpLfail, [], 2);

% Metrics that maximize R-L
[maxv_rLpGrec, maxi_rLpGrec] = max(FRmat_rLpGrec, [], 2);
[maxv_rLpLrec, maxi_rLpLrec] = max(FRmat_rLpLrec, [], 2);
[maxv_rLpGfail, maxi_rLpGfail] = max(FRmat_rLpGfail, [], 2);
[maxv_rLpLfail, maxi_rLpLfail] = max(FRmat_rLpLfail, [], 2);

% Compare efficacy of S-G vs. S-L for all metrics
pctIncrGrec_all = 100.*(FRmat_rGpGrec-FRmat_rGpLrec)./FRmat_rGpLrec;
pctIncrGfail_all = 100.*(FRmat_rGpGfail-FRmat_rGpLfail)./FRmat_rGpLfail;
pctDecrLrec_all = 100.*(FRmat_rLpGrec-FRmat_rLpLrec)./FRmat_rLpLrec;
pctDecrLfail_all = 100.*(FRmat_rLpGfail-FRmat_rLpLfail)./FRmat_rLpLfail;

% Recov: Percent increase in R-G: best S-G metric vs. corresponding S-L metric
% Intercity: 12.1401% | urban: 15.1398% | regional: 21.4498%
pctIncrGrec = 100*(maxv_rGpGrec-FRmat_rGpLrec(sub2ind(size(FRmat_rGpLrec), ...
    1:size(FRmat_rGpLrec,1), maxi_rGpGrec'))')./FRmat_rGpLrec(sub2ind(size(FRmat_rGpLrec), 1:size(FRmat_rGpLrec,1), maxi_rGpGrec'))';
pctIncrGrec_scaleAvg = [mean(pctIncrGrec(10:15)), mean(pctIncrGrec(1:8)), pctIncrGrec(9)];

% Failure: Percent increase in R-G: best S-G metric vs. corresponding S-L metric
% Intercity: 22.8085% | urban: 132.2046% | regional: 40.7541%
pctIncrGfail = 100*(maxv_rGpGfail-FRmat_rGpLfail(sub2ind(size(FRmat_rGpLfail), ...
    1:size(FRmat_rGpLfail,1), maxi_rGpGfail'))')./FRmat_rGpLfail(sub2ind(size(FRmat_rGpLfail), 1:size(FRmat_rGpLfail,1), maxi_rGpGfail'))';
pctIncrGfail_scaleAvg = [mean(pctIncrGfail(10:15)), mean(pctIncrGfail(1:8)), pctIncrGfail(9)];

[maxPctIncGrec, miPctIncGrec] = max(pctIncrGrec_all,[],2); % Maximum increase in R (recovery)
[maxPctIncGfail, miPctIncGfail] = max(pctIncrGfail_all(:,1:5),[],2); % Maximum increase in R (failure)

c = struct();
c.FRmat_rGpGrec = FRmat_rGpGrec;
c.FRmat_rGpLrec = FRmat_rGpLrec;
c.FRmat_rGpGfail = FRmat_rGpGfail;
c.FRmat_rGpLfail = FRmat_rGpLfail;
c.FRmat_rLpGrec = FRmat_rLpGrec;
c.FRmat_rLpLrec = FRmat_rLpLrec;
c.FRmat_rLpGfail = FRmat_rLpGfail;
c.FRmat_rLpLfail = FRmat_rLpLfail;
c.maxv_rGpGrec = maxv_rGpGrec;
c.maxi_rGpGrec = maxi_rGpGrec;
c.maxv_rGpLrec = maxv_rGpLrec;
c.maxi_rGpLrec = maxi_rGpLrec;
c.maxv_rGpGfail = maxv_rGpGfail;
c.maxi_rGpGfail = maxi_rGpGfail;
c.maxv_rGpLfail = maxv_rGpLfail;
c.maxi_rGpLfail = maxi_rGpLfail;
c.maxv_rLpGrec = maxv_rLpGrec;
c.maxi_rLpGrec = maxi_rLpGrec;
c.maxv_rLpLrec = maxv_rLpLrec;
c.maxi_rLpLrec = maxi_rLpLrec;
c.maxv_rLpGfail = maxv_rLpGfail;
c.maxi_rLpGfail = maxi_rLpGfail;
c.maxv_rLpLfail = maxv_rLpLfail;
c.maxi_rLpLfail = maxi_rLpLfail;
c.pctIncrGrec_all = pctIncrGrec_all;
c.pctIncrGfail_all = pctIncrGfail_all;
c.pctDecrLrec_all = pctDecrLrec_all;
c.pctDecrLfail_all = pctDecrLfail_all;
c.pctIncrGrec = pctIncrGrec;
c.pctIncrGrec_scaleAvg = pctIncrGrec_scaleAvg;
c.pctIncrGfail = pctIncrGfail;
c.pctIncrGfail_scaleAvg = pctIncrGfail_scaleAvg;
c.maxPctIncGrec = maxPctIncGrec;
c.miPctIncGrec = miPctIncGrec;
c.maxPctIncGfail = maxPctIncGfail;
c.miPctIncGfail = miPctIncGfail;

if benefitCost
    % Benefit-cost ratios: the change in R-G over the change in R-L, both in
    % percent from S-L to S-G, i.e., BCR = dRG/dRL
    incGr_decLr_rec = pctIncrGrec_all./pctDecrLrec_all;
    incGr_decLr_fail = pctIncrGfail_all./pctDecrLfail_all;
    avgByMetricRec = mean(abs(incGr_decLr_rec),1); % average R for each metric, recovery
    avgByMetricFail = mean(abs(incGr_decLr_fail),1); % average R for each metric, failure
    maxIncToDecRec = abs(maxPctIncGrec./arrayfun(@(xi,yi) pctDecrLrec_all(xi,yi), (1:size(miPctIncGrec,1))', miPctIncGrec));
    % BC and RWBC, recov: (GC - GI)/(SC - SI) of the means over the urban
    % layers (10-15)
    BCRfun = @(y2,y1,x2,x1) (y2-y1)/(x2-x1);
    % Unweighted betweenness BCR
    bcrUrbanBetweenness = BCRfun(mean(FRmat_rGpGrec(10:15, 4)), mean(FRmat_rGpLrec(10:15, 4)), mean(FRmat_rLpGrec(10:15, 4)), mean(FRmat_rLpLrec(10:15, 4)));
    % RWBC BCR
    bcrUrbanRWBC = BCRfun(mean(FRmat_rGpGrec(10:15, 5)), mean(FRmat_rGpLrec(10:15, 5)), mean(FRmat_rLpGrec(10:15, 5)), mean(FRmat_rLpLrec(10:15, 5)));
    c.incGr_decLr_rec = incGr_decLr_rec;
    c.incGr_decLr_fail = incGr_decLr_fail;
    c.avgByMetricRec = avgByMetricRec;
    c.avgByMetricFail = avgByMetricFail;
    c.maxIncToDecRec = maxIncToDecRec;
    c.bcrUrbanBetweenness = bcrUrbanBetweenness;
    c.bcrUrbanRWBC = bcrUrbanRWBC;
end
end


function c = local_section10(c, E_lbls_all, sysNames, label)
%LOCAL_SECTION10  bosWashMain.m Section 10, the tables of the results workbook.
%   c holds the arrays of local_section9, E_lbls_all the metric labels and
%   sysNames the layer names; label names the measure in avgRes (Rev1:
%   "Efficiency" for every measure). The tables are added to c.

FRmat_rGpGrec = c.FRmat_rGpGrec; FRmat_rGpLrec = c.FRmat_rGpLrec;
FRmat_rGpGfail = c.FRmat_rGpGfail; FRmat_rGpLfail = c.FRmat_rGpLfail;
FRmat_rLpGrec = c.FRmat_rLpGrec; FRmat_rLpLrec = c.FRmat_rLpLrec;
FRmat_rLpGfail = c.FRmat_rLpGfail; FRmat_rLpLfail = c.FRmat_rLpLfail;

avgRes = table();
avgRes.Phase = ["Failure (D_f)"; "Recovery (rho_r)"];
avgRes.Metric(1:2) = deal(label);
[avgRes.SI, avgRes.SC, avgRes.GI, avgRes.GC, avgRes.G_maxPctInc, ...
    avgRes.S_maxPctDec] = deal(zeros(numel(avgRes.Phase),1));

% Efficiency ==============================================================
% The statements run for every measure; the quotes and the values are
% Rev1's, for efficiency (run A).
% "Under the baseline RWBC model, connected sequencing increased the mean
% corridor recovery score from 0.7717 to 0.9202, a 19.2% relative gain."
avgRes.GC(2) = mean(FRmat_rGpGrec(:,5)); %  0.9202
avgRes.GI(2) = mean(FRmat_rGpLrec(:,5)); % 0.7717

% "It also increased the corridor failure-phase criticality score,
% $D_f=1-rho_f$, from 0.2237 to 0.3023, a 35.1% gain in the ability..."
avgRes.GC(1) = mean(FRmat_rGpGfail(:,5));  % 0.3023
avgRes.GI(1) = mean(FRmat_rGpLfail(:,5)); % 0.2237

% "the mean local recovery score declined from 0.3921 to 0.3278 under
% connected sequencing, a 16.3% relative loss..."
avgRes.SC(2) = mean(FRmat_rLpGrec(:,5)); % 0.3278
avgRes.SI(2) = mean(FRmat_rLpLrec(:,5)); % 0.3921

% "...while the mean local failure-phase score was effectively unchanged."
% (0.0379% relative loss)
avgRes.SC(1) = mean(FRmat_rLpGfail(:,5)); % 0.7915
avgRes.SI(1) = mean(FRmat_rLpLfail(:,5)); % 0.7918

% "Across scales and metrics, connected ranking improved corridor outcomes
% by up to approximately 74% in the recovery phase"
avgRes.G_maxPctInc(2) = max((FRmat_rGpGrec./FRmat_rGpLrec) - 1, [], "all").*100; % 74.0547%

% "Across scales and metrics, connected ranking improved corridor outcomes
% by up to approximately 846% in the failure phase"
avgRes.G_maxPctInc(1) = max((FRmat_rGpGfail./FRmat_rGpLfail) - 1, [], "all").*100; % 845.9697
% (run A; Rev1's comment had 846.9697, a typo)

% System tradeoffs: the largest relative local loss, 100*(1 - S_C/S_I)
avgRes.S_maxPctDec(2) = max((1 - (FRmat_rLpGrec./FRmat_rLpLrec)).*100, [], "all");
avgRes.S_maxPctDec(1) = max((1 - (FRmat_rLpGfail./FRmat_rLpLfail)).*100, [], "all");


% GCC =====================================================================
% Rev1's notes for the giant component (run B), with the text they checked.
% The statements above give, on that measure's scores (compare.gcc.avgRes):
% "Under the baseline RWBC model, connected sequencing increased the mean
% corridor recovery score from 0.8231 to 0.9494, a 15.34% relative gain."
% GC(2) 0.9494, GI(2) 0.8231
% "It also increased the corridor failure-phase criticality score,
% $D_f=1-rho_f$, from 0.1750 to 0.2386, a 36.34% gain in the ability..."
% GC(1) 0.2386, GI(1) 0.1750
% "the mean local recovery score declined from 0.4805 to 0.3951 under
% connected sequencing, a 17.77% relative loss..."
% SC(2) 0.3951, SI(2) 0.4805
% "...while the mean local failure-phase score was effectively unchanged."
% SC(1) 0.7874, SI(1) 0.7849 (0.32% relative gain, actually)
% Rev1's range checks, as fractions, of G_C/G_I - 1 and 1 - S_C/S_I:
% "Across scales and metrics, connected ranking improved corridor outcomes
% by approximately 0.75-47.14% in the recovery phase"
% G_C/G_I - 1 in recovery, metrics 1-6: max 0.7405, min 0.0
% "Across scales and metrics, connected ranking improved corridor outcomes
% by approximately -1.53-1,355.7% in the failure phase"
% G_C/G_I - 1 in failure, metrics 1-5: max 13.5565, min -0.0153
% System tradeoffs, 1 - S_C/S_I in recovery, metrics 1-5: max 0.5209,
% min -0.4799

% Best metrics by system, maximizes corridor performance
Tb = table();
Tb.System = sysNames';
Tb.prGC = arrayfun(@(x) E_lbls_all(x), c.maxi_rGpGrec);
Tb.prSC = arrayfun(@(x) E_lbls_all(x), c.maxi_rLpGrec);
Tb.prGI = arrayfun(@(x) E_lbls_all(x), c.maxi_rGpLrec);
Tb.prSI = arrayfun(@(x) E_lbls_all(x), c.maxi_rLpLrec);
Tb.pfGC = arrayfun(@(x) E_lbls_all(x), c.maxi_rGpGfail);
Tb.pfSC = arrayfun(@(x) E_lbls_all(x), c.maxi_rLpGfail);
Tb.pfGI = arrayfun(@(x) E_lbls_all(x), c.maxi_rGpLfail);
Tb.pfSI = arrayfun(@(x) E_lbls_all(x), c.maxi_rLpLfail);

% Compromise metric of each layer (Rev1): the metric p' that minimizes
% (p**(GC) - p'(GC) + 1) X (p*(SI) - p'(SC) + 1), where p** and p* are the
% metrics of the largest G_C and of the largest S_I: the corridor score's
% shortfall from the best connected-order score times the layer's
% connected-order shortfall from its best isolated-order score, in
% recovery and in failure. c gets its value (oS*v) and index (oS*i); Tb's
% oSrecv and oSfailv columns, its label.
[oSrecv, oSreci] = min((c.maxv_rGpGrec - FRmat_rGpGrec + 1) .* (c.maxv_rLpLrec - FRmat_rLpGrec + 1), [], 2);
[oSfailv, oSfaili] = min((c.maxv_rGpGfail - FRmat_rGpGfail + 1) .* (c.maxv_rLpLfail - FRmat_rLpGfail + 1), [], 2);
Tb.oSrecv = arrayfun(@(x) E_lbls_all(x), oSreci);
Tb.oSfailv = arrayfun(@(x) E_lbls_all(x), oSfaili);
Tb.maxv_rGpGrec = c.maxv_rGpGrec;
Tb.maxi_rGpGrec = c.maxi_rGpGrec;
Tb.maxv_rLpLrec = c.maxv_rLpLrec;
Tb.maxi_rLpLrec = c.maxi_rLpLrec;

c.avgRes = avgRes;
c.Tb = Tb;
c.oSrecv = oSrecv; c.oSreci = oSreci;
c.oSfailv = oSfailv; c.oSfaili = oSfaili;

% Tables of all normalized rho_r and D_f results by metric and system
c.T_rGpGrec = array2table(FRmat_rGpGrec, VariableNames=E_lbls_all);
c.T_rLpGrec = array2table(FRmat_rLpGrec, VariableNames=E_lbls_all);
c.T_rGpGfail = array2table(FRmat_rGpGfail, VariableNames=E_lbls_all);
c.T_rLpGfail = array2table(FRmat_rLpGfail, VariableNames=E_lbls_all);
c.T_rGpLfail = array2table(FRmat_rGpLfail, VariableNames=E_lbls_all);
c.T_rLpLfail = array2table(FRmat_rLpLfail, VariableNames=E_lbls_all);
c.T_rLpLrec = array2table(FRmat_rLpLrec, VariableNames=E_lbls_all);
c.T_rGpLrec = array2table(FRmat_rGpLrec, VariableNames=E_lbls_all);
end


function c = local_section11(c, E, S, eOrd, E_lbls_all, sysCats)
%LOCAL_SECTION11  bosWashMain.m Section 11, More analysis of results.
%   E holds the curves of each metric under its Rev1 suffix (E.rwbc is
%   E_arr_rwbc, and so on), S the layer subgraphs, eOrd the display order,
%   E_lbls_all the metric labels and sysCats the layer names in the order
%   eOrd. The arrays are added to c.

nNodesS = cellfun(@(x) height(x.Nodes), S);

% Recovery phase (Rev1's AbRatio, defined here and never used, is dropped).
% AaRatio: rho_r of row 1 of each curve, the connected order; AaAbRatio:
% the ratio of the recovery sums of row 1 to row 2, connected to isolated
AaRatio = @(x) cellfun(@(y) sum(y(1, ((numel(y(1,:))+1)/2):end))/((numel(y(1,:))+1)/2), x);
AaAbRatio = @(x) cellfun(@(y) (sum(y(1, ((numel(y(1,:))+1)/2):end)) / sum(y(2, ((numel(y(2,:))+1)/2):end))), x);

% S-G/S-L ratios by layer: GsRatio of the corridor score (R-G), SsRatio of
% the layer score (R-L)
GsRatiorwbc = AaAbRatio(E.rwbc(:,1)); SsRatiorwbc = AaAbRatio(E.rwbc(:,2));
GsRatiobc = AaAbRatio(E.bc(:,1)); SsRatiobc = AaAbRatio(E.bc(:,2));
GsRatiocc = AaAbRatio(E.cc(:,1)); SsRatiocc = AaAbRatio(E.cc(:,2));
GsRatiodc = AaAbRatio(E.dc(:,1)); SsRatiodc = AaAbRatio(E.dc(:,2));
GsRatioed = AaAbRatio(E.ed(:,1)); SsRatioed = AaAbRatio(E.ed(:,2));
GsRatiodmrk = AaAbRatio(E.dmrk(:,1)); SsRatiodmrk = AaAbRatio(E.dmrk(:,2));

% Summary stats (recovery), layers in the order eOrd
% AaAb: [SsRatio, GsRatio], i.e. (R-L+S-G)/(R-L+S-L) and (R-G+S-G)/(R-G+S-L)
AaAb_rwbc = [SsRatiorwbc(eOrd), GsRatiorwbc(eOrd)];
AaAb_bc = [SsRatiobc(eOrd), GsRatiobc(eOrd)];
AaAb_cc = [SsRatiocc(eOrd), GsRatiocc(eOrd)];
AaAb_dc = [SsRatiodc(eOrd), GsRatiodc(eOrd)];
AaAb_ed = [SsRatioed(eOrd), GsRatioed(eOrd)];
AaAb_dmrk = [SsRatiodmrk(eOrd), GsRatiodmrk(eOrd)];

% The six metrics along dim 3 (necNames order); the metric of the largest
% ratio (columns S, G) and the labels of the corridor's best
AaAb_all = cat(3, AaAb_dc, AaAb_cc, AaAb_ed, AaAb_bc, AaAb_rwbc, AaAb_dmrk);
[~, miAaAb] = max(AaAb_all, [], 3);
GMaxStrats = [E_lbls_all(miAaAb(:,2)); string(sysCats)];

% Both ratios of the metric with the largest G ratio, and means over the
% regional (eOrd rows 2-9, layers 1-8) and the urban (rows 10-15) layers
AaBb_max = cell2mat(arrayfun(@(ii) AaAb_all(ii,:,miAaAb(ii,2)), (1:size(AaAb_all,1))', 'UniformOutput', false));
AaAb_max_reg = mean(AaBb_max(2:9,:), 1);
AaAb_max_urb = mean(AaBb_max(10:15,:), 1);
AaAb_rwbc_reg = mean(AaAb_rwbc(2:9,:), 1);
AaAb_rwbc_urb = mean(AaAb_rwbc(10:15,:), 1);
AaAb_dmrk_urb = mean(AaAb_dmrk(10:15,:), 1);
AaAb_dmrk_reg = mean(AaAb_dmrk(2:9,:), 1);

% rho_r (rhor): integrated recov resilience normalized by timesteps, of the
% connected order on S{k} and on G (columns), layers in the order eOrd
rhor_rwbc = [AaRatio(E.rwbc(eOrd,2)), AaRatio(E.rwbc(eOrd,1))];
rhor_bc = [AaRatio(E.bc(eOrd,2)), AaRatio(E.bc(eOrd,1))];
rhor_dc = [AaRatio(E.dc(eOrd,2)), AaRatio(E.dc(eOrd,1))];
rhor_cc = [AaRatio(E.cc(eOrd,2)), AaRatio(E.cc(eOrd,1))];
rhor_ed = [AaRatio(E.ed(eOrd,2)), AaRatio(E.ed(eOrd,1))];
rhor_dmrk = [AaRatio(E.dmrk(eOrd,2)), AaRatio(E.dmrk(eOrd,1))];

% The six metrics along dim 3; the [S, G] pair of the metric with the
% largest G value (rhorGs_max) and with the largest S value (rhorSs_max)
rhor_all = cat(3, rhor_dc, rhor_cc, rhor_ed, rhor_bc, rhor_rwbc, rhor_dmrk);
[~, miRhor] = max(rhor_all, [], 3);
rhorGs_max = cell2mat(arrayfun(@(ii) rhor_all(ii,:,miRhor(ii,2)), (1:size(rhor_all,1))', 'UniformOutput', false));
rhorSs_max = cell2mat(arrayfun(@(ii) rhor_all(ii,:,miRhor(ii,1)), (1:size(rhor_all,1))', 'UniformOutput', false));

c.nNodesS = nNodesS;
c.GsRatiorwbc = GsRatiorwbc;
c.SsRatiorwbc = SsRatiorwbc;
c.GsRatiobc = GsRatiobc;
c.SsRatiobc = SsRatiobc;
c.GsRatiocc = GsRatiocc;
c.SsRatiocc = SsRatiocc;
c.GsRatiodc = GsRatiodc;
c.SsRatiodc = SsRatiodc;
c.GsRatioed = GsRatioed;
c.SsRatioed = SsRatioed;
c.GsRatiodmrk = GsRatiodmrk;
c.SsRatiodmrk = SsRatiodmrk;
c.AaAb_rwbc = AaAb_rwbc;
c.AaAb_bc = AaAb_bc;
c.AaAb_cc = AaAb_cc;
c.AaAb_dc = AaAb_dc;
c.AaAb_ed = AaAb_ed;
c.AaAb_dmrk = AaAb_dmrk;
c.AaAb_all = AaAb_all;
c.miAaAb = miAaAb;
c.GMaxStrats = GMaxStrats;
c.AaBb_max = AaBb_max;
c.AaAb_max_reg = AaAb_max_reg;
c.AaAb_max_urb = AaAb_max_urb;
c.AaAb_rwbc_reg = AaAb_rwbc_reg;
c.AaAb_rwbc_urb = AaAb_rwbc_urb;
c.AaAb_dmrk_urb = AaAb_dmrk_urb;
c.AaAb_dmrk_reg = AaAb_dmrk_reg;
c.rhor_rwbc = rhor_rwbc;
c.rhor_bc = rhor_bc;
c.rhor_dc = rhor_dc;
c.rhor_cc = rhor_cc;
c.rhor_ed = rhor_ed;
c.rhor_dmrk = rhor_dmrk;
c.rhor_all = rhor_all;
c.miRhor = miRhor;
c.rhorGs_max = rhorGs_max;
c.rhorSs_max = rhorSs_max;
end


function c = local_displacementArrays(c, FRmatAll, sysNames)
%LOCAL_DISPLACEMENTARRAYS  The arrays of bosWashMain.m's supplementary
%   displacement plots ("All displacement plots") and their scale means.
%   FRmatAll is K-by-4-by-6-by-2 and sysNames the layer names; the arrays
%   are added to c.

% 100*(C/I - 1) by layer and metric: NoN the connected and Indv the
% isolated order, of the corridor (Gs) and the layer (Ss) scores, in
% recovery (R) and failure (F)
pIdx = 1:6;
[pctChg_GRec, pctChg_GFail, pctChg_SRec, pctChg_SFail] = deal(zeros(numel(sysNames), numel(pIdx)));
for ii = 1:numel(pIdx)
    GsNoNR = FRmatAll(:, 1, pIdx(ii), 1); GsNoNF = FRmatAll(:, 1, pIdx(ii), 2);
    GsIndvR = FRmatAll(:, 2, pIdx(ii), 1); GsIndvF = FRmatAll(:, 2, pIdx(ii), 2);
    SsNoNR = FRmatAll(:, 3, pIdx(ii), 1); SsNoNF = FRmatAll(:, 3, pIdx(ii), 2);
    SsIndvR = FRmatAll(:, 4, pIdx(ii), 1); SsIndvF = FRmatAll(:, 4, pIdx(ii), 2);

    pctChg_GRec(:,ii) = 100.*(GsNoNR./GsIndvR -1);
    pctChg_GFail(:,ii) = 100.*(GsNoNF./GsIndvF -1);
    pctChg_SRec(:,ii) = 100.*(SsNoNR./SsIndvR -1);
    pctChg_SFail(:,ii) = 100.*(SsNoNF./SsIndvF -1);
end
c.pctChg_GRec = pctChg_GRec;
c.pctChg_GFail = pctChg_GFail;
c.pctChg_SRec = pctChg_SRec;
c.pctChg_SFail = pctChg_SFail;

% Means over the layers of each scale and the six metrics, as the comments
% of "Calculate final metrics in paper" compute them (scaleInds of Section 14)
scaleInds = {1:8, 10:15, 9};
scaleMean = @(x) cellfun(@(idx) mean(x(idx',:), "all"), scaleInds);
M = [scaleMean(pctChg_GRec); scaleMean(pctChg_GFail); scaleMean(pctChg_SRec); scaleMean(pctChg_SFail)];
c.pctChgScaleMean = array2table(M, VariableNames=["Regional", "Urban", "Intercity"], ...
    RowNames=["G recovery", "G failure", "S recovery", "S failure"]);
end
