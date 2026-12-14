function tests = testTopkDiagnostics
%TESTTOPKDIAGNOSTICS  Unit tests of topkDiagnostics.m, aggregateBySystem.m and rankShiftArrays.m.
%
%   results = runtests("tests/testTopkDiagnostics.m");
%   table(results)
%
%   tests = TESTTOPKDIAGNOSTICS() returns the tests of this function-based
%   test file (functiontests): every local function whose name starts with
%   "test", each called with the test case tc after setupOnce.
%
%   The top-k diagnostics of the two lenses' rankings (tracker row 3;
%   comment 5) are checked against hand-computed values, exact
%   identities, Monte Carlo expectations (chance levels and random
%   tie-breaking), corr and hygecdf (Statistics and Machine Learning
%   Toolbox; those two tests are skipped without it), the list definitions,
%   input validation and the aggregation weights. rankShiftArrays.m, which
%   rebuilds Rev1's rank-shift arrays from the position table (tracker row
%   21), is checked by hand and against alluvTopk.m.
%
%   Three tests read Rev1 files that git does not track and are skipped
%   if a file is missing: testRev1Reproduction and
%   testRankShiftArraysMatchAlluvTopk read data/GCC_workspace_24July2026.mat,
%   and testMatchesGMRSABaseline reads it and results/GMRSA_rankShiftTbl.csv.
%   They would carry the tag Regression, but a function-based test cannot
%   carry test tags, so the file is untagged: the default unit suite of
%   NEC_runTests.m runs it, and those three tests run only where the files
%   exist. Runs in well under a minute.
%
% See also TOPKDIAGNOSTICS, AGGREGATEBYSYSTEM, RANKSHIFTARRAYS, ALLUVTOPK,
%          NEC_RUNTESTS.

tests = functiontests(localfunctions);
end

function setupOnce(tc)
%SETUPONCE  The repository root and the NEC code folders on the path, once.
%   SETUPONCE(tc) keeps the root in tc.TestData.root; the framework removes
%   the path fixtures after the last test.
root = fileparts(fileparts(mfilename("fullpath")));   % the repository root
tc.TestData.root = root;
tc.applyFixture(matlab.unittest.fixtures.PathFixture(root));   % necPaths.m
[~, folders] = necPaths(Add=false);                   % the NEC code folders (tracker row 18)
tc.applyFixture(matlab.unittest.fixtures.PathFixture(folders));
end


%% Hand-computed example ---------------------------------------------------
function testHandComputedExample(tc)
%TESTHANDCOMPUTEDEXAMPLE  T, F and P of a six-station example, worked by hand.
%   Stations 1-6 (A-F). Isolated order A B C D E F, connected order
%   B D A F C E. Every expected value below was computed by hand.
[xI, xC] = toyScores();
[T, F, P] = topkDiagnostics({xI}, {xC}, FixedK=2, PropShares=[], ...
    RBOPersistence=0.5, Ridership=1);
tol = 1e-12;
% T: the one list, k = 2
tc.verifyEqual(height(T), 1);
tc.verifyEqual([T.k, T.nOverlap], [2, 1]);              % {A,B} n {B,D} = {B}
tc.verifyEqual(T.overlap, 0.5, AbsTol=tol);
tc.verifyEqual(T.overlapChance, 1/3, AbsTol=tol);
tc.verifyEqual(T.kappa, 0.25, AbsTol=tol);               % (1/2 - 1/3)/(2/3)
tc.verifyEqual(T.jaccard, 1/3, AbsTol=tol);
tc.verifyEqual(T.overlapMin, 0, AbsTol=tol);
tc.verifyEqual(T.pHyper, 0.6, AbsTol=tol);               % 1 - C(4,2)/C(6,2)
tc.verifyEqual(T.shiftI2C, -1/12, AbsTol=tol);           % A: 1-3, B: 2-1
tc.verifyEqual(T.shiftC2I, -1/4, AbsTol=tol);            % B: 1-2, D: 2-4
tc.verifyEqual(T.absShiftI2C, 1/4, AbsTol=tol);
tc.verifyEqual(T.absShiftC2I, 1/4, AbsTol=tol);
tc.verifyEqual(T.shiftChance, -1/3, AbsTol=tol);         % (2-6)/12
tc.verifyEqual(T.absShiftChance, 13/36, AbsTol=tol);     % (15/6 + 11/6)/2/6
tc.verifyEqual(T.aucI2C, 7/8, AbsTol=tol);
tc.verifyEqual(T.aucC2I, 5/8, AbsTol=tol);
tc.verifyEqual(T.ccShiftI2C, 3/4, AbsTol=tol);
tc.verifyEqual(T.ccShiftC2I, 1/4, AbsTol=tol);
tc.verifyEqual(T.ccShiftI2C, 1 - T.shiftI2C/T.shiftChance, AbsTol=tol);
tc.verifyEqual(T.asymShift, -1/6, AbsTol=tol);
tc.verifyEqual(T.asymCCShift, -1/2, AbsTol=tol);
tc.verifyEqual([T.tieBlockI, T.tieBlockC], [0, 0]);
tc.verifyEqual(T.overlapTie, T.overlap, AbsTol=tol);     % no ties

% F: the full rankings
tc.verifyEqual(F.spearman, 17/35, AbsTol=tol);           % 1 - 6*18/(6*35)
tc.verifyEqual(F.kendall, 1/3, AbsTol=tol);              % (10 - 5)/15
tc.verifyEqual(F.spearmanTie, F.spearman, AbsTol=tol);
tc.verifyEqual(F.absShiftAll, 10/36, AbsTol=tol);
tc.verifyEqual(F.absShiftAllChance, 35/108, AbsTol=tol);
tc.verifyEqual(F.rbo_p50, 299/960, AbsTol=tol);
tc.verifyEqual(F.rboChance_p50, 21/64, AbsTol=tol);
tc.verifyEqual(F.rboCC_p50, -16/645, AbsTol=tol);
tc.verifyEqual(F.rboFloor_p50, 1/32, AbsTol=tol);

% P: each listed station's rank in the other lens, and its shift
tc.verifyEqual(P.direction', ["I2C", "I2C", "C2I", "C2I"]);
tc.verifyEqual(P.stationIndex', [1 2 2 4]);              % A B | B D
tc.verifyEqual(P.rankOther', [3 1 2 4]);
tc.verifyEqual(P.shift', [-2 1 -1 -2]);
tc.verifyEqual(P.shiftNorm', [-2 1 -1 -2]/6, AbsTol=tol);
end


%% Identities ---------------------------------------------------------------
function testIdenticalAndReversedRankings(tc)
%TESTIDENTICALANDREVERSEDRANKINGS  Identical and reversed rankings of 40 stations.
x = (40:-1:1)';
% Identical rankings: every statistic at its value for full agreement
[T, F] = topkDiagnostics({x}, {x}, Ridership=1);
n = height(T);
tc.verifyEqual(T.overlap, ones(n, 1));
tc.verifyEqual(T.kappa, ones(n, 1), AbsTol=1e-12);
tc.verifyEqual(T.shiftI2C, zeros(n, 1));
tc.verifyEqual(T.ccShiftI2C, ones(n, 1), AbsTol=1e-12);
tc.verifyEqual(T.ccShiftC2I, ones(n, 1), AbsTol=1e-12);
tc.verifyEqual([F.spearman, F.kendall, F.rbo_p90, F.rboCC_p90, F.rboCC_p98], ...
    ones(1, 5), AbsTol=1e-12);

% Reversed rankings: the other extreme (the smallest overlap, the lower
% bound of the shift, correlations of -1)
[T, F] = topkDiagnostics({x}, {flipud(x)}, Ridership=1);
tc.verifyEqual(T.ccShiftI2C, -ones(n, 1), AbsTol=1e-12);  % list ranked last
tc.verifyEqual(T.ccShiftC2I, -ones(n, 1), AbsTol=1e-12);
tc.verifyEqual(T.shiftI2C, -(1 - T.k/40), AbsTol=1e-12); % lower bound of the shift
tc.verifyEqual(T.nOverlap, max(0, 2*T.k - 40));          % smallest possible overlap
tc.verifyEqual(T.overlap, T.overlapMin, AbsTol=1e-12);
tc.verifyEqual([F.spearman, F.kendall], [-1, -1], AbsTol=1e-12);
tc.verifyEqual(F.rbo_p90, F.rboFloor_p90 + (1 - 0.9)*sum(0.9.^(20:38)' .* ...
    ((2*(21:39)' - 40) ./ (21:39)')), AbsTol=1e-12);     % A_d = 0 for d <= 20
end


%% Monte Carlo: chance levels ------------------------------------------------
function testChanceLevelsMonteCarlo(tc)
%TESTCHANCELEVELSMONTECARLO  Statistics over random rankings against their chance levels.
%   Under random rankings kappa, ccShift and rboCC average 0, and overlap
%   and the shifts average their stated chance levels.
rng(20261024, "twister");
% 3000 random connected rankings of 30 stations against one isolated
% ranking
N = 30;
R = 3000;
sI = repmat({(N:-1:1)'}, R, 1);
sC = cell(R, 1);
for r = 1:R
    sC{r} = randperm(N)';
end
[T, F] = topkDiagnostics(sI, sC, FixedK=[3 5 10], PropShares=[], ...
    Ridership=ones(R, 1), PositionDepth=0);
% Each list size: the sample means against the chance levels
for k = [3 5 10]
    q = T.k == k;
    i1 = find(q, 1);
    checkMean(tc, T.overlap(q), k/N);
    checkMean(tc, T.kappa(q), 0);
    checkMean(tc, T.shiftI2C(q), T.shiftChance(i1));
    checkMean(tc, T.shiftC2I(q), T.shiftChance(i1));
    checkMean(tc, T.absShiftI2C(q), T.absShiftChance(i1));
    checkMean(tc, T.absShiftC2I(q), T.absShiftChance(i1));
    checkMean(tc, T.ccShiftI2C(q), 0);
    checkMean(tc, T.ccShiftC2I(q), 0);
end
% The full rankings
checkMean(tc, F.rboCC_p90, 0);
checkMean(tc, F.rboCC_p98, 0);
checkMean(tc, F.absShiftAll, F.absShiftAllChance(1));
checkMean(tc, F.spearman, 0);
end


%% Monte Carlo: random tie-breaking -------------------------------------------
function testTieAwareExpectationsMonteCarlo(tc)
%TESTTIEAWAREEXPECTATIONSMONTECARLO  The *Tie columns against random tie-breaking.
%   The *Tie columns equal the mean over random tie-breaking, done
%   independently in each lens (jitter far smaller than the score gaps).
rng(11, "twister");
% Tied scores in both lenses; T0 holds the *Tie columns
xI = [5 5 5 4 4 3 3 3 3 2 1 1]';
xC = [3 5 4 4 5 1 3 2 5 3 1 2]';
ks = [2 4 5 7];
T0 = topkDiagnostics({xI}, {xC}, FixedK=ks, PropShares=[], Ridership=1);
tc.verifyTrue(any(T0.tieBlockI > 0) && any(T0.tieBlockC > 0));
% 4000 tie-breaks: a small random jitter in each lens
N = numel(xI);
R = 4000;
sI = cell(R, 1);
sC = cell(R, 1);
for r = 1:R
    sI{r} = xI + 1e-3*rand(N, 1);
    sC{r} = xC + 1e-3*rand(N, 1);
end
TR = topkDiagnostics(sI, sC, FixedK=ks, PropShares=[], ...
    Ridership=ones(R, 1), PositionDepth=0);
% Each list size: the means over the tie-breaks against T0
for k = ks
    q = TR.k == k;
    q0 = T0.k == k;
    checkMean(tc, TR.overlap(q), T0.overlapTie(q0));
    checkMean(tc, TR.kappa(q), T0.kappaTie(q0));
    checkMean(tc, TR.shiftI2C(q), T0.shiftI2CTie(q0));
    checkMean(tc, TR.shiftC2I(q), T0.shiftC2ITie(q0));
    checkMean(tc, TR.ccShiftI2C(q), T0.ccShiftI2CTie(q0));
    checkMean(tc, TR.ccShiftC2I(q), T0.ccShiftC2ITie(q0));
end
end

function testTieBlockAndInflation(tc)
%TESTTIEBLOCKANDINFLATION  A tied block at the cutoff: node order against random tie-breaking.
%   Three stations tied for first place, k = 2: node order puts stations
%   1 and 2 in both lists, while random tie-breaking gives each tied
%   station probability 2/3 in the isolated list.
xI = [3 3 3 2 1]';
xC = [5 4 3 2 1]';
[T, F] = topkDiagnostics({xI}, {xC}, FixedK=2, PropShares=[], Ridership=1);
% The block of three in the isolated lens: overlap 1 in node order, 2/3
% expected under random tie-breaking
tc.verifyEqual([T.tieBlockI, T.tieBlockC], [3, 0]);
tc.verifyEqual(T.overlap, 1);
tc.verifyEqual(T.overlapTie, 2/3, AbsTol=1e-12);
tc.verifyEqual(T.kappaTie, (2/3 - 2/5)/(1 - 2/5), AbsTol=1e-12);
% The full rankings: the tied stations, and Spearman at mid-ranks
tc.verifyEqual([F.nTiedI, F.nTiedC], [3, 0]);
tc.verifyEqual(F.spearmanTie, 8/sqrt(80), AbsTol=1e-12);  % mid-ranks 2 2 2 4 5
end


%% Cross-checks with the Statistics and Machine Learning Toolbox --------------
function testCorrelationsMatchCorr(tc)
%TESTCORRELATIONSMATCHCORR  Rank correlations against corr (Statistics Toolbox).
%   On 25 random pairs of scores with many ties: spearmanTie and
%   kendallTie (mid-ranks, tau-b) against corr on the scores, spearman and
%   kendall against corr on the positional ranks. Skipped without corr.
tc.assumeTrue(exist("corr", "file") == 2, "corr (Statistics Toolbox) not available.");
rng(3, "twister");
for trial = 1:25
    % A random size and scores from 1 to 6; a constant score vector is
    % skipped
    N = randi([5 60]);
    xI = randi(6, N, 1);                     % many ties
    xC = randi(6, N, 1);
    if numel(unique(xI)) < 2 || numel(unique(xC)) < 2
        continue
    end
    % The tie-aware correlations against corr on the scores
    [~, F] = topkDiagnostics({xI}, {xC}, FixedK=[], PropShares=[], Ridership=1);
    tc.verifyEqual(F.spearmanTie, corr(xI, xC, Type="Spearman"), AbsTol=1e-12);
    tc.verifyEqual(F.kendallTie, corr(xI, xC, Type="Kendall"), AbsTol=1e-12);
    % The positional ranks (stable sort: ties in node order) against
    % corr
    [~, oI] = sort(xI, "descend");
    [~, oC] = sort(xC, "descend");
    rI = zeros(N, 1);  rI(oI) = 1:N;
    rC = zeros(N, 1);  rC(oC) = 1:N;
    tc.verifyEqual(F.spearman, corr(rI, rC, Type="Spearman"), AbsTol=1e-12);
    tc.verifyEqual(F.kendall, corr(rI, rC, Type="Kendall"), AbsTol=1e-12);
end
end

function testHypergeometricTailMatchesHygecdf(tc)
%TESTHYPERGEOMETRICTAILMATCHESHYGECDF  pHyper against hygecdf (Statistics Toolbox).
%   For lists of k = 5 of N = 20 stations and every overlap x = 0..5,
%   pHyper = P(X' >= x) equals hygecdf's upper tail at x - 1. Skipped
%   without hygecdf.
tc.assumeTrue(exist("hygecdf", "file") == 2, "hygecdf (Statistics Toolbox) not available.");
N = 20;
k = 5;
xI = (N:-1:1)';
for x = 0:k
    xC = xI;
    xC(1:k-x) = -(1:k-x);                    % send k - x listed stations to the bottom
    T = topkDiagnostics({xI}, {xC}, FixedK=k, PropShares=[], Ridership=1);
    tc.verifyEqual(T.nOverlap, x);
    tc.verifyEqual(T.pHyper, hygecdf(x - 1, N, k, k, "upper"), AbsTol=1e-12);
end
end


%% List definitions ------------------------------------------------------------
function testListDefinitions(tc)
%TESTLISTDEFINITIONS  List sizes for five system sizes under the default options.
%   Fixed k = 5, 10, 20 where k < N; proportional k = max(3, ceil(p N))
%   for p = 5%, 10%, 20%; the lists left out; and k where p*N carries
%   floating-point noise.
Ns = [13 19 22 100 423];
sc = arrayfun(@(n) (n:-1:1)', Ns, UniformOutput=false)';
[T, ~, ~, info] = topkDiagnostics(sc, sc, Ridership=ones(5, 1));
fixedK = @(n) T.k(T.N == n & T.listType == "fixed")';
propK = @(n) T.k(T.N == n & T.listType == "proportional")';
tc.verifyEqual(fixedK(13), [5 10]);          % k = 20 >= N excluded
tc.verifyEqual(propK(13), [3 3 3]);          % ceil(0.65), ceil(1.3), ceil(2.6) -> MinK
tc.verifyEqual(T.kFloored(T.N == 13 & T.listType == "proportional")', [true true false]);
tc.verifyEqual(propK(19), [3 3 4]);
tc.verifyEqual(fixedK(22), [5 10 20]);
tc.verifyEqual(propK(100), [5 10 20]);
tc.verifyEqual(propK(423), [22 43 85]);
% The lists left out: k = 20 for N = 13 and N = 19
x = info.lists(~info.lists.included, :);
tc.verifyEqual(sort(x.N)', [13 19]);
tc.verifyEqual(unique(x.reason), "k >= N");
% Floating-point noise: 0.07*100 = 7.0000000000000009 must give k = 7
T7 = topkDiagnostics({(100:-1:1)'}, {(100:-1:1)'}, FixedK=[], PropShares=0.07, Ridership=1);
tc.verifyEqual(T7.k, 7);
end


%% pS mode, score mode, labels and validation ----------------------------------
function testScoreModeMatchesPSMode(tc)
%TESTSCOREMODEMATCHESPSMODE  The two-cell-array call gives the pS call's RWBC rows.
rng(5, "twister");
% Three random systems with degree and RWBC in both lenses
pS = struct();
for s = 1:3
    n = 10*s + 5;
    pS(s).degree = struct("indv", randi(4, n, 1), "NoN", randi(4, n, 1));
    pS(s).rwBetweenness = struct("indv", rand(n, 1), "NoN", rand(n, 1));
end
% The pS call (both metrics), then the score call for RWBC alone
[T1, F1, P1] = topkDiagnostics(pS, Ridership=[1 2 3]);
tc.verifyEqual(unique(T1.metric, "stable")', ["Degree", "RWBC"]);
sI = arrayfun(@(p) p.rwBetweenness.indv, pS, UniformOutput=false);
sC = arrayfun(@(p) p.rwBetweenness.NoN, pS, UniformOutput=false);
[T2, F2, P2] = topkDiagnostics(sI, sC, MetricName="RWBC", Ridership=[1 2 3]);
tc.verifyEqual(T1(T1.metric == "RWBC", :), T2);
tc.verifyEqual(F1(F1.metric == "RWBC", :), F2);
tc.verifyEqual(P1(P1.metric == "RWBC", :), P2);
end

function testLabelsAndValidation(tc)
%TESTLABELSANDVALIDATION  The Labels option's columns and the input errors.
x = (20:-1:1)';
% The labels become the leading columns and group variables
[T, F, P] = topkDiagnostics({x}, {flipud(x)}, Ridership=1, ...
    Labels=struct("tau", 2, "config", "PEG"));
tc.verifyEqual(string(T.Properties.VariableNames(1:2)), ["tau", "config"]);
tc.verifyTrue(all(T.tau == 2) && all(F.config == "PEG") && all(P.tau == 2));
tc.verifyEqual(T.Properties.UserData.groupVars(1:2), ["tau", "config"]);
% Refused: scores of different sizes or system counts, a label named like
% an output column, a pS whose metric field lacks indv and NoN, and
% system names of the wrong count
tc.verifyError(@() topkDiagnostics({x}, {x(1:end-1)}), "topkDiagnostics:inputs");
tc.verifyError(@() topkDiagnostics({x}, {x, x}), "topkDiagnostics:inputs");
tc.verifyError(@() topkDiagnostics({x}, {x}, Labels=struct("kappa", 1)), ...
    "topkDiagnostics:labels");
tc.verifyError(@() topkDiagnostics(struct("degree", 1)), "topkDiagnostics:metrics");
tc.verifyError(@() topkDiagnostics({x}, {x}, SystemNames=["a", "b"]), ...
    "topkDiagnostics:systemNames");
end

function testNonFiniteScoresRankedLast(tc)
%TESTNONFINITESCORESRANKEDLAST  NaN and Inf scores ranked last, with a warning.
xI = [5 NaN 4 3 2 1 Inf]';
xC = [5 4 3 2 1 0 -1]';
[~, F, P] = tc.verifyWarning(@() topkDiagnostics({xI}, {xC}, FixedK=3, ...
    PropShares=[], Ridership=1, PositionDepth="all"), "topkDiagnostics:nonFinite");
% The isolated positions end with the NaN and the Inf station
tc.verifyEqual(P.stationIndex(P.direction == "I2C")', [1 3 4 5 6 2 7]);
tc.verifyEqual([F.nNonFiniteI, F.nNonFiniteC], [2, 0]);
end


%% Aggregation ---------------------------------------------------------------
function testAggregateBySystemWeights(tc)
%TESTAGGREGATEBYSYSTEMWEIGHTS  aggregateBySystem.m's statistics of three systems, by hand.
%   Systems a and b (Urban) and c (Regional): N = 10, 20, 70, ridership 1,
%   1, 8 and values 0.1, 0.2, 0.7.
T = table(["a"; "b"; "c"], ["Urban"; "Urban"; "Regional"], [10; 20; 70], ...
    [1; 1; 8], [0.1; 0.2; 0.7], VariableNames=["system", "scale", "N", "ridership", "v"]);
% Means unweighted, by stations and by ridership; the median, range and
% largest shares, over all systems and by scale
A = aggregateBySystem(T, Vars="v", GroupVars=strings(1, 0));
tc.verifyEqual(A.scaleGroup', ["All", "Urban", "Regional"]);
tc.verifyEqual(A.nSystems', [3 2 1]);
tc.verifyEqual(A.meanUnweighted', [1/3, 0.15, 0.7], AbsTol=1e-12);
tc.verifyEqual(A.meanNodeWeighted', [0.54, 1/6, 0.7], AbsTol=1e-12);
tc.verifyEqual(A.meanRidershipWeighted', [0.59, 0.15, 0.7], AbsTol=1e-12);
tc.verifyEqual(A.median', [0.2, 0.15, 0.7], AbsTol=1e-12);
tc.verifyEqual([A.min'; A.max'], [0.1 0.1 0.7; 0.7 0.2 0.7], AbsTol=1e-12);
tc.verifyEqual(A.maxNodeShare', [0.7, 2/3, 1], AbsTol=1e-12);
tc.verifyEqual(A.maxRidershipShare', [0.8, 0.5, 1], AbsTol=1e-12);
% A system listed twice is refused
tc.verifyError(@() aggregateBySystem([T; T(1, :)], Vars="v"), "aggregateBySystem:duplicate");
end

function testAggregateDefaultsFromTopkOutput(tc)
%TESTAGGREGATEDEFAULTSFROMTOPKOUTPUT  aggregateBySystem.m on a top-k table, with its defaults.
%   The variables and group columns come from the table's UserData; the
%   label column run is carried into the aggregates.
rng(9, "twister");
% Three random systems, two Urban, with the label column run
sI = {rand(20, 1); rand(30, 1); rand(50, 1)};
sC = {rand(20, 1); rand(30, 1); rand(50, 1)};
T = topkDiagnostics(sI, sC, Scale=["Urban", "Urban", "Regional"], ...
    Ridership=[1 1 2], FixedK=5, PropShares=0.1, Labels=struct("run", 1));
% The defaults: the variables and group columns recorded in T
A = aggregateBySystem(T);
tc.verifyEqual(unique(A.variable, "stable")', T.Properties.UserData.valueVars);
% kappa at k = 5 over all systems: one row, node- and ridership-weighted
% means
q = A.listType == "fixed" & A.scaleGroup == "All" & A.variable == "kappa";
r = T.listType == "fixed";
tc.verifyEqual(nnz(q), 1);
tc.verifyEqual(A.run(q), 1);
tc.verifyEqual(A.meanNodeWeighted(q), sum(T.kappa(r) .* T.N(r)) / sum(T.N(r)), AbsTol=1e-12);
tc.verifyEqual(A.meanRidershipWeighted(q), ...
    sum(T.kappa(r) .* T.ridership(r)) / sum(T.ridership(r)), AbsTol=1e-12);
% Proportional lists at p = 10% for the two Urban systems
q2 = A.listType == "proportional" & A.scaleGroup == "Urban" & A.variable == "k";
tc.verifyEqual(A.nSystems(q2), 2);
tc.verifyEqual(A.meanUnweighted(q2), 3);     % N = 20: ceil(2) raised to MinK = 3; N = 30: 3
end


%% Rev1 reproduction ----------------------------------------------------------
function testRev1Reproduction(tc)
%TESTREV1REPRODUCTION  The Rev1 workspace: systems, the manuscript's RWBC values, Rev1's vectors.
%   Reads data/GCC_workspace_24July2026.mat, which git does not track;
%   skipped without it.
f = fullfile(tc.TestData.root, "data", "GCC_workspace_24July2026.mat");
tc.assumeTrue(isfile(f), "data\GCC_workspace_24July2026.mat not found.");
W = load(f, "pS", "dChg_arr_rwbc");
[T, F, P, info] = topkDiagnostics(W.pS);

% Systems are identified from their subgraphs, in pS order.
tc.verifyEqual(info.systems.system', ["CT Rail", "LIRR", "MARC", "MBTA Commuter", ...
    "Metro-North", "NJ Transit", "SEPTA Regional", "VRE", "Amtrak", "MTA (Baltimore)", ...
    "MBTA Subway", "NYC Subway", "PATH", "SEPTA Metro", "Washington Metro"]);
tc.verifyEqual(info.systems.scale', [repmat("Regional", 1, 8), "Intercity", repmat("Urban", 1, 6)]);
tc.verifyEqual(sum(info.systems.N), 1769);
tc.verifyEqual(info.metrics.label', ["Degree", "Closeness", "Efficiency", ...
    "Betweenness", "RWBC", "DomiRank"]);
share = info.systems.ridership / sum(info.systems.ridership);
tc.verifyEqual(share(info.systems.system == "NYC Subway"), 0.5947, AbsTol=1e-4);

% Manuscript values (RWBC, k = 10).
q = T.metric == "RWBC" & T.listType == "fixed" & T.k == 10;
tc.verifyEqual(nnz(q), 15);
tc.verifyEqual(mean(T.overlap(q)), 7/15, AbsTol=1e-12);          % 46.7%
tc.verifyEqual(mean(T.shiftI2C(q)), -0.1413, AbsTol=5e-5);       % -14.1%
tc.verifyEqual(mean(T.shiftC2I(q)), -0.2335, AbsTol=5e-5);       % -23.4%
tc.verifyEqual(mean(T.kappa(q)), 0.2763, AbsTol=5e-5);
tc.verifyEqual(median(T.kappa(q)), 0.3423, AbsTol=5e-5);
tc.verifyEqual(sum(T.kappa(q) .* T.N(q)) / sum(T.N(q)), 0.3697, AbsTol=5e-5);
tc.verifyEqual(sum(T.overlap(q) .* T.N(q)) / sum(T.N(q)), 0.4311, AbsTol=5e-5);
tc.verifyEqual(mean(F.spearman(F.metric == "RWBC")), 0.5050, AbsTol=5e-5);

% Positions reproduce the Rev1 displacement vectors (alluvTopk.m).
for s = 1:15
    pI = P.metric == "RWBC" & P.systemIndex == s & P.direction == "I2C";
    pC = P.metric == "RWBC" & P.systemIndex == s & P.direction == "C2I";
    D = nnz(pI);
    tc.verifyEqual(P.shift(pI), W.dChg_arr_rwbc{s, 2}(1:D));
    tc.verifyEqual(P.shift(pC), W.dChg_arr_rwbc{s, 1}(1:D));
end
end

function testMatchesGMRSABaseline(tc)
%TESTMATCHESGMRSABASELINE  RWBC at k = 10 against Rev1's gravity-sensitivity rank-shift table.
%   The baseline rows (power deterrence, theta 1.5) of
%   results/GMRSA_rankShiftTbl.csv, the rank-shift table of Rev1's gravity
%   sensitivity (gravityResilienceSensitivity.m), against the RWBC
%   rankings of the Rev1 workspace. Git tracks neither file; skipped
%   without either.
f1 = fullfile(tc.TestData.root, "data", "GCC_workspace_24July2026.mat");
f2 = fullfile(tc.TestData.root, "results", "GMRSA_rankShiftTbl.csv");
tc.assumeTrue(isfile(f1) && isfile(f2), "Rev1 workspace or GMRSA table not found.");
W = load(f1, "pS");
[T, F] = topkDiagnostics(W.pS, Metrics="rwBetweenness");
% The table's baseline rows, one per system
G = readtable(f2, TextType="string");
G = sortrows(G(G.deterrence == "power" & abs(G.theta - 1.5) < 1e-9, :), "systemIndex");
tc.verifyEqual(height(G), 15);
% Lists of k = 10 and the full rankings, by system; the table's shifts
% are in stations, so the normalized shifts are scaled by N
Tq = sortrows(T(T.listType == "fixed" & T.k == 10, :), "systemIndex");
Fs = sortrows(F, "systemIndex");
tc.verifyEqual(Tq.overlap, G.topKOverlapIndvNoN_withinRun, AbsTol=1e-12);
tc.verifyEqual(Tq.jaccard, G.topKJaccardIndvNoN_withinRun, AbsTol=1e-12);
tc.verifyEqual(Tq.shiftI2C .* Tq.N, G.meanSignedI2CShiftTopK, AbsTol=1e-9);
tc.verifyEqual(Tq.shiftC2I .* Tq.N, G.meanSignedC2IShiftTopK, AbsTol=1e-9);
tc.verifyEqual((Tq.absShiftI2C + Tq.absShiftC2I) / 2 .* Tq.N, G.meanAbsTopKRankShift, AbsTol=1e-9);
tc.verifyEqual(Fs.spearman, G.rhoIndvNoN_withinRun, AbsTol=1e-12);
tc.verifyEqual(Fs.kendall, G.tauIndvNoN_withinRun, AbsTol=1e-12);
tc.verifyEqual(Fs.absShiftAll .* Fs.N, G.meanAbsAllRankShift, AbsTol=1e-9);
end


%% Rev1 rank-shift arrays (rankShiftArrays.m, tracker row 21) ---------------
function testRankShiftArraysHandComputed(tc)
%TESTRANKSHIFTARRAYSHANDCOMPUTED  rankShiftArrays.m on the six-station example, by hand.
%   Isolated order A..F, connected order B D A F C E. With k = 2 the
%   lists are {A, B} and {B, D}; alluvTopk.m keeps their union in each
%   order: I->C, isolated order A B D: 1-3, 2-1, 4-2; C->I, connected
%   order B D A: 1-2, 2-4, 3-1.
[xI, xC] = toyScores();
[~, ~, P] = topkDiagnostics({xI}, {xC}, FixedK=2, PropShares=[], PositionDepth="all");
D = rankShiftArrays(P, "score", 2);
tc.verifyEqual(D, {[-1; -2; 2], [-2; 1; 2]});
D = rankShiftArrays(P, "score");                 % every station
tc.verifyEqual(D{1, 2}, [-2; 1; -2; 2; -1; 2]);  % A..F: rI - rC
tc.verifyEqual(D{1, 1}, [-1; -2; 2; -2; 2; 1]);  % B D A F C E: rC - rI
% An unknown metric, and positions not kept to full depth, are refused
tc.verifyError(@() rankShiftArrays(P, "RWBC"), "rankShiftArrays:metric");
[~, ~, P2] = topkDiagnostics({xI}, {xC}, FixedK=2, PropShares=[]);
tc.verifyError(@() rankShiftArrays(P2, "score"), "rankShiftArrays:depth");
end

function testRankShiftArraysMatchAlluvTopk(tc)
%TESTRANKSHIFTARRAYSMATCHALLUVTOPK  rankShiftArrays.m against alluvTopk.m on the Rev1 rankings.
%   rankShiftArrays(P, metric, k) returns alluvTopk.m's displacement
%   vectors for every metric and system, at k = 3, 10 and with full lists.
%   Reads data/GCC_workspace_24July2026.mat, which git does not track;
%   skipped without it.
f = fullfile(tc.TestData.root, "data", "GCC_workspace_24July2026.mat");
tc.assumeTrue(isfile(f), "data\GCC_workspace_24July2026.mat not found.");
W = load(f, "pS");
[~, ~, P] = topkDiagnostics(W.pS, PositionDepth="all");
% The pS fields and their labels; alluvTopk.m draws no figure
fields = ["degree", "closeness", "efficiencyDelta", "betweenness", "rwBetweenness", "domirank"];
labels = ["Degree", "Closeness", "Efficiency", "Betweenness", "RWBC", "DomiRank"];
opts = struct("outputFigs", false);
% Each metric, list size and system: alluvTopk.m on the two orders
% (stable descending sorts, as in Rev1)
for m = 1:numel(fields)
    for k = [3, 10, Inf]
        D = rankShiftArrays(P, labels(m), k);
        for s = 1:numel(W.pS)
            names = W.pS(s).G.Nodes.Name;
            [~, oI] = sort(W.pS(s).(fields(m)).indv, "descend");
            [~, oC] = sort(W.pS(s).(fields(m)).NoN, "descend");
            [~, ~, dI2C, dC2I] = alluvTopk(names(oI), names(oC), min(k, numel(names)), opts);
            tc.verifyEqual(D{s, 1}, dC2I, sprintf("%s, system %d, k = %g, C->I", labels(m), s, k));
            tc.verifyEqual(D{s, 2}, dI2C, sprintf("%s, system %d, k = %g, I->C", labels(m), s, k));
        end
    end
end
end


%% Helpers --------------------------------------------------------------------
function [xI, xC] = toyScores()
%TOYSCORES  Scores of the six-station example (stations 1..6, A..F).
%   [xI, xC] = TOYSCORES() returns 6-by-1 scores with isolated order A..F
%   and connected order B D A F C E.
xI = (6:-1:1)';
xC = zeros(6, 1);
xC([2 4 1 6 3 5]) = (6:-1:1)';
end

function checkMean(tc, x, mu)
%CHECKMEAN  Verify a sample mean against mu within four standard errors.
%   CHECKMEAN(tc, x, mu) verifies mean(x) against mu with the absolute
%   tolerance 4*std(x)/sqrt(numel(x)) + 1e-12 (exact if x is constant).
se = std(x) / sqrt(numel(x));
tc.verifyEqual(mean(x), mu, AbsTol=4*se + 1e-12);
end
