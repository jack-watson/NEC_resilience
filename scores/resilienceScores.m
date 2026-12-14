function out = resilienceScores(in, cfg, byOrder)
%RESILIENCESCORES  Recovery and failure scores of the stress-test curves.
%
%   scores = RESILIENCESCORES(curves, cfg) is the scores step of the
%   pipeline (NEC_main.m Section 7; bosWashMain.m Section 8). For every
%   performance measure of curves (runStressTests.m) it returns
%     scores.<measure>.FR       K-by-4-by-M-by-2 array, Rev1's FRmatAll:
%         dim 1  layers, in the order of necNames().layers
%         dim 2  corridor connected, corridor isolated, layer connected,
%                layer isolated (Rev1: G_C, G_I, S_C, S_I; "R-G/S-G",
%                "R-G/S-L", "R-L/S-G", "R-L/S-L" in the Rev1 comments)
%         dim 3  the M metrics of curves.metrics, in the order of
%                necNames().metrics (degree, closeness, efficiency loss,
%                betweenness, RWBC, DomiRank): all six, or those of a run
%                of some metrics only (D43; tracker row 35)
%         dim 4  1 = recovery score rho_r, 2 = failure-phase criticality
%                D_f = 1 - rho_f
%     scores.<measure>.lambdaR  K-by-M recovery ratio of bosWashMain.m
%                Section 8 (rRdc, rRcc, rRed, rRbc, rRrwbc, rRdmrk)
%   with scores.measures, scores.labels and scores.metrics as in curves,
%   and scores.permutations = 1. cfg (necConfig) serves only to check that
%   the curves hold the measures cfg.performance (otherwise the error
%   resilienceScores:measures); it may be empty.
%
%   For a curve q(1), ..., q(2n+1) of n removals and n restorations, with
%   the turnaround state t_{f-r} at n+1 (Rev1's definitions):
%     rho_r = (q(n+1) + ... + q(2n+1)) / (n+1)
%     rho_f = (q(1) + ... + q(n)) / n,             D_f = 1 - rho_f
%     lambda_r = (rho_r(G_C) / rho_r(G_I)) / (rho_r(S_I) / rho_r(S_C))
%   (lambda_r is computed from the sums, as Rev1 did).
%
%   scores = RESILIENCESCORES(curves, cfg, byOrder) takes the curves of
%   every distinct order that runStressTests.m returns under random
%   tie-breaking (D19) and reports the scores as the mean over the P
%   permutations, with their spread:
%     FR        mean over the permutations of rho_r and D_f, each
%               permutation scored as above on the order it drew. The two
%               lenses draw independently, so each column of dim 2 has its
%               own permutations: G_C and S_C the connected lens's, G_I and
%               S_I the isolated lens's.
%     FRperm    K-by-4-by-M-by-2-by-P: the scores of every permutation
%               (permutation p of the connected lens with permutation p of
%               the isolated one, which pairs independent draws)
%     spread    struct of K-by-4-by-M-by-2 arrays over the permutations:
%               sd (standard deviation), q025 and q975 (2.5th and 97.5th
%               percentiles), min, max; where a lens has one order, sd is
%               zero and the others equal its score
%     permutations  P
%   lambdaR is then that of the mean curves. Where a lens has one order its
%   scores are those of that order, exactly.
%
%   FR = RESILIENCESCORES(E_arr_all) is Rev1's call (calcMultiResFR.m):
%   E_arr_all is a 1-by-6 cell of K-by-2 curve cells, one per metric in
%   the order above, and FR is FRmatAll.
%
%   The rev1 preset reproduces FRmatAll of runs A and B bit for bit
%   (decision D32, tier 1).
%
% See also RUNSTRESSTESTS, COMPARELENSES.

if iscell(in)
    out = local_FR(in);           % Rev1's call
    return
end
% The curves must hold the configuration's measures, if one is given
curves = in;
if nargin > 1 && ~isempty(cfg) && isfield(cfg, "performance") ...
        && ~isequal(string(cfg.performance), curves.measures)
    error("resilienceScores:measures", ...
        "The curves hold the measures %s, the configuration %s.", ...
        strjoin(curves.measures, ", "), strjoin(string(cfg.performance), ", "));
end

% FR and lambda_r of every measure from its curves; with byOrder, FR is
% the mean over the permutations instead, with FRperm and spread (D19)
out = struct("measures", curves.measures, "labels", curves.labels, "metrics", curves.metrics);
for m = curves.measures
    P = cellfun(@(name) curves.(m).(name), cellstr(curves.metrics), "UniformOutput", false);
    lambdaR = zeros(size(P{1}, 1), numel(P));
    for j = 1:numel(P)
        lambdaR(:, j) = local_lambdaR(P{j}(:, 1), P{j}(:, 2));
    end
    out.(m) = struct("FR", local_FR(P), "lambdaR", lambdaR);
    if nargin > 2 && ~isempty(byOrder)
        [out.(m).FR, out.(m).FRperm, out.(m).spread] = local_permutations(byOrder.(m), curves.metrics);
    end
end
% The number of permutations behind the scores (1 without byOrder)
if nargin > 2 && ~isempty(byOrder)
    out.permutations = size(out.(curves.measures(1)).FRperm, 5);
else
    out.permutations = 1;
end
end


function [FR, FRperm, spread] = local_permutations(B, metrics)
%LOCAL_PERMUTATIONS  Scores of every permutation, their mean and spread.
%   B.(name){k, c}: G and S curves of the distinct orders of lens c
%   (1 connected, 2 isolated) and the order each permutation drew (draw);
%   metrics names the fields of B in the order of dim 3. FR, FRperm and
%   spread are as in the header.
K = size(B.(metrics(1)), 1);
nM = numel(metrics);
P = numel(B.(metrics(1)){1, 1}.draw);
FR = zeros(K, 4, nM, 2);
FRperm = zeros(K, 4, nM, 2, P);
z = zeros(K, 4, nM, 2);
spread = struct("sd", z, "q025", z, "q975", z, "min", z, "max", z);
cols = [1 3; 2 4];           % lens c -> columns (G scope, S scope) of dim 2
% Score each distinct order once, give each permutation the score of the
% order it drew, and take the mean and spread over the permutations
for j = 1:nM
    for k = 1:K
        for c = 1:2
            b = B.(metrics(j)){k, c};
            u = size(b.G, 1);
            for scope = 1:2
                if scope == 1
                    X = b.G;
                else
                    X = b.S;
                end
                [rhoR, Df] = local_phases(X);
                col = cols(c, scope);
                for ph = 1:2
                    if ph == 1
                        v = rhoR;
                    else
                        v = Df;
                    end
                    vp = v(b.draw);
                    FRperm(k, col, j, ph, :) = reshape(vp, 1, 1, 1, 1, []);
                    if u == 1
                        FR(k, col, j, ph) = v;
                    else
                        FR(k, col, j, ph) = mean(vp);
                        spread.sd(k, col, j, ph) = std(vp);
                        spread.q025(k, col, j, ph) = quantile(vp, 0.025);
                        spread.q975(k, col, j, ph) = quantile(vp, 0.975);
                    end
                    spread.min(k, col, j, ph) = min(vp);
                    spread.max(k, col, j, ph) = max(vp);
                    if u == 1
                        spread.q025(k, col, j, ph) = v;
                        spread.q975(k, col, j, ph) = v;
                    end
                end
            end
        end
    end
end
end


function [rhoR, Df] = local_phases(X)
%LOCAL_PHASES  rho_r and D_f of each row of X, with the arithmetic of
%   local_FR (Rev1's calcMultiResFR.m), one row vector at a time. X is
%   u-by-(2n+1), one curve per distinct order; rhoR and Df are u-by-1.
u = size(X, 1);
[rhoR, Df] = deal(zeros(u, 1));
for i = 1:u
    xj = X(i, :);
    rhoR(i) = sum(xj(1, ((numel(xj(1,:))+1)/2):end))./((numel(xj(1,:))+1)/2);
    Df(i) = 1 - sum(xj(1, (1:(numel(xj(1,:))+1)/2 - 1)))./((numel(xj(1,:))+1)/2 - 1);
end
end


function FR = local_FR(sysPerfTS)
%LOCAL_FR  FRmatAll from the curves of each metric (calcMultiResFR.m).
%   sysPerfTS is a 1-by-M cell, one K-by-2 cell of curves per metric
%   ({k,1} corridor, {k,2} layer; rows connected, isolated).

% OUT
% FR: K-by-4-by-M-by-2 double, [layers (Rev1: RTNs) x (R-G/S-G, R-G/S-L,
% R-L/S-G, R-L/S-L), the combination of global or local resilience and
% strategy x metrics, one per cell of sysPerfTS x (recovery, failure)].
% NoN is row 1 of a curve, the connected order, and Indv row 2, the
% isolated order; Gs the corridor curves {k,1}, Ss the layer curves {k,2};
% the suffixes R and F the recovery and failure phases.
P = sysPerfTS; % system performance cell array
numStrats = size(P,2);
numSystems = size(P{1},1);
FR = zeros(numSystems, 4, numStrats, 2);

for ii = 1:numStrats
    Pii = P{ii};
    GsNoNR = cellfun(@(xj) sum(xj(1, ((numel(xj(1,:))+1)/2):end))./((numel(xj(1,:))+1)/2), Pii(:,1));
    GsIndvR = cellfun(@(xj) sum(xj(2, ((numel(xj(2,:))+1)/2):end))./((numel(xj(2,:))+1)/2), Pii(:,1));
    SsNoNR = cellfun(@(yj) sum(yj(1, ((numel(yj(1,:))+1)/2):end))./((numel(yj(1,:))+1)/2), Pii(:,2));
    SsIndvR = cellfun(@(yj) sum(yj(2, ((numel(yj(2,:))+1)/2):end))./((numel(yj(2,:))+1)/2), Pii(:,2));

    GsNoNF = cellfun(@(xj) 1 - sum(xj(1, (1:(numel(xj(1,:))+1)/2 - 1)))./((numel(xj(1,:))+1)/2 - 1), Pii(:,1));
    GsIndvF = cellfun(@(xj) 1 - sum(xj(2, (1:(numel(xj(2,:))+1)/2 - 1)))./((numel(xj(2,:))+1)/2 - 1), Pii(:,1));
    SsNoNF = cellfun(@(yj) 1 - sum(yj(1, (1:(numel(yj(1,:))+1)/2 - 1)))./((numel(yj(1,:))+1)/2 - 1), Pii(:,2));
    SsIndvF = cellfun(@(yj) 1- sum(yj(2, (1:(numel(yj(2,:))+1)/2 - 1)))./((numel(yj(2,:))+1)/2 - 1), Pii(:,2));

    FR(:,:,ii,1) = [GsNoNR, GsIndvR, SsNoNR, SsIndvR];
    FR(:,:,ii,2) = [GsNoNF, GsIndvF, SsNoNF, SsIndvF];
end
end


function rR = local_lambdaR(xi, yi)
%LOCAL_LAMBDAR  lambda_r of bosWashMain.m Section 8 (rRfun), by layer.
%   xi holds the corridor curves {k,1} and yi the layer curves {k,2} of
%   one metric (K-by-1 cells); rR is K-by-1.
rRfun = @(xi,yi) cellfun(@(xj,yj) (sum(xj(1, ((numel(xj(1,:))+1)/2):end)) / sum(xj(2, ((numel(xj(2,:))+1)/2):end)))...
    /(sum(yj(2, ((numel(yj(2,:))+1)/2):end)) / sum(yj(1, ((numel(yj(1,:))+1)/2):end))), xi, yi); % lambda_r
rR = rRfun(xi, yi);
end