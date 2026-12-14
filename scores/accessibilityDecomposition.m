function [D, info] = accessibilityDecomposition(curves, layers)
%ACCESSIBILITYDECOMPOSITION  Corridor accessibility change split by user group.
%
%   D = ACCESSIBILITYDECOMPOSITION(curves, layers) puts the corridor and
%   local outcomes of the connected and isolated station orders in one unit,
%   demand-weighted accessibility (Rev2 plan, comment 6). For every layer k,
%   metric and phase x it returns, from the stress-test curves of the
%   measure "accessibility" (runStressTests.m),
%       Abar_g = (1/n_x) * sum over the states t of phase x of A_g(t)/A_G(0)
%   under the connected order (C) and the isolated order (I), and their
%   difference dA_g = Abar_g(C) - Abar_g(I), for the corridor's trips with
%   both ends at stations of layer k (own), one end (cross), neither
%   (other) and all of them (total). Every group is divided by the same
%   corridor baseline A_G(0), the accessibility of the intact network, so
%   dA_own + dA_cross + dA_other = dA_total, the corridor effect, up to
%   rounding; dA_own is the change for system k's own trips, dA_cross +
%   dA_other the change for everyone else. The phases follow
%   resilienceScores.m: recovery the n+1 states from the last removal to
%   the restored network (rho_r = Abar_total), failure the first n states
%   (D_f = 1 - Abar_total), with each sum divided as there. In recovery
%   dA_total therefore equals the corridor rho_r difference of the
%   accessibility scores (resilienceScores.m), bit for bit where each lens
%   has one order and up to rounding where random tie-breaking (D19) gives
%   it several (the curves are then the permutations' mean curves, the
%   scores the mean of the permutations' scores); in failure it equals
%   minus their D_f difference, up to rounding. A positive failure-phase dA
%   means the connected order keeps more accessibility while stations
%   fail; dDf_g = -dA_g gives the same change as a contribution to the
%   corridor's criticality score.
%
%   The secondary check of the plan is the layer's own scope: layer k's own
%   trips (the isolated lens's gravity model on S{k}) evaluated on S{k}, the
%   closest analogue of the local efficiency scores, with Abar_S(C),
%   Abar_S(I) and dA_S (each curve divided by its own intact value).
%
%   [D, info] = ACCESSIBILITYDECOMPOSITION(curves, layers) also returns the
%   baseline A_G(0) and the largest residual of the split.
%
%   Curves without the accessibility measure are the error
%   accessibilityDecomposition:measure; a layer table of another height
%   than the curves, the error accessibilityDecomposition:layers.
%
% INPUT
%   curves  stress-test curves (runStressTests.m) that hold the measure
%           "accessibility" and curves.accessibilityGroups
%   layers  table of the layers (loadNetwork.m's net.layers, necNames): name
%           and scaleLabel, in the order of the curves
%
% OUTPUT
%   D     one row per layer x metric x phase (15 x 6 x 2 = 180 on the NEC;
%         the metrics of curves.metrics, e.g. RWBC alone in the runner's
%         gravity runs, tracker row 35):
%           system, scale, metric (necNames abbreviation), phase
%           ("recovery" or "failure"), nStates (n_x)
%           share_own, share_cross, share_other   baseline shares
%                       A_g(0)/A_G(0), the same for every metric and phase
%           C_<g>, I_<g>, dA_<g>   Abar_g under each order and its change,
%                       g = own, cross, other, total
%           dDf_<g>     -dA_g (failure rows; NaN in recovery rows)
%           residual    dA_own + dA_cross + dA_other - dA_total
%           C_local, I_local, dA_local   the secondary check on S{k}
%   info  struct: baseline (A_G(0), trips times inverse cost),
%         maxResidual (largest |residual|), permutations (curves.permutations)
%
% See also RUNSTRESSTESTS, PERFORMANCEMEASURES, ACCESSIBILITYSUMS,
%          RESILIENCESCORES, COMPARELENSES.

% The curves must hold the accessibility measure and its user groups
if ~any(string(curves.measures) == "accessibility") || ~isfield(curves, "accessibilityGroups")
    error("accessibilityDecomposition:measure", ...
        "The curves hold no accessibility measure (cfg.performance ""accessibility"", tracker row 28).");
end
% The run's metrics (D43), the total curves A and the group curves Gp
nm = necNames();
M = nm.metrics;
M = M(ismember(M.name, string(curves.metrics)), :);   % the run's metrics
A = curves.accessibility;
Gp = curves.accessibilityGroups;
groups = Gp.groups;
K = size(A.(M.name(1)), 1);
if height(layers) ~= K
    error("accessibilityDecomposition:layers", "%d layers for curves of %d.", height(layers), K);
end

% Phase means of every group under each order, one row per layer, metric
% and phase
phases = ["recovery", "failure"];
nRows = K * height(M) * numel(phases);
[sysCol, scaleCol, metCol, phCol] = deal(strings(nRows, 1));
nSt = zeros(nRows, 1);
share = nan(nRows, numel(groups));
[Cg, Ig] = deal(nan(nRows, numel(groups) + 1));   % own, cross, other, total
[Cl, Il] = deal(nan(nRows, 1));
r = 0;
for k = 1:K
    for j = 1:height(M)
        name = M.name(j);
        cT = A.(name){k, 1};                         % corridor total: connected, isolated
        cS = A.(name){k, 2};                         % layer scope (secondary check)
        cg = cellfun(@(g) Gp.(g).(name){k, 1}, cellstr(groups), "UniformOutput", false);
        for p = 1:numel(phases)
            r = r + 1;
            sysCol(r) = layers.name(k);
            scaleCol(r) = layers.scaleLabel(k);
            metCol(r) = M.abbrev(j);
            phCol(r) = phases(p);
            nSt(r) = local_phaseCount(size(cT, 2), phases(p));
            for q = 1:numel(groups)
                share(r, q) = cg{q}(1, 1);
                [Cg(r, q), Ig(r, q)] = local_phaseMeans(cg{q}, phases(p));
            end
            [Cg(r, end), Ig(r, end)] = local_phaseMeans(cT, phases(p));
            [Cl(r), Il(r)] = local_phaseMeans(cS, phases(p));
        end
    end
end
% Changes C - I, the residual of the split, and the failure-phase changes
% as contributions to D_f
dA = Cg - Ig;
residual = sum(dA(:, 1:3), 2) - dA(:, 4);
dDf = -dA;
dDf(phCol == "recovery", :) = NaN;

% Output table: identifiers, baseline shares, C, I and dA of each group,
% dDf, the residual and the secondary check
D = table(sysCol, scaleCol, metCol, phCol, nSt, ...
    VariableNames=["system", "scale", "metric", "phase", "nStates"]);
for q = 1:numel(groups)
    D.("share_" + groups(q)) = share(:, q);
end
gAll = [groups, "total"];
for q = 1:numel(gAll)
    D.("C_" + gAll(q)) = Cg(:, q);
    D.("I_" + gAll(q)) = Ig(:, q);
    D.("dA_" + gAll(q)) = dA(:, q);
end
for q = 1:numel(gAll)
    D.("dDf_" + gAll(q)) = dDf(:, q);
end
D.residual = residual;
D.C_local = Cl;
D.I_local = Il;
D.dA_local = Cl - Il;

info = struct("baseline", Gp.baseline, "maxResidual", max(abs(residual)), ...
    "permutations", curves.permutations);
end


function [c, i] = local_phaseMeans(X, phase)
%LOCAL_PHASEMEANS  Phase means of the connected (row 1) and isolated (row 2)
%   curves of X (2-by-m), with resilienceScores.m's arithmetic: for the
%   phase "recovery" sum(x((m+1)/2:end)) / ((m+1)/2), for "failure"
%   sum(x(1:(m+1)/2-1)) / ((m+1)/2-1), with m = 2n+1 states. c and i are
%   the means of rows 1 and 2.
m = size(X, 2);
h = (m + 1) / 2;
if phase == "recovery"
    c = sum(X(1, h:end)) ./ h;
    i = sum(X(2, h:end)) ./ h;
else
    c = sum(X(1, 1:h - 1)) ./ (h - 1);
    i = sum(X(2, 1:h - 1)) ./ (h - 1);
end
end


function n = local_phaseCount(m, phase)
%LOCAL_PHASECOUNT  States of a phase: n+1 in recovery, n in failure.
%   m is the number of states of a curve, 2n+1.
h = (m + 1) / 2;
if phase == "recovery"
    n = h;
else
    n = h - 1;
end
end
