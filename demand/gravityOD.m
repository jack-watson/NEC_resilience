function [T, info] = gravityOD(D, rshp, model)
%GRAVITYOD  Gravity-model OD matrix from a station distance matrix.
%
%   [T, info] = GRAVITYOD(D, rshp, model) synthesizes station-to-station
%   trips with power-law deterrence d^-alpha or exponential deterrence
%   exp(-(alpha/d0)*d), productions = attractions = station ridership, and
%   optional doubly constrained Furness/IPF balancing. It is the NEC's one
%   gravity solver: the pipeline step tripDemand.m calls it for the
%   corridor and for every layer, gravityMdl.m (the Rev1 entry point) wraps
%   it, and the experiment runner's gravity configurations (tracker row 35)
%   use it in place of the solver copy in gravityMdlSensitivity.m, whose
%   arithmetic it reproduces bit for bit. The distance matrix is an input,
%   so the deterrence can use the station distances of G or the
%   transfer-penalized distances d_ij(tau) of the platform-expanded graph
%   (Rev2 decision of 24 Oct 2026: the OD is recomputed for every tau).
%   Renamed from pegGravityOD.m in tracker row 18.
%
%   [T, info] = GRAVITYOD(D, rshp) solves the Rev1 model: power law with
%   alpha = 1.5, doubly constrained, tolerance 1e-8, at most 30,000
%   balancing iterations.
%
% INPUTS
%   D      n-by-n station distances, e.g. distances(G) or
%          pegStationDistances(H, peg). Inf = unreachable (no trips); the
%          diagonal is ignored.
%   rshp   n-by-1 productions = attractions (annual ons/offs per station);
%          the connected lens uses G.Nodes.rshp. NaN entries (e.g. removed
%          stations) are treated as 0.
%   model  logical dCon (true = doubly constrained, the Rev1 setting) or a
%          struct with the fields of necConfig's cfg.gravity (the value of
%          both presets in brackets):
%            form               ["power"] "power", F = d^-alpha (Rev1's
%                               model), or "exponential",
%                               F = exp(-(alpha/d0)*d), the two forms of
%                               the Rev1 gravity sweep
%                               (gravityMdlSensitivity.m; tracker row 35)
%            alpha              [1.5] deterrence parameter theta
%            scale              [NaN] exponential only: the scale distance
%                               d0. NaN, or any value that is not positive
%                               and finite, takes the median of the
%                               positive finite off-diagonal entries of D,
%                               the sweep's default, which makes theta
%                               dimensionless
%            doublyConstrained  [true] logical
%            tol                [1e-8] balancing tolerance on the largest
%                               row or column error relative to the total
%            maxIter            [30,000] most balancing iterations
%          form and scale may be absent ("power" and NaN); alpha,
%          doublyConstrained, tol and maxIter are required. Other fields
%          (layerScale, firstStage) are tripDemand.m's. An empty or absent
%          model means true, the Rev1 model.
%
% OUTPUTS
%   T      n-by-n OD matrix, T(i,j) = trips from i to j; diag(T) = 0.
%   info   struct with the fields of gravityMdl.m, then those of the
%          sweep's run summary:
%            alpha       deterrence parameter
%            model       'gravity-power' or 'gravity-exponential' (char)
%            dCon        true if doubly constrained
%            K           factor of the unconstrained model (0 if no pair
%                        has a deterrence weight); NaN if doubly constrained
%            totalTrips  sum(T(:))
%            iters       balancing iterations run (0 if unconstrained)
%            converged   tolerance met (true if unconstrained)
%            rowL1Err    L1 norm of the row residuals sum(T,2) - P
%            colL1Err    L1 norm of the column residuals sum(T,1).' - A
%            form        "power" or "exponential"
%            scale       d0 of the exponential form; NaN for the power law
%            betaPerDistance  alpha/d0; NaN for the power law
%          Without positive ridership (or with n = 0), T = zeros(n) and
%          info has alpha NaN, totalTrips 0, K NaN, converged true and
%          scale and betaPerDistance NaN, and no iters, rowL1Err or
%          colL1Err.
%
% ERRORS
%   gravityOD:form  model.form is neither "power" nor "exponential".
%
% NOTES
%   * With the defaults the code below is the OD part of the Rev1
%     gravityMdl.m line for line, and reproduces its trips bit for bit
%     (decision D32, tier 1). On the Rev1 graph the corridor, Amtrak and CT
%     Rail models stop at the 30,000-iteration cap without meeting the
%     tolerance (Lorton Auto Train has no links; New Haven holds 50.07% of
%     CT Rail's ridership), so their trips are the state after exactly
%     30,000 iterations; the cap, tolerance and update order must stay.
%   * The unconstrained model scales one factor K so that sum(T) = sum(P).
%   * Only pairs at a positive finite distance get a deterrence weight, as
%     in the sweep: a zero off-diagonal distance (none on the NEC graphs,
%     whose rescaled costs are at least 1) gets none, unreachable pairs
%     none. The sweep's balancing loop also zeroed the diagonal of T at
%     every iteration; F's diagonal is zero, so the trips are the same
%     bit for bit.
%
% See also TRIPDEMAND, GRAVITYMDL, PEGSTATIONDISTANCES, NECCONFIG.

% --- Model settings ----------------------------------------------------------
alpha = 1.5;                         % Rev1 deterrence exponent
tol = 1e-8;                          % Rev1 tolerance
maxIter = 30000;                     % Rev1 iteration cap
form = "power";                      % Rev1 deterrence form
scale = NaN;                         % exponential scale d0: the median distance
% model: absent or empty (the Rev1 model), a cfg.gravity struct, or dCon
if nargin < 3 || isempty(model)
    dCon = true;
elseif isstruct(model)
    if isfield(model, "form")
        form = string(model.form);
    end
    if ~ismember(form, ["power", "exponential"])
        error("gravityOD:form", ...
            "Unknown deterrence form ""%s""; use ""power"" or ""exponential"".", form);
    end
    dCon = model.doublyConstrained;
    alpha = model.alpha;
    tol = model.tol;
    maxIter = model.maxIter;
    if isfield(model, "scale") && ~isempty(model.scale)
        scale = double(model.scale);
    end
else
    dCon = logical(model);
end

% --- Productions and attractions ------------------------------------------
n = size(D, 1);
P = double(rshp(:));                 % productions
P(isnan(P)) = 0;                     % removed or unknown stations produce nothing
A = P;                               % attractions (as specified in gravityMdl.m)
totalP = sum(P);
% No demand: no trips, and an info without the balancing fields
if totalP <= 0 || n == 0
    T = zeros(n);
    info = struct('alpha', NaN, 'model', char("gravity-" + form), 'dCon', dCon, ...
        'totalTrips', 0, 'K', NaN, 'converged', true, 'form', form, ...
        'scale', NaN, 'betaPerDistance', NaN);
    return
end

% ------------------------ deterrence ------------------------------------
% F = d^(-alpha) or exp(-(alpha/d0)*d) at positive finite distances; zero on
% the diagonal and for unreachable pairs (the sweep's buildDeterrence).
F = zeros(n, n);
posMask = isfinite(D) & D > 0 & ~eye(n);
d0 = NaN;
betaPerDistance = NaN;
switch form
    case "power"
        F(posMask) = D(posMask) .^ (-alpha);
    case "exponential"
        if isfinite(scale) && scale > 0
            d0 = scale;
        else
            d0 = median(D(posMask));
        end
        betaPerDistance = alpha / d0;
        F(posMask) = exp(-betaPerDistance .* D(posMask));
end
F(~isfinite(F)) = 0;

% ------------------------ OD synthesis ----------------------------------
if ~dCon
    % Unconstrained gravity with global scaling K so that sum(T) = sum(P).
    base = (P * A.');
    base = base .* F;
    Ssum = sum(base(:));
    if Ssum <= 0
        T = zeros(n);
        infoK = 0;
    else
        infoK = totalP / Ssum;
        T = infoK * base;
    end
    converged = true;
    iters = 0;
else
    % Doubly constrained: T_ij = a_i * b_j * P_i * A_j * F_ij with rows
    % summing to P and columns to A (Furness / IPF).
    % (gravityMdl.m also initialized a = ones(n,1), which is overwritten
    % before use; only b's starting value matters.)
    b = ones(n, 1);
    converged = false;
    posP = P > 0;
    posA = A > 0;
    for iters = 1:maxIter
        % a_i = 1 / sum_j (b_j * A_j * F_ij)
        denom_row = F * (b .* A);
        a_new = zeros(n, 1);
        idx = (denom_row > 0) & posP;
        a_new(idx) = 1 ./ denom_row(idx);
        a = a_new;
        % b_j = 1 / sum_i (a_i * P_i * F_ij)
        denom_col = F.' * (a .* P);
        b_new = zeros(n, 1);
        idx = (denom_col > 0) & posA;
        b_new(idx) = 1 ./ denom_col(idx);
        b = b_new;
        % Trips and convergence check on row and column sums
        T = (a .* P) * ((b .* A).');
        T = T .* F;
        rowErr = max(abs(sum(T, 2) - P)) / max(1, totalP);
        colErr = max(abs(sum(T, 1).' - A)) / max(1, totalP);
        if max(rowErr, colErr) < tol
            converged = true;
            break
        end
    end
    infoK = NaN;
end

% Strict zero diagonal (no self-trips).
T(1:n+1:end) = 0;

% ------------------------ diagnostics -----------------------------------
% gravityMdl.m's fields, then the sweep's (form, scale, betaPerDistance)
info = struct();
info.alpha      = alpha;
info.model      = char("gravity-" + form);
info.dCon       = dCon;
info.K          = infoK;
info.totalTrips = sum(T(:));
info.iters      = iters;
info.converged  = converged;
info.rowL1Err   = norm(sum(T, 2) - P, 1);
info.colL1Err   = norm(sum(T, 1).' - A, 1);
info.form       = form;
info.scale      = d0;
info.betaPerDistance = betaPerDistance;
end
