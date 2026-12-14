function od = tripDemand(net, rep, cfg)
%TRIPDEMAND  Gravity-model trips for the corridor and for each rail layer.
%
%   od = TRIPDEMAND(net, rep, cfg) is the third pipeline step (NEC_main.m
%   Section 3). It calls gravityOD.m with the model cfg.gravity:
%     corridor  ridership net.rshp (connected lens) and the station
%               distances rep.D, as bosWashMain.m Section 3 called
%               gravityMdl(G, true, true): distances(G), or on the PEG the
%               station distances d_ij(tau), so that a change of system
%               costs tau in the deterrence as well. net.rshp follows
%               cfg.ridership.connected (ridershipVectors.m, D17; tracker
%               row 27): the station totals ("sum", the baseline) or, at
%               multi-system stations, the largest system value
%               ("largest", the complete-overlap bound); loadNetwork.m
%               applies the rule, and this step checks that it is the
%               run's
%     layer k   ridership of layer k, net.rshpLayer{k}, with missing values
%               set to cfg.ridership.layerMissing (1 in Rev1), and the
%               distances within the layer, rep.layerD{k}, as Section 6 did:
%               the isolated lens sees no other layer
%
%   The deterrence form and parameter are cfg.gravity.form ("power" or
%   "exponential") and cfg.gravity.alpha (theta). The exponential form's
%   scale d0 (gravityOD.m) is cfg.gravity.scale for the corridor (NaN: the
%   median positive distance of rep.D) and, by cfg.gravity.layerScale, each
%   layer's own median ("localMedian", as the Rev1 sweep's isolated runs)
%   or the corridor's d0 ("corridor"). cfg.ridership.layerMissingRule says
%   which layer values count as missing: "nan" (Rev1 Section 6 and Rev2)
%   or "nonpositive", also infinite, zero and negative values, as the Rev1
%   sweep's isolated runs set them to 1 (gravityResilienceSensitivity.m;
%   tracker rows 16 and 35). A configuration saved before tracker row 35,
%   without layerScale, firstStage or layerMissingRule, runs with
%   "localMedian", "none" and "nan".
%
%   With cfg.gravity.firstStage = "haversine" the step also solves the
%   corridor model on the haversine weights of net.Ghav, the first stage of
%   the Rev1 sweep as run D ran it (gravityMdlSensitivity.m on the loader's
%   graph; decision D44), with the scale d0 of its own median distance, and
%   keeps its diagnostics; the trips of the analysis remain those on rep.D.
%
% INPUT
%   net   network part of the run state (loadNetwork.m): G, Ghav, S, rshp,
%         ridership.rule and rshpLayer
%   rep   representation (buildRepresentation.m): D, the N0-by-N0 station
%         distances of the corridor, and layerD, the K-by-1 cell of the
%         distances within each layer
%   cfg   configuration (necConfig.m): gravity and ridership
%
% OUTPUT  od, the demand part of the run state R:
%   corridor  struct: T (N0-by-N0 trips, T(i,j) from i to j), info
%             (gravityOD.m), ridership, the rule of net.rshp ("sum" or
%             "largest"), and diagnostics, the sweep's first-stage checks of
%             these trips on rep.D (gravityDiagnostics.m: demand, residuals,
%             trip lengths, system shares), one row of Supplementary Table 3
%   layer     K-by-1 struct array: T (trips among the stations of S{k}, in
%             S{k} order), info, rshp (the ridership used)
%   firstStage  only with cfg.gravity.firstStage = "haversine": weights
%             ("haversine"), info and diagnostics of the corridor model on
%             distances(net.Ghav); its trips are not kept
%
% ERRORS
%   tripDemand:ridership    net.rshp does not follow cfg.ridership.connected
%                           (load the network with loadNetwork(cfg))
%   tripDemand:layerScale, tripDemand:firstStage, tripDemand:layerMissingRule
%                           unknown setting
%
% See also GRAVITYOD, GRAVITYDIAGNOSTICS, LOADNETWORK, BUILDREPRESENTATION,
%          STATIONMETRICS.

% The connected-lens ridership must follow the run's rule (D17; row 27)
if ~isfield(net, "ridership") || net.ridership.rule ~= cfg.ridership.connected
    error("tripDemand:ridership", ...
        "The network's connected ridership does not follow the run's rule ""%s""; load it with loadNetwork(cfg).", ...
        cfg.ridership.connected);
end
% Settings of tracker row 35, with defaults for older configurations
g = cfg.gravity;
layerScale = local_field(g, "layerScale", "localMedian");
firstStage = local_field(g, "firstStage", "none");
missingRule = local_field(cfg.ridership, "layerMissingRule", "nan");
if ~ismember(layerScale, ["localMedian", "corridor"])
    error("tripDemand:layerScale", "Unknown gravity.layerScale ""%s""; use ""localMedian"" or ""corridor"".", layerScale);
end
if ~ismember(firstStage, ["none", "haversine"])
    error("tripDemand:firstStage", "Unknown gravity.firstStage ""%s""; use ""none"" or ""haversine"".", firstStage);
end
if ~ismember(missingRule, ["nan", "nonpositive"])
    error("tripDemand:layerMissingRule", ...
        "Unknown ridership.layerMissingRule ""%s""; use ""nan"" or ""nonpositive"".", missingRule);
end

% Corridor (connected lens), with the sweep's first-stage diagnostics
[T, info] = gravityOD(rep.D, net.rshp, g);
od = struct();
od.corridor = struct("T", T, "info", info, "ridership", net.ridership.rule);
od.corridor.diagnostics = gravityDiagnostics(T, net.rshp, rep.D, net.G);

% Layers (isolated lens): each layer's ridership and distances alone
gk = g;
if layerScale == "localMedian"
    gk.scale = NaN;                      % each layer's own median distance
else
    gk.scale = info.scale;               % corridor's d0 (NaN for the power law)
end
K = numel(net.S);
layer = struct("T", cell(K, 1), "info", cell(K, 1), "rshp", cell(K, 1));
for k = 1:K
    rk = net.rshpLayer{k};
    % Missing values: NaN only, or also Inf and values <= 0 (the Rev1
    % sweep's isolated runs)
    if missingRule == "nan"
        rk(isnan(rk)) = cfg.ridership.layerMissing;
    else
        rk(isnan(rk) | ~isfinite(rk) | rk <= 0) = cfg.ridership.layerMissing;
    end
    [layer(k).T, layer(k).info] = gravityOD(rep.layerD{k}, rk, gk);
    layer(k).rshp = rk;
end
od.layer = layer;

% First stage on the haversine weights (the Rev1 sweep as run D ran it)
if firstStage == "haversine"
    Dh = distances(net.Ghav);
    gh = g;
    gh.scale = NaN;                      % the sweep's own median distance
    [Th, ih] = gravityOD(Dh, net.rshp, gh);
    od.firstStage = struct("weights", "haversine", "info", ih, ...
        "diagnostics", gravityDiagnostics(Th, net.rshp, Dh, net.Ghav));
end
end


function v = local_field(s, name, default)
%LOCAL_FIELD  A setting as a string, with a default for older configurations.
%   v = LOCAL_FIELD(s, name, default) returns string(s.(name)), or
%   string(default) when s has no field name (configurations saved
%   before tracker row 35).
if isfield(s, name)
    v = string(s.(name));
else
    v = string(default);
end
end
