function rep = buildRepresentation(net, cfg)
%BUILDREPRESENTATION  The station-level representation the metrics are computed on.
%
%   rep = BUILDREPRESENTATION(net, cfg) is the second pipeline step
%   (NEC_main.m Section 2). For cfg.representation = "G" (the rev1 preset)
%   it returns the station graph's distances:
%     kind     "G"
%     tau      0 (G has no transfers to penalize; cfg.tau must be 0)
%     D        N0-by-N0 station distances, distances(net.G), the matrix
%              gravityMdl.m computed for the corridor (bosWashMain.m Section 3)
%     layerD   K-by-1 cell: distances within each layer subgraph net.S{k},
%              as gravityMdl.m computed them for the isolated lens (Section 6)
%   On G the connected-lens efficiency loss uses net.Geff (loadNetwork.m).
%
%   For cfg.representation = "PEG" (decision D30: every Rev2 run) it builds
%   the platform-expanded graph of net.G at transfer penalty cfg.tau
%   (buildPEG.m with the pipeline's layers net.S and buildPEG's other
%   defaults, validation included; its warning about tau = 0 is silenced)
%   and returns
%     kind     "PEG"
%     tau      cfg.tau
%     H, peg   the PEG and its maps and checks (buildPEG.m); a PEG that
%              fails buildPEG's validation is an error
%     D        N0-by-N0 station distances d_ij(tau), the minimum over the
%              platforms of the two stations (pegStationDistances.m); at
%              tau = 0 they equal distances(net.G) up to rounding
%     layerD   as for G: a layer alone has no transfers between systems, so
%              the isolated lens does not depend on tau
%     Heff, pegEff  the PEG of net.Geff, whose costs the connected-lens
%              efficiency loss uses when cfg.efficiencyWeights is
%              "haversine" (Rev1 as run, D18); empty for "segment", when
%              the efficiency loss uses H
%   Station i of the PEG is node i of net.G. The station ridership of the
%   PEG's platforms, H.Nodes.rshpStation, is the run's connected-lens
%   ridership net.rshp (cfg.ridership.connected, D17; tracker row 27), so
%   that a call of pegStationCentrality.m without trips models the same
%   demand; buildPEG.m writes G.Nodes.rshp, which equals net.rshp under
%   "sum".
%
% INPUT
%   net   network step of the run (loadNetwork.m): G and S; for the PEG also
%         rshp, and Geff under efficiencyWeights "haversine"
%   cfg   configuration (necConfig): representation, tau and, for the PEG,
%         efficiencyWeights
%
% ERRORS
%   buildRepresentation:unknown   a representation other than "G" or "PEG"
%   buildRepresentation:tau       a nonzero cfg.tau with "G"
%   buildRepresentation:efficiencyWeights   an efficiencyWeights other than
%                                 "haversine" or "segment", with "PEG"
%   buildRepresentation:stations  the PEG's stations are not G's, in G order
%   buildRepresentation:pegValidation   peg.validation.passed is false
%
% See also LOADNETWORK, TRIPDEMAND, STATIONMETRICS, BUILDPEG, PEGSTATIONDISTANCES.

switch cfg.representation
    case "G"
        % Rev1's representation: the station graph, with no transfer penalty
        if cfg.tau ~= 0
            error("buildRepresentation:tau", ...
                "The station graph G has no transfer penalty; tau = %g needs the PEG.", cfg.tau);
        end
        rep = struct();
        rep.kind = "G";
        rep.tau = 0;
        rep.D = distances(net.G);
        rep.layerD = cellfun(@distances, net.S, "UniformOutput", false);
    case "PEG"
        % The PEG at tau (D30), with the run's connected-lens ridership on
        % its platforms; station distances are the minimum over platforms
        rep = struct();
        rep.kind = "PEG";
        rep.tau = cfg.tau;
        [rep.H, rep.peg] = local_peg(net.G, cfg.tau, net.S);
        rep.H = local_ridership(rep.H, net);
        rep.D = pegStationDistances(rep.H, rep.peg);
        % The isolated lens: distances within each layer alone, as for G
        rep.layerD = cellfun(@distances, net.S, "UniformOutput", false);
        % A second PEG for the efficiency loss on the loader's haversine
        % weights (net.Geff), as Rev1 ran it (D18); with "segment" the
        % efficiency loss uses H
        switch cfg.efficiencyWeights
            case "haversine"
                [rep.Heff, rep.pegEff] = local_peg(net.Geff, cfg.tau, net.S);
                rep.Heff = local_ridership(rep.Heff, net);
            case "segment"
                rep.Heff = [];
                rep.pegEff = [];
            otherwise
                error("buildRepresentation:efficiencyWeights", ...
                    "Unknown efficiencyWeights ""%s"".", cfg.efficiencyWeights);
        end
    otherwise
        error("buildRepresentation:unknown", "Unknown representation ""%s"".", cfg.representation);
end
end


function H = local_ridership(H, net)
%LOCAL_RIDERSHIP  The run's connected-lens ridership as the station ridership
%   of every platform (buildPEG.m's rshpStation): H is a PEG, net the
%   network step; platform p gets net.rshp of its station H.Nodes.stationIdx(p).
%   H is returned unchanged when net has no rshp or H no rshpStation.
if isfield(net, "rshp") && ismember("rshpStation", string(H.Nodes.Properties.VariableNames))
    H.Nodes.rshpStation = net.rshp(double(H.Nodes.stationIdx));
end
end


function [H, peg] = local_peg(G, tau, S)
%LOCAL_PEG  buildPEG with the pipeline's layers; tau = 0 is supported by
%   the peg* functions, so buildPEG's warning about it is silenced.
%   G is a station graph, tau the transfer penalty and S the layer
%   subgraphs; H and peg are buildPEG's outputs, checked for the station
%   order of G and for buildPEG's validation (errors
%   buildRepresentation:stations and buildRepresentation:pegValidation).
w = warning("off", "buildPEG:zeroTau");
cleanup = onCleanup(@() warning(w));
[H, peg] = buildPEG(G, tau, Layers=S, Verbose=false);
if ~isequal(peg.stationNames(:), string(G.Nodes.Name))
    error("buildRepresentation:stations", "The PEG's stations are not in the order of G.");
end
if isfield(peg, "validation") && isstruct(peg.validation) && isfield(peg.validation, "passed") ...
        && ~peg.validation.passed
    error("buildRepresentation:pegValidation", ...
        "The PEG at tau = %g fails buildPEG's validation (peg.validation).", tau);
end
end
