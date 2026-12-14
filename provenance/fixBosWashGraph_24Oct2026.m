function [G_new, changeLog, info] = fixBosWashGraph_24Oct2026(oldFile, opts)
%FIXBOSWASHGRAPH_24OCT2026  Corrected NEC station graph (audit of 24 Oct 2026).
%
%   [G_new, changeLog, info] = FIXBOSWASHGRAPH_24OCT2026(oldFile)
%   [G_new, changeLog, info] = FIXBOSWASHGRAPH_24OCT2026(oldFile, Name=Value)
%
%   Reads the single-layer L-space station graph G (called G_old below) from
%   oldFile, the Rev1 data file BosWash_graph_21Jun2026.mat in data,
%   applies every correction confirmed by the 24 Oct 2026 audit, and
%   returns the corrected graph G_new, a log with one row per change, and a
%   struct of diagnostics and checks. oldFile is only read, never written.
%   This function wrote the graph file BosWash_graph_24Oct2026.mat in data.
%
%   The function is hard-coded for that one file. Every correction names the
%   stations and edges it touches and first asserts that G_old holds exactly
%   what the audit found there (values, adjacencies, distances). On any other
%   input it therefore stops with an error at the first mismatch instead of
%   guessing.
%
% -------------------------------------------------------------------------
% INPUT
% -------------------------------------------------------------------------
%   oldFile    Path (string or char) to BosWash_graph_21Jun2026.mat, e.g.
%              fullfile("data", "BosWash_graph_21Jun2026.mat") from the
%              repository root; recorded as info.file. The file must
%              contain the variable G (MATLAB graph with 1,659 nodes and
%              1,822 edges). Its other variables (Gprime, eTnew, params)
%              are not used.
%
% NAME-VALUE OPTIONS (default in brackets)
%   SaveTo     [""] If not empty, save G (= G_new), changeLog and info to
%              this .mat file, e.g. fullfile("data",
%              "BosWash_graph_24Oct2026.mat"). G_new is saved under the
%              name G, as in the Rev1 file, so loadNetwork.m
%              (initBosWashGraph.m before tracker row 18) reads it without
%              changes.
%   Overwrite  [false] Allow SaveTo to replace an existing file. Writing to
%              oldFile itself is refused in every case (the two paths are
%              compared as absolute paths, ignoring case).
%   HalveGCM   [true] Step A5: halve the Grand Central Madison LIRR value
%              (17.1 M -> 8.55 M) as Supplement S5 states. The audit found
%              that the other LIRR values are on/off counts (the LIRR column
%              sums to 2.00 x LIRR's 2019 trips), as is the 17.1 M "origin or
%              destination" figure of the 2024 press release; with false, GCM
%              keeps 17.1 M (consistent with the other LIRR stations) and S5
%              should be corrected instead.
%   Verbose    [true] Print a summary of the changes and checks.
%
% -------------------------------------------------------------------------
% OUTPUTS
% -------------------------------------------------------------------------
%   G_new      Corrected MATLAB graph (undirected, simple, connected).
%              Kept from G_old:
%                Nodes: Name, index, lat, lon, el_plt, el_trk, line, system,
%                       scale, bridge, bridge_sys, rshp, rshp_<sys> (15)
%                Edges: EndNodes, Weight, matchTF, segment_km,
%                       measure_status, havdist_km
%              Removed (stale outputs of earlier runs; no code in the
%              repository reads them): Nodes.Var29 (an old copy of the
%              rshp_<sys> columns), Nodes.pwbc, Nodes.rwbc (NEC_main.m,
%              bosWashMain.m in Rev1, recomputes RWBC).
%              Added:
%                Nodes.layers  cell; entry i is a string column of the rail
%                              layers serving station i, as "<scale>|<system>"
%                              keys, e.g. ["Commuter|NJT"; "National|Amtrak"].
%                Edges.layers  cell; entry e lists the layers operating link
%                              e. Empty (0-by-1) for pedestrian "bridge"
%                              links between distinct stations of different
%                              systems.
%              New values of Edges.measure_status (links added or
%              re-measured here; see CORRECTIONS):
%                "GTFS"      length along the operator's GTFS shape between
%                            the two stops (feeds retrieved 24 Oct 2026;
%                            the value is hard-coded below with its shape)
%                "TRANSFER"  walking transfer; straight-line length
%                "SPLICED"   sum of two measured links (step E2)
%              The layer lists are authoritative for layer membership. Build
%              the 15 system subgraphs with splitByLayers.m (folder
%              network), which loadNetwork.m calls.
%              Do not use splitByScaleSys.m on G_new: its hard-coded removal
%              lists name edges and memberships deleted here (MATLAB's
%              findedge/rmedge then fail), and its scale-by-system
%              cross-product would recreate false memberships (e.g.
%              Pennsauken and Lindenwold in SEPTA Regional Rail: their
%              labels are {NJT, Philadelphia} x {Commuter, Urban}). Code
%              that reads the system/scale labels instead of the layer
%              lists has the same problem.
%   changeLog  Table with one row per change, in the order applied:
%                step      audit item, e.g. "A1" (see CORRECTIONS)
%                category  "ridership" | "label" | "membership" | "edge" |
%                          "merge" | "node" | "attribute"
%                action    what was done
%                target    station, or edge as "A -- B"
%                variable  variable changed ("" if not applicable)
%                oldValue  value before (text)
%                newValue  value after (text)
%                note      evidence or reason
%   info       Struct:
%                file        input file name
%                layers      table of the 15 layers (key, scale, system, code,
%                            rshpVar) with stations, links and connected
%                            components before (Rev1) and after
%                counts      stations, links, interchanges (stations of two
%                            or more layers) and three-scale stations
%                            (a commuter, the Amtrak and an urban layer) before
%                            and after; bridge links; changes logged
%                checks      struct of logical checks on G_new (all true)
%                reportOnly  table of problems found by the audit but not
%                            changed here (judgment calls, missing data)
%                missingRidership  table of (station, layer) memberships of
%                            G_new whose rshp_<layer> is NaN or 0. Such a
%                            value adds nothing to the station total rshp;
%                            in the layer's own gravity model tripDemand.m
%                            sets NaN (and, under layerMissingRule
%                            "nonpositive", also 0) to
%                            cfg.ridership.layerMissing, 1
%                rev1Split   struct (available, identical, detail):
%                            comparison of the Rev1 layer logic embedded
%                            below with splitByScaleSys.m, made when that
%                            file is on the path (folder network, which
%                            necPaths adds)
%                componentSizes  sizes of the connected components of G_new
%
% -------------------------------------------------------------------------
% ERRORS
% -------------------------------------------------------------------------
%   fixBosWashGraph:check    an expectation of the audit fails (the input is
%                            not the Rev1 graph), or a check of section 3;
%                            the message begins with the step, e.g.
%                            "[A6] ..." or "[checks] failed: ..."
%   fixBosWashGraph:noFile, fixBosWashGraph:noGraph
%                            oldFile is missing or holds no graph G
%   fixBosWashGraph:node, fixBosWashGraph:edge, fixBosWashGraph:rev1
%                            a named station or link is not in G
%   fixBosWashGraph:merge    a merge would duplicate a hub name, a
%                            ridership value or a link
%   fixBosWashGraph:saveOverInput, fixBosWashGraph:exists
%                            SaveTo is refused (see SaveTo, Overwrite)
%
% -------------------------------------------------------------------------
% CORRECTIONS (step IDs as used in changeLog)
% -------------------------------------------------------------------------
%   A  Ridership
%     A1  rshp_VRE at 9 North Jersey Coast Line stations (Point Pleasant ..
%         Monmouth Park) set to NaN. Each value is an exact copy of rshp_NJT
%         at the station 9 rows further up the line (Little Silver ..
%         Avenel); none of the 9 is a VRE station.
%     A2  rshp_LIRR at Mystic, CT set to NaN: a copy of its rshp_Amtrak.
%     A3  rshp_SEPTAReg at the hub "Ardmore" set to NaN: a copy of the value
%         on Ardmore_ 1184 (that node is merged into the hub in D2).
%     A4  rshp_LIRR at the hub "Grand Central Station" set to NaN: a copy of
%         the value on Grand Central_ 1658 (Grand Central Madison, merged
%         into the hub in D2).
%     A5  rshp_LIRR at Grand Central_ 1658 halved, 17.1 M -> 8.55 M, as
%         Supplement S5 states ("17.1 million alights and egresses ...
%         Dividing this number by two gives the ridership value used").
%         Skipped with HalveGCM = false (see that option).
%     A6  rshp_MNR at all 114 Metro-North stations replaced by the series
%         that rshp already used (kept in Var29.rshp_MNR): the S5 source
%         (MTA 2018 weekday boardings x 0.989691, annualized). The replaced
%         top-level series was about one third of it (median ratio 3.18).
%     A7  rshp_NJT restored at the 8 Port Jervis Line stations (NJT layer)
%         from Var29.rshp_NJT; rshp already held these values.
%     A8  rshp_CTRail at the six stations Stamford .. West Haven
%         re-allocated: S5 allocates CT Rail ridership there in proportion
%         to Metro-North ridership, and the stored values were exactly
%         proportional to the series replaced in A6. The total is kept.
%     A9  rshp_LIRR at the hub "Broadway" (Broadway Junction / East New
%         York) set to NaN: it is the value of Broadway_ 1547 (Port
%         Washington Branch, Flushing), a name match 11 km away.
%     A10 rshp_PATH at "West 4th/Washington Sq/9th St" (a copy of Christopher
%         St) set to 9th Street's value: the PATH 2019 station sum
%         82,219,587 minus the other 12 stations (4,933.7 per day x 365).
%     A11 rshp_NYC at the hub "Penn Station NYC" reduced from 51,599,040 to
%         25,967,676, MTA's 2019 value for 34 St-Penn Station (1/2/3): it
%         also held the A/C/E value (25,631,364), which the separate node
%         34 St-Penn Station_ 344 carries. S5 states that the hub includes
%         the IRT station only.
%     A12 Check: rshp equals the column sum at every station not corrected.
%     A13 Var29, pwbc and rwbc removed (stale; see OUTPUTS).
%   B  Labels and layer memberships
%     B1  SEPTA Regional Rail membership (Commuter|Philadelphia) removed at
%         Princeton Junction, Princeton, Hamilton, Cherry Hill, Lindenwold,
%         Atco (system label "Philadelphia" removed) and Pennsauken (label
%         kept for the River LINE, Urban|Philadelphia). None has SEPTA
%         Regional service or ridership; every SEPTA Regional link at them
%         duplicates an NJT link.
%     B2  Empty-string scale entries removed at Princeton Junction, Trenton,
%         30th St and Ardmore.
%   C  Links
%     C1  8 spurious links removed:
%           Backlick Road - Burke Centre      skips Rolling Road (VRE)
%           Mt Vernon LR - Cherry Hill LR     0 km link between stations
%                                             4.7 km apart, not adjacent
%           Park St - South Station           skips Downtown Crossing (T)
%           Georgia Ave - West Hyattsville    skips Fort Totten (WMATA)
%           North Bethesda - Rockville        skips Twinbrook (WMATA)
%           Camden Yards - Penn Stn Baltimore no MARC service; the Light
%                                             RailLink path remains
%           Union - Newark Broad Street       no NJT service (the Raritan
%                                             Valley Line runs to Newark Penn)
%           PATH WTC - Chambers St (1/2/3)    no pedestrian connection
%     C2  York St (F) rewired from High St to Jay St-MetroTech.
%     C3  The 2/5 branch rewired: 149 St-Grand Concourse joins 135 St, not
%         145 St (142 St Junction lies between 135 St and 145 St).
%     C4  Lexington Market Metro SubwayLink - Light RailLink transfer added
%         (109 m), joining Baltimore's two lines.
%     C5  The MFL link 15th St - 30th St returned to the SEPTA Metro layer
%         (splitByScaleSys.m removed it in error).
%     C6  Link layers kept only where both end stations are members.
%     C7  Queens (NYC Subway): the R joins Lexington Av/59 St to Queens
%         Plaza through the 60 St Tunnel (G routed it via Queensboro Plaza
%         and a link Queensboro Plaza - Queens Plaza that has no track and
%         no free transfer); the 63 St Connector (F) joins 21 St-Queensbridge
%         to 36 St, not to Northern Blvd; the express-track link Queens
%         Plaza - Northern Blvd, past 36 St, Steinway St and 46 St, removed.
%     C8  Amtrak at Richmond (2019 timetable): Newport News trains run
%         Staples Mill Road - Main Street - Williamsburg, Norfolk and
%         long-distance trains Staples Mill Road - Petersburg. The links
%         Williamsburg - Staples Mill Road (past Main Street) and Main
%         Street - Petersburg (no train) are replaced by Williamsburg -
%         Main Street.
%     C9  Nine measured lengths replaced by the GTFS distance. Of the 52
%         links that Supplement S3's flag rule covers (length/straight line
%         >= 1.5 or < 0.97), these differ from the GTFS distance by more
%         than 25% and 0.15 km: Van Dorn Street - Alexandria (shorter than
%         the straight line), Martin Airport - Penn Station Baltimore,
%         Dorsey - St. Denis, Denville - Mount Tabor, 163 St - 168 St,
%         18 St - 14 St, Atlantic Av - Broadway Junction, DeKalb Av - Jay
%         St-MetroTech, Pentagon City - Crystal City.
%     Lengths of new links (C2, C3, C7, C8, D4, D5) are distances along the
%     operators' GTFS shapes (measure_status "GTFS"; stops projected onto
%     the shape segments), which agree with the measured lengths of
%     neighbouring links to within about 4%.
%   D  Merges (createHub 'replace' semantics; edge attributes are kept)
%     D1  Secaucus Junction Upper and Lower Level: duplicate nodes (same
%         coordinates, same 8 neighbours, same ridership).
%     D2  Bridge pairs that are one station facility: Paoli, Ardmore,
%         Lindenwold (PATCO-NJT), Grand Central (GCM-GCT), Fern Rock TC.
%     D3  Amtrak stations 14-38 m from a commuter station but neither merged
%         nor linked: Providence, Route 128, Anderson/Woburn, Haverhill,
%         Framingham, Worcester (MBTA); Downingtown, Exton (SEPTA); Burke
%         Centre (VRE).
%     D4  Hub "Norristown" re-assembled. It joined the Norristown High Speed
%         Line terminal with the Regional Rail station Norristown - Elm
%         Street (0.81 km apart) and copied the ridership of the separate
%         Regional Rail node at the transportation center. Elm Street
%         becomes its own station (no ridership in the data); the NHSL
%         terminal is merged with Norristown Transportation Center_ 1108.
%     D5  Hub "Jamaica" re-assembled. It joined LIRR Jamaica with the
%         subway terminal Jamaica Center-Parsons/Archer (0.69 km apart),
%         while the subway station connected to the LIRR station, Sutphin
%         Blvd-Archer Av-JFK Airport (0.1 km), was a separate node. Jamaica
%         Center becomes its own station (with its ridership); LIRR Jamaica
%         is merged with Sutphin Blvd-Archer Av-JFK Airport_ 650. The hub's
%         five LIRR links, measured from the old midpoint position, take
%         their GTFS lengths from LIRR Jamaica.
%   E  Stations
%     E1  Isolated Lorton Auto Train station removed (no in-region link;
%         its 236,035 trips are the gravity-model demand residual of S4.1;
%         with it, the doubly constrained model ran to its iteration cap).
%     E2  Two Metro-North maintenance facilities spliced out of their lines:
%         Highbridge Yard (employees-only platform) and Springdale MW
%         Facility; each pair of links is replaced by one with the summed
%         measured length.
%   F  Derived attributes
%     F1  system/scale lists checked against the layer lists.
%     F2  bridge/bridge_sys recomputed from the remaining bridge links.
%     F3  rshp = sum of the 15 rshp_<sys> columns at every station.
%     F4  havdist_km from the final coordinates; Weight =
%         rescale(segment_km, 1, 2), as stored in the Rev1 file.
%     F5  Nodes.layers and Edges.layers written; working variables dropped.
%
% -------------------------------------------------------------------------
% EXAMPLE
% -------------------------------------------------------------------------
%   The call that wrote BosWash_graph_24Oct2026.mat, from the repository
%   root; on Windows fullfile gives the relative path that info.file
%   records, and necPaths puts splitByScaleSys.m on the path for
%   info.rev1Split. The file exists, so a rerun needs another SaveTo or
%   Overwrite=true.
%     necPaths(Provenance=true);   % addpath(genpath(cd)) before row 18
%     [G_new, changeLog, info] = fixBosWashGraph_24Oct2026( ...
%         fullfile("data", "BosWash_graph_21Jun2026.mat"), ...
%         SaveTo=fullfile("data", "BosWash_graph_24Oct2026.mat"));
%   Downstream, the pipeline's first step (NEC_main.m Section 1) reads it:
%     net = loadNetwork(fullfile("data", "BosWash_graph_24Oct2026.mat"));
%   net.G has the costs Weight = rescale(segment_km, 1, 2), and net.S the
%   15 layers from splitByLayers.m, which replaces splitByScaleSys.m.
%
% See also SPLITBYLAYERS, SPLITBYSCALESYS, CREATEHUB, LOADNETWORK.


% =========================================================================
% 0. ARGUMENTS AND INPUT
% =========================================================================
arguments
    oldFile {mustBeTextScalar}
    opts.SaveTo {mustBeTextScalar} = ""
    opts.Overwrite (1,1) logical = false
    opts.HalveGCM (1,1) logical = true
    opts.Verbose (1,1) logical = true
end
oldFile = string(oldFile);
saveTo  = string(opts.SaveTo);

if ~isfile(oldFile)
    error("fixBosWashGraph:noFile", "File not found: %s", oldFile);
end
S0 = load(oldFile, "G");                 % read only the variable G
if ~isfield(S0, "G") || ~isa(S0.G, "graph")
    error("fixBosWashGraph:noGraph", "%s does not contain a graph variable G.", oldFile);
end
G     = S0.G;                            % working copy; becomes G_new
G_old = S0.G;                            % untouched copy for summaries
clear S0

% Log of changes: one cell row per change, converted to a table at the end.
% Columns: step, category, action, target, variable, oldValue, newValue, note
LOG = cell(0, 8);


% =========================================================================
% 1. CONFIRM THAT THE INPUT IS THE REV1 FILE
% =========================================================================
% Every correction below names stations and values found by the audit, so
% the input must be exactly the Rev1 graph. These checks are a fingerprint.
needN = ["Name","index","lat","lon","el_plt","el_trk","line","system","scale", ...
         "bridge","bridge_sys","rshp","Var29","pwbc","rwbc"];
needE = ["EndNodes","Weight","matchTF","segment_km","measure_status","havdist_km"];
local_assert(all(ismember(needN, string(G.Nodes.Properties.VariableNames))), "1", ...
    "G.Nodes lacks one of: " + strjoin(needN, ", "));
local_assert(all(ismember(needE, string(G.Edges.Properties.VariableNames))), "1", ...
    "G.Edges lacks one of: " + strjoin(needE, ", "));
local_assert(numnodes(G) == 1659 && numedges(G) == 1822, "1", ...
    sprintf("expected 1,659 nodes and 1,822 edges; found %d and %d", numnodes(G), numedges(G)));
local_assert(~ismultigraph(G) && ~any(strcmp(G.Edges.EndNodes(:,1), G.Edges.EndNodes(:,2))), ...
    "1", "expected a simple graph (no parallel edges, no self-loops)");
local_assert(abs(sum(G.Nodes.rshp) - 2962484686.458556) < 1e-3, "1", ...
    "total rshp differs from the Rev1 value 2,962,484,686.46");
local_assert(isequal(G.Edges.Weight, rescale(G.Edges.segment_km, 1, 2)), "1", ...
    "Weight is not rescale(segment_km, 1, 2) as stored in the Rev1 file");
local_assert(numel(unique(G.Nodes.index)) == 1659 && max(G.Nodes.index) == 1876, "1", ...
    "node index values differ from the Rev1 file");


% =========================================================================
% 2. THE 15 RAIL LAYERS AND THEIR REV1 MEMBERSHIPS
% =========================================================================
% --- 2.1 Layer table ------------------------------------------------------
% One row per (scale, system) layer, in the order produced by
% splitByScaleSys.m (lower-case (scale, system) pairs sorted as rows) and
% assumed by rshpVarNames in Rev1's bosWashMain.m (now the layer table of
% necNames.m). "code" is the short name used in the ridership columns
% rshp_<code>.
LAY = table( ...
    ["Commuter";"Commuter";"Commuter";"Commuter";"Commuter";"Commuter";"Commuter";"Commuter"; ...
     "National";"Urban";"Urban";"Urban";"Urban";"Urban";"Urban"], ...
    ["CT Line";"LIRR";"MARC";"MBTA";"MetroNorth";"NJT";"Philadelphia";"VRE"; ...
     "Amtrak";"Baltimore";"MBTA";"NYC";"PATH";"Philadelphia";"WMATA"], ...
    ["CTRail";"LIRR";"MARC";"MBTACom";"MNR";"NJT";"SEPTAReg";"VRE"; ...
     "Amtrak";"Baltimore";"T";"NYC";"PATH";"SEPTAMetro";"WMATA"], ...
    'VariableNames', {'scale', 'system', 'code'});
LAY.key     = LAY.scale + "|" + LAY.system;   % e.g. "Commuter|NJT"
LAY.rshpVar = "rshp_" + LAY.code;             % e.g. "rshp_NJT"
K = height(LAY);                              % 15
kOf = @(code) find(LAY.code == code);         % layer index from its code
kNJT = kOf("NJT");   kSR  = kOf("SEPTAReg");   kSM  = kOf("SEPTAMetro");
kMNR = kOf("MNR");   kVRE = kOf("VRE");        kLIR = kOf("LIRR");
kNYC = kOf("NYC");   kBAL = kOf("Baltimore");  kAMT = kOf("Amtrak");

% --- 2.2 Rev1 memberships (station x layer) and link ownership ------------
% local_rev1Layers reproduces splitByScaleSys.m exactly: a station is in
% layer (s, sys) if its scale list contains s and its system list contains
% sys; a layer keeps every link between two of its stations except those on
% the hard-coded removal lists (copied verbatim from splitByScaleSys.m).
[M0, Own0] = local_rev1Layers(G, LAY);

% --- 2.3 Cross-check the embedded logic against splitByScaleSys.m ---------
info.rev1Split = local_compareWithSplit(G, LAY, M0, Own0);
if info.rev1Split.available
    local_assert(info.rev1Split.identical, "2", ...
        "embedded Rev1 layer logic does not reproduce splitByScaleSys.m");
end

% --- 2.4 Rev1 layer statistics (for info.layers) --------------------------
layBefore = local_layerStats(G, M0, Own0, K);

% --- 2.5 Carry memberships with the nodes and edges ------------------------
% Stored as working variables so that they follow every rmnode, rmedge,
% addnode and addedge below. Converted to Nodes.layers / Edges.layers in F5.
G.Nodes.L_ = M0;                         % N x K logical
G.Edges.L_ = Own0;                       % E x K logical


% =========================================================================
% A. RIDERSHIP
% =========================================================================
% --- A1. NJCL "VRE" values: an offset paste of NJT values ------------------
% rshp_VRE at the 9 stations Point Pleasant .. Monmouth Park equals
% rshp_NJT at the 9 stations Little Silver .. Avenel (the next 9 rows up
% the line). None of the 9 is in the VRE layer.
njclT = ["Point Pleasant_ 764"; "Spring Lake_ 765"; "Belmar_ 766"; "Bradley Beach_ 767"; ...
         "Asbury Park_ 768"; "Allenhurst_ 769"; "Elberon_ 770"; "Long Branch_ 771"; ...
         "Monmouth Park_ 772"];
njclS = ["Little Silver_ 773"; "Red Bank_ 774"; "Middletown_ 775"; "Hazlet_ 776"; ...
         "Aberdeen-Matawan_ 777"; "South Amboy_ 778"; "Perth Amboy_ 779"; "Woodbridge_ 780"; ...
         "Avenel_ 781"];
for r = 1:numel(njclT)
    i = local_node(G, njclT(r));
    j = local_node(G, njclS(r));
    v = G.Nodes.rshp_VRE(i);
    local_assert(~G.Nodes.L_(i, kVRE) && G.Nodes.L_(i, kNJT), "A1", ...
        njclT(r) + " should be an NJT station outside the VRE layer");
    local_assert(~isnan(v) && v == G.Nodes.rshp_NJT(j), "A1", ...
        sprintf("rshp_VRE at %s (%g) is not the rshp_NJT of %s (%g)", njclT(r), v, njclS(r), G.Nodes.rshp_NJT(j)));
    G.Nodes.rshp_VRE(i) = NaN;
    LOG = local_log(LOG, "A1", "ridership", "remove copied value", njclT(r), "rshp_VRE", v, NaN, ...
        "exact copy of rshp_NJT at " + njclS(r) + " (9-row offset paste); not a VRE station");
end
% No other non-VRE station may carry a VRE value.
local_assert(all(isnan(G.Nodes.rshp_VRE(~G.Nodes.L_(:, kVRE)))), "A1", ...
    "rshp_VRE remains at a station outside the VRE layer");

% --- A2. Mystic, CT: LIRR column holds a copy of the Amtrak value ----------
i = local_node(G, "'Mystic, CT'_ 1659");
v = G.Nodes.rshp_LIRR(i);
local_assert(~G.Nodes.L_(i, kLIR) && v == G.Nodes.rshp_Amtrak(i) && v == 28662, "A2", ...
    "Mystic rshp_LIRR should equal its rshp_Amtrak (28,662)");
G.Nodes.rshp_LIRR(i) = NaN;
LOG = local_log(LOG, "A2", "ridership", "remove copied value", "'Mystic, CT'_ 1659", "rshp_LIRR", v, NaN, ...
    "copy of rshp_Amtrak at the same station; Mystic is not an LIRR station");

% --- A3. Ardmore hub: SEPTA Regional value duplicated ----------------------
iH = local_node(G, "Ardmore");
iS = local_node(G, "Ardmore_ 1184");
v  = G.Nodes.rshp_SEPTAReg(iH);
local_assert(v == G.Nodes.rshp_SEPTAReg(iS) && ~G.Nodes.L_(iH, kSR) && G.Nodes.L_(iS, kSR), "A3", ...
    "rshp_SEPTAReg at hub Ardmore should equal that of Ardmore_ 1184");
G.Nodes.rshp_SEPTAReg(iH) = NaN;
LOG = local_log(LOG, "A3", "ridership", "remove duplicated value", "Ardmore", "rshp_SEPTAReg", v, NaN, ...
    "same value is on Ardmore_ 1184 (the SEPTA station; merged into this hub in D2)");

% --- A4. Grand Central hub: LIRR value duplicated --------------------------
iH = local_node(G, "Grand Central Station");
iM = local_node(G, "Grand Central_ 1658");
v  = G.Nodes.rshp_LIRR(iH);
local_assert(v == 17.1e6 && G.Nodes.rshp_LIRR(iM) == 17.1e6 && ~G.Nodes.L_(iH, kLIR) && G.Nodes.L_(iM, kLIR), ...
    "A4", "rshp_LIRR should be 17.1 M at both Grand Central Station and Grand Central_ 1658");
G.Nodes.rshp_LIRR(iH) = NaN;
LOG = local_log(LOG, "A4", "ridership", "remove duplicated value", "Grand Central Station", "rshp_LIRR", v, NaN, ...
    "same value is on Grand Central_ 1658 (GCM, LIRR; merged into this hub in D2)");

% --- A5. Grand Central Madison: apply the halving stated in S5 -------------
% Optional (HalveGCM). See the option's description for the evidence that
% 17.1 M is on the same on/off basis as the other LIRR values.
if opts.HalveGCM
    v = G.Nodes.rshp_LIRR(iM);
    G.Nodes.rshp_LIRR(iM) = v / 2;
    LOG = local_log(LOG, "A5", "ridership", "halve as documented", "Grand Central_ 1658", "rshp_LIRR", v, v/2, ...
        "Supplement S5: 17.1 M alights and egresses in 2023, divided by two (HalveGCM = true)");
end

% --- A6. Metro-North: use the documented series ----------------------------
% rshp (and the old copy Var29) hold the S5 series; the top-level rshp_MNR
% holds a different series (about one third). Var29.rshp_MNR is defined at
% exactly the 114 Metro-North stations.
iM  = find(G.Nodes.L_(:, kMNR));
v29 = G.Nodes.Var29.rshp_MNR;
mnrTop = G.Nodes.rshp_MNR;               % replaced series, kept for the A8 check
local_assert(numel(iM) == 114 && all(~isnan(v29(iM))) && all(isnan(v29(~G.Nodes.L_(:, kMNR)))), "A6", ...
    "Var29.rshp_MNR should be defined at exactly the 114 Metro-North stations");
only = iM(sum(G.Nodes.L_(iM, :), 2) == 1);          % Metro-North-only stations
local_assert(all(abs(G.Nodes.rshp(only) - v29(only)) < 1e-6), "A6", ...
    "rshp at Metro-North-only stations should equal Var29.rshp_MNR");
nChanged = 0;
for i = iM.'
    vOld = G.Nodes.rshp_MNR(i);
    if vOld ~= v29(i)
        G.Nodes.rshp_MNR(i) = v29(i);
        nChanged = nChanged + 1;
        LOG = local_log(LOG, "A6", "ridership", "replace with documented series", string(G.Nodes.Name{i}), ...
            "rshp_MNR", vOld, v29(i), sprintf("series already used in rshp; ratio %.3f", v29(i) / vOld));
    end
end
local_assert(nChanged == 109, "A6", sprintf("expected 109 changed Metro-North values, found %d", nChanged));
% With the restored series, rshp equals the column sum at every Metro-North
% station (Grand Central Station excepted: its rshp still holds the LIRR
% value that A4 removed from its rshp_LIRR; F3 recomputes rshp).
chk = setdiff(iM, local_node(G, "Grand Central Station"));
local_assert(all(abs(G.Nodes.rshp(chk) - sum(G.Nodes{chk, cellstr(LAY.rshpVar)}, 2, 'omitnan')) < 1e-3), "A6", ...
    "rshp should equal the column sum at Metro-North stations once the documented series is restored");

% --- A7. Port Jervis Line: restore the NJT-layer ridership -----------------
pjl = ["Salisbury Mills-Cornwall_ 792"; "Campbell Hall_ 793"; "Middletown_ 794"; "Otisville_ 795"; ...
       "Port Jervis_ 796"; "Sloatsburg_ 797"; "Tuxedo_ 798"; "Harriman_ 799"];
v29 = G.Nodes.Var29.rshp_NJT;
local_assert(sum(~isnan(v29) & isnan(G.Nodes.rshp_NJT)) == 8, "A7", ...
    "expected exactly 8 stations with Var29.rshp_NJT but no rshp_NJT");
for r = 1:numel(pjl)
    i = local_node(G, pjl(r));
    local_assert(G.Nodes.L_(i, kNJT) && isnan(G.Nodes.rshp_NJT(i)) && v29(i) > 0 && abs(v29(i) - G.Nodes.rshp(i)) < 1e-6, ...
        "A7", pjl(r) + ": expected NaN rshp_NJT and Var29.rshp_NJT equal to rshp");
    G.Nodes.rshp_NJT(i) = v29(i);
    LOG = local_log(LOG, "A7", "ridership", "restore value", pjl(r), "rshp_NJT", NaN, v29(i), ...
        "value already in rshp; NaN made the isolated NJT gravity model use 1");
end

% --- A8. CT Rail New Haven - Stamford: re-allocate with the A6 series ------
% S5: CT Rail ridership at the six Metro-North stations west of New Haven
% was allocated in proportion to Metro-North ridership. The stored values
% are exactly proportional (ratio 0.064682) to the replaced top-level
% series, so the same total is re-allocated in proportion to the series
% restored in A6.
ct6 = ["Stamford"; "Bridgeport"; "South Norwalk"; "Stratford"; "Milford"; "West Haven"];
i6  = arrayfun(@(x) local_node(G, x), ct6);
ctOld = G.Nodes.rshp_CTRail(i6);
mnrOld = G.Nodes.Var29.rshp_MNR(i6);                 % documented series (now rshp_MNR)
local_assert(all(G.Nodes.rshp_MNR(i6) == mnrOld), "A8", "A6 must run first");
ratioOld = ctOld ./ mnrTop(i6);
local_assert(max(ratioOld) - min(ratioOld) < 1e-12, "A8", ...
    "CT Rail values at the six stations should be proportional to the replaced Metro-North series");
ctNew = sum(ctOld) * mnrOld / sum(mnrOld);
for r = 1:numel(ct6)
    G.Nodes.rshp_CTRail(i6(r)) = ctNew(r);
    LOG = local_log(LOG, "A8", "ridership", "re-allocate", ct6(r), "rshp_CTRail", ctOld(r), ctNew(r), ...
        sprintf("S5 allocation in proportion to Metro-North ridership, now with the A6 series (total %.2f kept)", sum(ctOld)));
end

% --- A9. "Broadway" hub: LIRR value of another Broadway station ------------
% The hub joins NYC Broadway Junction with LIRR East New York. Its
% rshp_LIRR equals that of Broadway_ 1547, the Port Washington Branch
% station in Flushing about 11 km away (a name match). East New York's own
% value is not in the data, so the copy is removed (NaN).
iH = local_node(G, "Broadway");  iB = local_node(G, "Broadway_ 1547");
v  = G.Nodes.rshp_LIRR(iH);
local_assert(G.Nodes.L_(iH, kLIR) && G.Nodes.L_(iB, kLIR) && v == G.Nodes.rshp_LIRR(iB) && v == 770255 ...
    && local_hav(G, "Broadway", "Broadway_ 1547") > 10, "A9", ...
    "expected the Broadway hub to carry the LIRR value of Broadway_ 1547 (770,255), > 10 km away");
G.Nodes.rshp_LIRR(iH) = NaN;
LOG = local_log(LOG, "A9", "ridership", "remove copied value", "Broadway", "rshp_LIRR", v, NaN, ...
    "value of Broadway_ 1547 (Port Washington Branch, Flushing); East New York value not in the data");

% --- A10. PATH 9th Street: value of Christopher Street ------------------------
% The PATH value at the West 4th/9th St hub equals Christopher Street's
% (4,599.4 per day x 365). The PATH 2019 ridership report gives 4,934 per
% day for 9th Street, and its station sum, 82,219,587, exceeds the PATH
% column of G by exactly 9th Street's share. The value is therefore set to
% 82,219,587 minus the other 12 PATH stations (= 4,933.7 per day x 365).
iH = local_node(G, "West 4th/Washington Sq/9th St");  iC = local_node(G, "Christopher Street_ 1364");
v  = G.Nodes.rshp_PATH(iH);
pathTotal2019 = 82219587;
others = sum(G.Nodes.rshp_PATH, 'omitnan') - v;
local_assert(v == G.Nodes.rshp_PATH(iC) && abs(sum(G.Nodes.rshp_PATH, 'omitnan') - 82097575) < 1e-6 ...
    && sum(~isnan(G.Nodes.rshp_PATH)) == 13, "A10", ...
    "expected 9th St to carry Christopher St's PATH value and the PATH column to sum to 82,097,575");
vNew = pathTotal2019 - others;
local_assert(abs(vNew / 365 - 4934) < 1, "A10", "derived 9th St value should be about 4,934 per day");
G.Nodes.rshp_PATH(iH) = vNew;
LOG = local_log(LOG, "A10", "ridership", "replace copied value", "West 4th/Washington Sq/9th St", "rshp_PATH", v, vNew, ...
    sprintf("copy of Christopher St; PATH 2019 station sum 82,219,587 minus the other 12 stations (%.1f per day; report: 4,934)", vNew / 365));

% --- A11. Penn Station NYC: A/C/E ridership counted twice ---------------------
% MTA 2019 annual ridership: 34 St-Penn Station (1,2,3) 25,967,676 and
% 34 St-Penn Station (A,C,E) 25,631,364. The hub's rshp_NYC is their sum,
% while the A/C/E station is also the separate node 34 St-Penn Station_ 344
% with 25,631,364 (linked to the hub by a walking link). Supplement S5
% (caption of the ridership-distribution figure) states that the hub's
% subway value is the IRT 1/2/3 station only.
iH = local_node(G, "Penn Station NYC");
iA = local_node(G, "34 St-Penn Station_ 344");
irt = 25967676;   ace = 25631364;
v = G.Nodes.rshp_NYC(iH);
local_assert(v == irt + ace && G.Nodes.rshp_NYC(iA) == ace && G.Nodes.L_(iH, kNYC) && G.Nodes.L_(iA, kNYC) ...
    && local_lineHas(G, "34 St-Penn Station_ 344", "A"), "A11", ...
    "expected rshp_NYC = 25,967,676 + 25,631,364 at Penn Station NYC and 25,631,364 at 34 St-Penn Station_ 344 (A/C/E)");
G.Nodes.rshp_NYC(iH) = irt;
LOG = local_log(LOG, "A11", "ridership", "remove duplicated value", "Penn Station NYC", "rshp_NYC", v, irt, ...
    "held the A/C/E value 25,631,364 that 34 St-Penn Station_ 344 also carries; MTA 2019: 1/2/3 station 25,967,676 (S5: IRT station only)");

% --- A12. Check: only the corrected stations differ from the column sum ----
% After A1-A11, rshp equals the sum of the system columns at every station
% that no ridership step touched; F3 recomputes rshp at the others.
touched = unique(string(LOG(cellfun(@(c) c == "ridership", LOG(:, 2)), 4)));
dif = string(G.Nodes.Name(abs(G.Nodes.rshp - sum(G.Nodes{:, cellstr(LAY.rshpVar)}, 2, 'omitnan')) > 1e-3));
extra = setdiff(dif, touched);
local_assert(isempty(extra), "A12", ...
    "rshp differs from the sum of system columns at untouched stations: " + strjoin(extra, "; "));

% --- A13. Remove stale variables -------------------------------------------
% Var29 has served its purpose (A6-A8). pwbc and rwbc are outputs of
% earlier runs (bosWashMain.m recomputes rwbc). Removing them here also
% means the merges in D need not carry them.
G.Nodes = removevars(G.Nodes, {'Var29', 'pwbc', 'rwbc'});
LOG = local_log(LOG, "A13", "attribute", "remove variables", "G.Nodes", "Var29, pwbc, rwbc", "", "", ...
    "stale: Var29 is an old copy of rshp_<sys>; pwbc, rwbc are earlier outputs; no code reads them");


% =========================================================================
% B. LABELS AND LAYER MEMBERSHIPS
% =========================================================================
% --- B1. False SEPTA Regional Rail memberships -------------------------------
falseSR    = ["Princeton Junction"; "Princeton"; "Hamilton"; "Cherry Hill"; "Lindenwold"; "Atco"; "Pennsauken"];
dropPhilly = falseSR(1:6);     % Pennsauken keeps "Philadelphia" for the River LINE
[s, t] = findedge(G);
for r = 1:numel(falseSR)
    i = local_node(G, falseSR(r));
    local_assert(G.Nodes.L_(i, kSR) && G.Nodes.L_(i, kNJT) && isnan(G.Nodes.rshp_SEPTAReg(i)), "B1", ...
        falseSR(r) + ": expected an NJT station in the SEPTA Regional layer without SEPTA ridership");
    % Evidence: every SEPTA Regional link at the station is also an NJT link.
    eAt = find((s == i | t == i) & G.Edges.L_(:, kSR));
    local_assert(all(G.Edges.L_(eAt, kNJT)), "B1", falseSR(r) + ": has a SEPTA Regional link that is not an NJT link");
    G.Nodes.L_(i, kSR) = false;
    LOG = local_log(LOG, "B1", "membership", "remove layer", falseSR(r), "layers", "Commuter|Philadelphia", "", ...
        sprintf("no SEPTA Regional service or ridership; its %d SEPTA Regional link(s) duplicate NJT links", numel(eAt)));
    if ismember(falseSR(r), dropPhilly)
        oldList = local_list(G.Nodes.system{i});
        local_assert(any(oldList == "Philadelphia") && ~G.Nodes.L_(i, kSM), "B1", ...
            falseSR(r) + ": expected label Philadelphia and no SEPTA Metro membership");
        newList = oldList(oldList ~= "Philadelphia");
        G.Nodes.system{i} = cellstr(newList);
        LOG = local_log(LOG, "B1", "label", "remove system label", falseSR(r), "system", ...
            strjoin(oldList, ", "), strjoin(newList, ", "), "label made the station a member of SEPTA Regional Rail");
    end
end

% --- B2. Empty-string scale entries ------------------------------------------
emptyScale = ["Princeton Junction"; "Trenton"; "30th St"; "Ardmore"];
for r = 1:numel(emptyScale)
    i  = local_node(G, emptyScale(r));
    sc = G.Nodes.scale{i};
    local_assert(iscell(sc) && any(cellfun(@(x) strlength(string(x)) == 0, sc)), "B2", ...
        emptyScale(r) + ": expected an empty scale entry");
    oldList = string(sc(:));
    sc = sc(cellfun(@(x) strlength(string(x)) > 0, sc));
    G.Nodes.scale{i} = sc(:);
    LOG = local_log(LOG, "B2", "label", "remove empty scale entry", emptyScale(r), "scale", ...
        strjoin(oldList, ", "), strjoin(string(sc(:)), ", "), "empty string left by createHub (isempty is false for strings)");
end
% No other station may carry an empty label.
for i = 1:numnodes(G)
    local_assert(all(strlength(local_list(G.Nodes.scale{i}, true)) > 0) && ...
                 all(strlength(local_list(G.Nodes.system{i}, true)) > 0), "B2", ...
        "empty label remains at " + string(G.Nodes.Name{i}));
end


% =========================================================================
% C. LINKS
% =========================================================================
% --- C1. Spurious links ------------------------------------------------------
% Columns: end A, end B, intermediate station skipped ("" if none), reason.
% For a skipped station m, the check below confirms that A-m and m-B exist
% and that their measured lengths add up to the length of A-B (within 3%).
rmList = [ ...
  "Backlick Road_ 723",                 "Burke Centre_ 724",                    "Rolling Road_ 726",    "skips Rolling Road (VRE Manassas Line); removed from VRE by splitByScaleSys.m but left in G";
  "Mt Vernon Light Rail Station_ 1503", "Cherry Hill Light Rail Station_ 1518", "",                     "0 km link between stations 4.7 km apart that are not adjacent on the Light RailLink";
  "Park St_ 27",                        "South Station",                        "Downtown Crossing_ 9", "skips Downtown Crossing (Red Line)";
  "Georgia Ave Petworth_ 912",          "West Hyattsville_ 921",                "Fort Totten_ 919",     "skips Fort Totten (Green/Yellow Lines)";
  "North Bethesda_ 948",                "Rockville",                            "Twinbrook_ 947",       "skips Twinbrook (Red Line)";
  "Camden Yards",                       "Penn Station, Baltimore",              "",                     "no MARC service between Camden and Penn Station; the Light RailLink path remains";
  "Union_ 802",                         "Newark Broad Street_ 889",             "",                     "no NJT service (the Raritan Valley Line runs Union - Newark Penn)";
  "World Trade Center Station_ 1368",   "Chambers St_ 476",                     "",                     "no pedestrian connection between PATH WTC and Chambers St (1/2/3)"];
eRm = zeros(size(rmList, 1), 1);
for r = 1:size(rmList, 1)
    a = rmList(r, 1);  b = rmList(r, 2);  m = rmList(r, 3);
    e = local_edge(G, a, b);
    seg = G.Edges.segment_km(e);
    if m ~= ""
        s1 = G.Edges.segment_km(local_edge(G, a, m));
        s2 = G.Edges.segment_km(local_edge(G, m, b));
        local_assert(abs(s1 + s2 - seg) <= 0.03 * seg, "C1", ...
            sprintf("%s -- %s (%.3f km) is not the sum of the links via %s (%.3f km)", a, b, seg, m, s1 + s2));
    end
    if r == 2
        local_assert(seg == 0 && G.Edges.havdist_km(e) > 4, "C1", "Mt Vernon - Cherry Hill: expected 0 km and >4 km apart");
    end
    eRm(r) = e;
    LOG = local_log(LOG, "C1", "edge", "remove link", a + " -- " + b, "", ...
        local_layerText(G.Edges.L_(e, :), LAY) + sprintf("; %.3f km", seg), "", rmList(r, 4));
end
G = rmedge(G, eRm);

% --- C2. York St (F): High St -> Jay St-MetroTech -----------------------------
% The F runs East Broadway - York St - Jay St-MetroTech. G links York St to
% High St (A/C) instead, so Jay St had no F link to Manhattan. The new link
% takes the distance along the NYCT GTFS shape of the F between York St
% (stop F18) and Jay St-MetroTech (A41): 1.009 km (shape F..S54R).
e = local_edge(G, "High St_ 547", "York St_ 677");
local_assert(G.Edges.L_(e, kNYC) && local_lineHas(G, "York St_ 677", "F") && local_lineHas(G, "Jay St-MetroTech_ 560", "F") ...
    && ~local_lineHas(G, "High St_ 547", "F"), "C2", "expected F at York St and Jay St but not at High St");
local_assert(findedge(G, local_node(G, "York St_ 677"), local_node(G, "Jay St-MetroTech_ 560")) == 0, "C2", "York St - Jay St already exists");
LOG = local_log(LOG, "C2", "edge", "remove link", "High St_ 547 -- York St_ 677", "", ...
    sprintf("NYC; %.3f km", G.Edges.segment_km(e)), "", "High St (A/C) and York St (F) are not adjacent on any line");
G = rmedge(G, e);
segYJ = 1.009;                                      % km, NYCT GTFS shape F..S54R, F18 -> A41
L = false(1, K);  L(kNYC) = true;
G = addedge(G, local_edgeRow(G, "York St_ 677", "Jay St-MetroTech_ 560", segYJ, "GTFS", L));
LOG = local_log(LOG, "C2", "edge", "add link", "York St_ 677 -- Jay St-MetroTech_ 560", "segment_km", "", segYJ, ...
    "F adjacency; length along the NYCT GTFS shape F..S54R between stops F18 and A41");

% --- C3. 2/5 branch: 145 St -> 135 St at 149 St-Grand Concourse --------------
% The 2/5 leave the Lenox Ave Line at 142 St Junction, between 135 St and
% 145 St, so they never pass 145 St (served by the 3 only). The new link
% takes the distance along the NYCT GTFS shape of the 2 between 135 St
% (stop 224) and 149 St-Grand Concourse (222): 1.503 km (shape 2..N01R).
e  = local_edge(G, "145 St_ 284", "149 St - Grand Concourse_ 286");
local_assert(G.Edges.L_(e, kNYC) && local_lineHas(G, "135 St_ 276", "2") && local_lineHas(G, "149 St - Grand Concourse_ 286", "2") ...
    && ~local_lineHas(G, "145 St_ 284", "2"), "C3", "expected the 2 at 135 St and 149 St but not at 145 St");
LOG = local_log(LOG, "C3", "edge", "remove link", "145 St_ 284 -- 149 St - Grand Concourse_ 286", "", ...
    sprintf("NYC; %.3f km", G.Edges.segment_km(e)), "", "the 2/5 diverge at 142 St Junction, south of 145 St (served by the 3 only)");
G = rmedge(G, e);
seg135 = 1.503;                                     % km, NYCT GTFS shape 2..N01R, 224 -> 222
L = false(1, K);  L(kNYC) = true;
G = addedge(G, local_edgeRow(G, "135 St_ 276", "149 St - Grand Concourse_ 286", seg135, "GTFS", L));
LOG = local_log(LOG, "C3", "edge", "add link", "135 St_ 276 -- 149 St - Grand Concourse_ 286", "segment_km", "", seg135, ...
    "2/5 adjacency via 142 St Junction; length along the NYCT GTFS shape 2..N01R between stops 224 and 222");

% --- C4. Baltimore: Lexington Market transfer --------------------------------
% The 14 SubwayLink stations formed a separate component of G and of the
% Baltimore layer. The Lexington Market stops of the two lines are 109 m
% apart and form MTA Maryland's transfer point.
a = "Lexington Market Light Rail Station_ 1517";  b = "Lexington Market Metro Station_ 1528";
bins = conncomp(G);
hv = local_hav(G, a, b);
local_assert(findedge(G, local_node(G, a), local_node(G, b)) == 0 && bins(local_node(G, a)) ~= bins(local_node(G, b)) && hv < 0.15 ...
    && G.Nodes.L_(local_node(G, a), kBAL) && G.Nodes.L_(local_node(G, b), kBAL), "C4", ...
    "expected two unlinked Baltimore stops <150 m apart in different components");
L = false(1, K);  L(kBAL) = true;
G = addedge(G, local_edgeRow(G, a, b, hv, "TRANSFER", L));
LOG = local_log(LOG, "C4", "edge", "add link", a + " -- " + b, "segment_km", "", hv, ...
    "SubwayLink - Light RailLink transfer (straight-line length); joins the 14-station SubwayLink component");

% --- C5. 15th St - 30th St back in the SEPTA Metro layer ----------------------
% The MFL runs 30th St - 15th St without intermediate stops; splitByScaleSys.m
% listed this link (twice) among the foreign links of SEPTA Metro.
e = local_edge(G, "15th St", "30th St");
local_assert(~any(G.Edges.L_(e, :)) && G.Nodes.L_(local_node(G, "15th St"), kSM) && G.Nodes.L_(local_node(G, "30th St"), kSM), ...
    "C5", "15th St - 30th St should have no layer and both ends in SEPTA Metro");
G.Edges.L_(e, kSM) = true;
LOG = local_log(LOG, "C5", "edge", "add layer", "15th St -- 30th St", "layers", "", "Urban|Philadelphia", ...
    "Market-Frankford Line segment removed from SEPTA Metro in error by splitByScaleSys.m");

% --- C6. Link layers must be layers of both ends ------------------------------
% After B1 this drops SEPTA Regional from the NJT links at the stations that
% left that layer (e.g. Princeton Junction - Princeton).
[s, t] = findedge(G);
Lnew = G.Edges.L_ & G.Nodes.L_(s, :) & G.Nodes.L_(t, :);
chg = find(any(Lnew ~= G.Edges.L_, 2));
for e = chg.'
    LOG = local_log(LOG, "C6", "edge", "remove layer", string(G.Edges.EndNodes{e,1}) + " -- " + string(G.Edges.EndNodes{e,2}), ...
        "layers", local_layerText(G.Edges.L_(e, :), LAY), local_layerText(Lnew(e, :), LAY), "an end station left the layer (B1)");
end
G.Edges.L_ = Lnew;
local_assert(numel(chg) == 7, "C6", sprintf("expected 7 links to lose SEPTA Regional, found %d", numel(chg)));

% --- C7. Queens: 60 St Tunnel (R) and 63 St Connector (F) ---------------------
% (a) The R runs Lexington Av/59 St - Queens Plaza through the 60 St Tunnel
%     and does not serve Queensboro Plaza (7/N/W). G linked Lexington Av/59
%     St to Queensboro Plaza only and joined Queensboro Plaza to Queens
%     Plaza, two stations with no track and no free transfer between them.
% (b) Queens Plaza - Northern Blvd follows the express tracks past 36 St,
%     Steinway St and 46 St; no train runs between the two without serving
%     those stations (express trains do not stop at Northern Blvd).
% (c) The 63 St Connector (F) joins the Queens Blvd Line west of 36 St, so
%     the F's first station on that line is 36 St (passed on the express
%     tracks; G joins other branches at the junction station in the same
%     way), not Northern Blvd.
% Lengths along NYCT GTFS shapes: Lexington Av/59 St (stop R11) - Queens
% Plaza (G21) 3.195 km (shape R..S71R); 21 St-Queensbridge (B04) - 36 St
% (G20) 1.343 km (shape M..S24R).
qp  = "Queens Plaza_ 627";   qbp = "Queensboro Plaza_ 628";   nb  = "Northern Blvd_ 607";
lex = "Lexington Av_ 575";   q21 = "21 St-Queensbridge_ 318"; s36 = "36 St_ 347";
% Evidence for (a): the R serves Lexington Av/59 St and Queens Plaza only.
local_assert(all(arrayfun(@(x) local_lineHas(G, qp, x), ["E" "M" "R"])) ...
    && ~any(arrayfun(@(x) local_lineHas(G, qbp, x), ["E" "M" "R"])) && local_lineHas(G, lex, "R") ...
    && findedge(G, local_node(G, lex), local_node(G, qp)) == 0, "C7", ...
    "expected the R at Lexington Av_ 575 and Queens Plaza, not at Queensboro Plaza, and no Lexington Av - Queens Plaza link");
% Evidence for (b): the local chain through 36 St, Steinway St and 46 St exists.
chain = [qp, s36, "Steinway St._ 647", "46 St_ 352", nb];
for r = 1:numel(chain) - 1
    local_assert(G.Edges.L_(local_edge(G, chain(r), chain(r + 1)), kNYC), "C7", ...
        "missing local link " + chain(r) + " -- " + chain(r + 1));
end
% Evidence for (c): the F serves 21 St-Queensbridge but not Northern Blvd.
local_assert(local_lineHas(G, q21, "F") && ~local_lineHas(G, nb, "F") ...
    && findedge(G, local_node(G, q21), local_node(G, s36)) == 0, "C7", ...
    "expected the F at 21 St-Queensbridge and not at Northern Blvd, and no 21 St-Queensbridge - 36 St link");
rm7 = [qp,  qbp, "no track and no free transfer between Queens Plaza (E/M/R) and Queensboro Plaza (7/N/W); the R link is added below";
       qp,  nb,  "express-track link past 36 St, Steinway St and 46 St; no train runs it";
       q21, nb,  "63 St Connector placed at the wrong station: it joins the Queens Blvd Line west of 36 St (link to 36 St added below)"];
eRm = zeros(size(rm7, 1), 1);
for r = 1:size(rm7, 1)
    eRm(r) = local_edge(G, rm7(r, 1), rm7(r, 2));
    LOG = local_log(LOG, "C7", "edge", "remove link", rm7(r, 1) + " -- " + rm7(r, 2), "", ...
        local_layerText(G.Edges.L_(eRm(r), :), LAY) + sprintf("; %.3f km", G.Edges.segment_km(eRm(r))), "", rm7(r, 3));
end
G = rmedge(G, eRm);
L = false(1, K);  L(kNYC) = true;
add7 = [lex, qp,  "3.195", "R through the 60 St Tunnel; NYCT GTFS shape R..S71R, stops R11 - G21";
        q21, s36, "1.343", "F through the 63 St Connector (passes 36 St on the express tracks); NYCT GTFS shape M..S24R, stops B04 - G20"];
for r = 1:size(add7, 1)
    G = addedge(G, local_edgeRow(G, add7(r, 1), add7(r, 2), double(add7(r, 3)), "GTFS", L));
    LOG = local_log(LOG, "C7", "edge", "add link", add7(r, 1) + " -- " + add7(r, 2), "segment_km", "", ...
        double(add7(r, 3)), add7(r, 4));
end

% --- C8. Amtrak at Richmond ---------------------------------------------------
% Amtrak timetable of 23 Sep 2019: the three Newport News round trips stop
% at Richmond Staples Mill Road, Richmond Main Street and Williamsburg;
% Norfolk and long-distance trains run Staples Mill Road - Petersburg and do
% not serve Main Street. G linked Williamsburg to Staples Mill Road (past
% Main Street) and Main Street to Petersburg (no train). The new link
% Williamsburg - Main Street takes the distance along the Amtrak GTFS shape
% (76.884 km, shapes 84/90/393); G's own measured links give 89.381 -
% 12.398 = 76.983 km (checked below).
wbg = "'Williamsburg, VA'_ 1712";   rvr = "'Staples Mill Road Station'_ 1727";
rvm = "'Main Street Station'_ 1676"; ptb = "'Petersburg, VA'_ 1717";
eWS = local_edge(G, wbg, rvr);   eSM = local_edge(G, rvr, rvm);
local_assert(all(G.Edges.L_([eWS; eSM; local_edge(G, rvm, ptb); local_edge(G, rvr, ptb)], kAMT)) ...
    && abs(G.Edges.segment_km(eWS) - G.Edges.segment_km(eSM) - 76.884) < 0.5 ...
    && findedge(G, local_node(G, wbg), local_node(G, rvm)) == 0, "C8", ...
    "expected Amtrak links Williamsburg - Staples Mill (via Main Street), Staples Mill - Main Street, Main Street - Petersburg and Staples Mill - Petersburg");
rm8 = [wbg, rvr, "passes Main Street, where every Newport News train stops";
       rvm, ptb, "no Amtrak train runs Main Street - Petersburg (Petersburg trains run via Staples Mill Road)"];
eRm = zeros(size(rm8, 1), 1);
for r = 1:size(rm8, 1)
    eRm(r) = local_edge(G, rm8(r, 1), rm8(r, 2));
    LOG = local_log(LOG, "C8", "edge", "remove link", rm8(r, 1) + " -- " + rm8(r, 2), "", ...
        local_layerText(G.Edges.L_(eRm(r), :), LAY) + sprintf("; %.3f km", G.Edges.segment_km(eRm(r))), "", rm8(r, 3));
end
G = rmedge(G, eRm);
L = false(1, K);  L(kAMT) = true;
G = addedge(G, local_edgeRow(G, wbg, rvm, 76.884, "GTFS", L));
LOG = local_log(LOG, "C8", "edge", "add link", wbg + " -- " + rvm, "segment_km", "", 76.884, ...
    "Newport News trains; Amtrak GTFS shapes 84/90/393, stops WBG - RVM (the measured links via Staples Mill Road give 76.983 km)");

% --- C9. Measured lengths far from the rail distance --------------------------
% Supplement S3 flags for manual review every link whose measured length is
% at least 1.5 times, or less than, the straight-line distance. The 52 links
% of G_old under that rule (ratio >= 1.5 or < 0.97, straight line > 0.2 km,
% 0 km bridges excluded) were compared with distances along the operators'
% GTFS shapes (stops projected onto the shape segments). Links removed or
% rewired by other steps aside, nine differ from the GTFS distance by more
% than 25% and more than 0.15 km and take it; the others agree within 25%
% (most within 10%) or have no GTFS counterpart (event-only Meadowlands
% service, River LINE, trolley street running).
% Columns: end A, end B, Rev1 length (km), GTFS length (km), source.
fixLen = [ ...
  "Van Dorn Street_ 968",             "Alexandria",                  "4.069",  "6.247",  "WMATA GTFS shapes RBLU_57/60/63 (Blue Line), Van Dorn St - King St-Old Town; the Rev1 value is shorter than the 5.97 km straight line";
  "Martin Airport MARC Station_ 680", "Penn Station, Baltimore",     "32.700", "18.701", "MARC GTFS shape 116549 (Penn Line; shape_dist_traveled 18.745 km); Amtrak's measured Penn Station - Aberdeen link minus MARC's two links via Edgewood gives 18.420 km";
  "Dorsey MARC Station_ 699",         "St. Denis MARC Station_ 701", "9.441",  "7.298",  "MARC GTFS shape 116598 (Camden Line; shape_dist_traveled 7.250 km)";
  "Denville_ 813",                    "Mount Tabor_ 814",            "1.443",  "0.929",  "NJT GTFS shape 857 (Morristown Line)";
  "163 St-Amsterdam Av_ 292",         "168 St_ 295",                 "0.772",  "0.527",  "NYCT GTFS shape C..N04R, stops A10 - A09";
  "18 St_ 306",                       "14th St",                     "0.638",  "0.408",  "NYCT GTFS shape 1..S03R, stops 131 - 132";
  "Atlantic Av_ 414",                 "Broadway",                    "0.187",  "0.396",  "NYCT GTFS shape L..S01R, Atlantic Av - Broadway Junction (the Rev1 value ran to the hub's midpoint position)";
  "DeKalb Av_ 497",                   "Jay St-MetroTech_ 560",       "0.877",  "0.443",  "NYCT GTFS shape R..N93R, stops R30 - R29";
  "Pentagon City_ 963",               "Crystal City",                "0.894",  "1.212",  "WMATA GTFS shape RYEL_115 (shape_dist_traveled 1.160 km)"];
for r = 1:size(fixLen, 1)
    e = local_edge(G, fixLen(r, 1), fixLen(r, 2));
    vOld = G.Edges.segment_km(e);   vNew = double(fixLen(r, 4));
    local_assert(abs(vOld - double(fixLen(r, 3))) < 1e-3 && abs(vOld / vNew - 1) > 0.25 && abs(vOld - vNew) > 0.15, "C9", ...
        sprintf("%s -- %s: expected the Rev1 length %s km, more than 25%% and 0.15 km from the GTFS length", ...
        fixLen(r, 1), fixLen(r, 2), fixLen(r, 3)));
    G.Edges.segment_km(e) = vNew;
    G.Edges.measure_status(e) = "GTFS";
    LOG = local_log(LOG, "C9", "edge", "replace length", fixLen(r, 1) + " -- " + fixLen(r, 2), "segment_km", vOld, vNew, fixLen(r, 5));
end


% =========================================================================
% D. MERGES
% =========================================================================
% Each merge replaces its stations by one hub (createHub 'replace'
% semantics): the hub takes the mean coordinates, the union of system and
% scale labels and of layers, each ridership column from the one station
% that has it, and every link of the merged stations to other stations with
% its measured attributes. Links between the merged stations are dropped.
% A hub that already existed keeps its name and index; new hubs get new
% indices after the largest Rev1 index (1876).
% Columns: station 1, station 2, hub name, mode, step, reason.
%   mode "duplicate": the two nodes are copies; equal values are kept once
%   mode "facility" : two systems at one station; no value may be duplicated
mergeList = [ ...
  "Secaucus Junction Lower Level_ 787",    "Secaucus Junction Upper Level_ 804",   "Secaucus Junction",              "duplicate", "D1", "duplicate nodes: same coordinates, same 8 neighbours, same ridership";
  "Paoli_ 1187",                           "'Paoli, PA'_ 1754",                    "Paoli",                          "facility",  "D2", "SEPTA and Amtrak share Paoli station (bridge link, 21 m)";
  "Ardmore_ 1184",                         "Ardmore",                              "Ardmore",                        "facility",  "D2", "SEPTA and Amtrak share Ardmore station (bridge link, 8 m)";
  "Lindenwold_ 1211",                      "Lindenwold",                           "Lindenwold",                     "facility",  "D2", "PATCO and NJT share Lindenwold station (bridge link, 12 m)";
  "Grand Central_ 1658",                   "Grand Central Station",                "Grand Central Station",          "facility",  "D2", "Grand Central Madison (LIRR) lies within Grand Central Terminal (bridge link, 68 m)";
  "Fern Rock Transportation Center_ 1047", "Fern Rock Transportation Center_ 1080","Fern Rock Transportation Center","facility",  "D2", "BSL terminal and Regional Rail station of one transportation center (bridge link, 194 m)";
  "Providence_ 130",                       "'Providence, RI'_ 1683",               "Providence",                     "facility",  "D3", "MBTA and Amtrak share Providence station";
  "Route 128_ 122",                        "'Route 128, MA'_ 1699",                "Route 128",                      "facility",  "D3", "MBTA and Amtrak share Route 128 station";
  "Anderson/Woburn_ 216",                  "'Woburn, MA'_ 1710",                   "Anderson/Woburn",                "facility",  "D3", "MBTA and Amtrak share Anderson/Woburn station";
  "Haverhill_ 231",                        "'Haverhill, MA'_ 1693",                "Haverhill",                      "facility",  "D3", "MBTA and Amtrak share Haverhill station";
  "Framingham_ 189",                       "Framingham, MA'_ 1725",                "Framingham",                     "facility",  "D3", "MBTA and Amtrak share Framingham station";
  "Worcester_ 194",                        "'Worcester, MA'_ 1750",                "Worcester",                      "facility",  "D3", "MBTA and Amtrak share Worcester Union Station";
  "Downingtown_ 1188",                     "'Downingtown, PA'_ 1731",              "Downingtown",                    "facility",  "D3", "SEPTA and Amtrak share Downingtown station";
  "Exton_ 1193",                           "'Exton, PA'_ 1745",                    "Exton",                          "facility",  "D3", "SEPTA and Amtrak share Exton station";
  "Burke Centre_ 724",                     "'Burke Centre, VA'_ 1734",             "Burke Centre",                   "facility",  "D3", "VRE and Amtrak share Burke Centre station"];
nextIndex = max(G_old.Nodes.index) + 1;           % 1877
for r = 1:size(mergeList, 1)
    a = mergeList(r, 1);  b = mergeList(r, 2);  step = mergeList(r, 5);
    ia = local_node(G, a);  ib = local_node(G, b);
    d  = local_hav(G, a, b);
    shared = any(G.Nodes.L_(ia, :) & G.Nodes.L_(ib, :));
    adj = findedge(G, ia, ib) > 0;
    % Preconditions by kind of merge.
    switch step
        case "D1"
            local_assert(d == 0 && isequal(sort(string(G.Nodes.Name(neighbors(G, ia)))), sort(string(G.Nodes.Name(neighbors(G, ib))))) ...
                && G.Nodes.rshp(ia) == G.Nodes.rshp(ib), "D1", a + " and " + b + " should be identical");
        case "D2"
            local_assert(adj && ~shared && d < 0.2, "D2", a + " and " + b + ": expected a bridge link (<200 m) between stations of different systems");
        case "D3"
            local_assert(~adj && ~shared && d < 0.05 && (G.Nodes.L_(ia, kAMT) || G.Nodes.L_(ib, kAMT)), "D3", ...
                a + " and " + b + ": expected unlinked co-located (<50 m) Amtrak and commuter stations");
    end
    hops = distances(G, ia, ib, 'Method', 'unweighted');
    [G, LOG, nextIndex] = local_merge(G, [a; b], mergeList(r, 3), mergeList(r, 4), step, ...
        mergeList(r, 6) + sprintf(" (%.0f m apart, %g links apart before the merge)", 1000 * d, hops), LOG, nextIndex, LAY);
end

% --- D4. Norristown: the hub joined the wrong Regional Rail station -----------
% The hub "Norristown" lies at the midpoint (within 50 m) of the NHSL
% terminal at Norristown Transportation Center and the Regional Rail
% station Norristown - Elm Street, 0.81 km apart, and its Regional Rail link
% runs to Main Street, Elm Street's neighbour. The Regional Rail station of
% the transportation center is the separate node Norristown Transportation
% Center_ 1108, joined to the hub by a 0.17 km link (the only cycle of the
% SEPTA Regional layer), and the hub's rshp_SEPTAReg is a copy of that
% node's value (counted twice in both lenses). Correction:
%   (1) remove the copied rshp_SEPTAReg from the hub;
%   (2) split Elm Street off as a Regional Rail station of its own (its
%       ridership is not in the data), with the hub's link to Main Street;
%       its length is taken along the SEPTA GTFS shape, 0.506 km (the hub
%       link's 0.960 km matches Main Street - transportation center, whose
%       measured length is 0.942 km);
%   (3) merge the remaining NHSL terminal with Norristown Transportation
%       Center_ 1108 (one transportation center).
% Positions (SEPTA GTFS): Elm Street, rail stop 90228; NHSL terminal, Metro
% parent station 31038.
hub = "Norristown";   ntc = "Norristown Transportation Center_ 1108";   mst = "Main Street_ 1107";
elmLL  = [40.12083, -75.345];
nhslLL = [40.113566, -75.344971];
iH = local_node(G, hub);   iT = local_node(G, ntc);
mid = (elmLL + nhslLL) / 2;
local_assert(local_havIdx([G.Nodes.lat(iH); mid(1)], [G.Nodes.lon(iH); mid(2)], 1, 2) < 0.05 ...
    && G.Nodes.L_(iH, kSR) && G.Nodes.L_(iH, kSM) && isequal(find(G.Nodes.L_(iT, :)), kSR) ...
    && G.Nodes.rshp_SEPTAReg(iH) == G.Nodes.rshp_SEPTAReg(iT) && isnan(G.Nodes.rshp_SEPTAMetro(iH)) ...
    && findedge(G, iH, iT) > 0 && findedge(G, iH, local_node(G, mst)) > 0 && findedge(G, iT, local_node(G, mst)) > 0, "D4", ...
    "expected the hub at the NHSL/Elm Street midpoint, linked to Main Street and Norristown TC_ 1108, with that node's SEPTA Regional value");
% (1) Copied ridership.
v = G.Nodes.rshp_SEPTAReg(iH);
G.Nodes.rshp_SEPTAReg(iH) = NaN;
LOG = local_log(LOG, "D4", "ridership", "remove duplicated value", hub, "rshp_SEPTAReg", v, NaN, ...
    "copy of the value on " + ntc + " (merged into this hub in (3))");
% (2) Elm Street as its own station.
[G, LOG, nextIndex] = local_carve(G, LOG, LAY, "D4", hub, kSR, "Norristown Elm Street", mst, elmLL, nhslLL, ...
    false, mst, 0.506, "SEPTA GTFS shape 228004, stops 90227 - 90228", nextIndex);
% (3) NHSL terminal + Regional Rail station of the transportation center.
iT = local_node(G, ntc);
d = local_havIdx([nhslLL(1); G.Nodes.lat(iT)], [nhslLL(2); G.Nodes.lon(iT)], 1, 2);
local_assert(d < 0.2, "D4", "the NHSL terminal and Norristown TC_ 1108 should be less than 200 m apart");
[G, LOG, nextIndex] = local_merge(G, [hub; ntc], hub, "facility", "D4", ...
    sprintf("NHSL terminal and Regional Rail station of Norristown Transportation Center (%.0f m apart)", 1000 * d), ...
    LOG, nextIndex, LAY);

% --- D5. Jamaica: the hub joined the wrong subway station ---------------------
% The hub "Jamaica" lies at the midpoint (within 50 m) of LIRR Jamaica and
% the subway terminal Jamaica Center-Parsons/Archer (E/J/Z), 0.69 km apart,
% and carries Jamaica Center's NYC ridership. Its only subway link runs to
% Sutphin Blvd-Archer Av-JFK Airport (E/J/Z), the station connected to the
% LIRR station through the AirTrain terminal, 0.1 km from it, which is a
% separate node. Correction:
%   (1) split Jamaica Center off as a station of its own, with its rshp_NYC
%       and the link to Sutphin Blvd; its length is taken along the NYCT
%       GTFS shape, 0.607 km (the hub link's 0.272 km ran from the hub's
%       midpoint position);
%   (2) merge LIRR Jamaica with Sutphin Blvd-Archer Av-JFK Airport_ 650;
%   (3) the hub now sits at LIRR Jamaica, 0.33 km west of the old midpoint
%       from which its five LIRR links were measured (Hollis became shorter
%       than the straight line); they take the distances along LIRR GTFS
%       shapes from Jamaica (stop 102).
% Positions (GTFS): Jamaica Center, NYCT stop G05; LIRR Jamaica, stop 102.
hub = "Jamaica";   sut = "Sutphin Blvd-Archer Av-JFK Airport_ 650";
jcLL   = [40.702147, -73.801109];
lirrLL = [40.69960817, -73.80852987];
iH = local_node(G, hub);   iS = local_node(G, sut);
mid = (jcLL + lirrLL) / 2;
[s, t] = findedge(G);
eSubHub = find((s == iH | t == iH) & G.Edges.L_(:, kNYC));
local_assert(local_havIdx([G.Nodes.lat(iH); mid(1)], [G.Nodes.lon(iH); mid(2)], 1, 2) < 0.05 ...
    && G.Nodes.L_(iH, kLIR) && G.Nodes.L_(iH, kNYC) && isequal(find(G.Nodes.L_(iS, :)), kNYC) ...
    && isscalar(eSubHub) && eSubHub == findedge(G, iH, iS) ...
    && ~isnan(G.Nodes.rshp_NYC(iH)) && ~isnan(G.Nodes.rshp_NYC(iS)), "D5", ...
    "expected the hub at the LIRR/Jamaica Center midpoint with one subway link, to Sutphin Blvd-Archer Av, and NYC values at both");
% (1) Jamaica Center as its own station.
[G, LOG, nextIndex] = local_carve(G, LOG, LAY, "D5", hub, kNYC, "Jamaica Center-Parsons/Archer", sut, jcLL, lirrLL, ...
    true, sut, 0.607, "NYCT GTFS shape E..S69R, stops G05 - G06", nextIndex);
% (2) LIRR Jamaica + Sutphin Blvd-Archer Av-JFK Airport.
iS = local_node(G, sut);
d = local_havIdx([lirrLL(1); G.Nodes.lat(iS)], [lirrLL(2); G.Nodes.lon(iS)], 1, 2);
local_assert(d < 0.15, "D5", "LIRR Jamaica and Sutphin Blvd-Archer Av should be less than 150 m apart");
[G, LOG] = local_merge(G, [hub; sut], hub, "facility", "D5", ...
    sprintf("LIRR Jamaica and Sutphin Blvd-Archer Av-JFK Airport, connected through the AirTrain terminal (%.0f m apart)", 1000 * d), ...
    LOG, nextIndex, LAY);                % keeps the hub's index; no new index used
% (3) LIRR link lengths from the hub's new position.
% Columns: neighbour, Rev1 length (km), GTFS length (km), LIRR shape and stops.
lirrLen = [ ...
  "Kew Gardens_ 1539",  "2.786", "2.443", "LIRR GTFS shape DF671E6CW, stops 102 - 107";
  "Hollis_ 1556",       "3.380", "3.714", "LIRR GTFS shape 91BE652D, stops 102 - 89";
  "St. Albans_ 1606",   "4.937", "4.573", "LIRR GTFS shape EBC24828, stops 102 - 184";
  "Locust Manor_ 1607", "5.219", "4.845", "LIRR GTFS shape D895985A, stops 102 - 119";
  "Broadway",           "8.904", "8.403", "LIRR GTFS shape 76789C63, stops 102 - 50 (East New York)"];
for r = 1:size(lirrLen, 1)
    e = local_edge(G, hub, lirrLen(r, 1));
    vOld = G.Edges.segment_km(e);   vNew = double(lirrLen(r, 3));
    local_assert(abs(vOld - double(lirrLen(r, 2))) < 1e-3 && isequal(find(G.Edges.L_(e, :)), kLIR), "D5", ...
        "expected the LIRR link Jamaica -- " + lirrLen(r, 1) + " of " + lirrLen(r, 2) + " km");
    G.Edges.segment_km(e) = vNew;
    G.Edges.measure_status(e) = "GTFS";
    LOG = local_log(LOG, "D5", "edge", "replace length", hub + " -- " + lirrLen(r, 1), "segment_km", vOld, vNew, ...
        "measured from the hub's old midpoint position; length from LIRR Jamaica along " + lirrLen(r, 4));
end


% =========================================================================
% E. STATIONS
% =========================================================================
% --- E1. Isolated Auto Train station ------------------------------------------
a = "'Auto Train Station'_ 1706";
i = local_node(G, a);
local_assert(degree(G, i) == 0 && isequal(find(G.Nodes.L_(i, :)), kAMT), "E1", "Auto Train: expected an isolated Amtrak station");
LOG = local_log(LOG, "E1", "node", "remove station", a, "rshp", G.Nodes.rshp(i), "", ...
    "no in-region link (Lorton - Sanford, FL); its trips cannot be assigned and formed the 2.36e5 gravity-model demand residual");
G = rmnode(G, i);

% --- E2. Non-passenger facilities inside Metro-North lines --------------------
% Highbridge Yard (Hudson Line) is Metro-North's Highbridge maintenance
% facility, with an employees-only platform; Springdale MW Facility (New
% Canaan Branch) is a maintenance-of-way site between Glenbrook and
% Springdale, not a station. Both carry the placeholder ridership 1. Each
% is spliced out: its two links are replaced by one link between its
% neighbours, with the summed measured length (both paths follow the same
% track through the facility).
for x = ["Highbridge Yard_ 1376", "Springdale MW Facility_ 1454"]     % (a row: for iterates over columns)
    [G, LOG] = local_splice(G, x, LOG, LAY, "E2", ...
        "not a passenger station (employees-only maintenance facility); placeholder ridership");
end


% =========================================================================
% F. DERIVED ATTRIBUTES
% =========================================================================
N = numnodes(G);
[s, t] = findedge(G);

% --- F1. system/scale lists must match the layer lists ------------------------
% The lists are display labels; the layers are authoritative. Check that,
% at every station, the systems and scales of its layers are exactly its
% labels (the labels of Pennsauken and Lindenwold also allow
% Commuter|Philadelphia by cross-product, which is why layers are stored
% explicitly).
for i = 1:N
    sysL = unique(LAY.system(G.Nodes.L_(i, :)));
    scL  = unique(LAY.scale(G.Nodes.L_(i, :)));
    local_assert(~isempty(sysL), "F1", "station without a layer: " + string(G.Nodes.Name{i}));
    local_assert(isequal(sysL, unique(local_list(G.Nodes.system{i}))) && isequal(scL, unique(local_list(G.Nodes.scale{i}))), "F1", ...
        "labels do not match layers at " + string(G.Nodes.Name{i}));
end

% --- F2. Bridge flags ---------------------------------------------------------
% A bridge is a pedestrian link between distinct stations, either with no
% layer (different systems), or, as Rev1 built it, the link
% 34 St-Penn Station (A/C/E) -- Penn Station NYC inside the NYC layer.
% bridge_sys(i) lists the systems reached across i's bridges that i itself
% does not serve (as layers).
isBridge = ~any(G.Edges.L_, 2);
isBridge(local_edge(G, "34 St-Penn Station_ 344", "Penn Station NYC")) = true;
bsys = repmat({strings(0, 1)}, N, 1);
for e = find(isBridge).'
    bsys{s(e)} = [bsys{s(e)}; LAY.system(G.Nodes.L_(t(e), :) & ~G.Nodes.L_(s(e), :))];
    bsys{t(e)} = [bsys{t(e)}; LAY.system(G.Nodes.L_(s(e), :) & ~G.Nodes.L_(t(e), :))];
end
for i = 1:N
    newSet = unique(bsys{i});
    oldSet = unique(local_list(G.Nodes.bridge_sys{i}));
    newFlag = double(~isempty(newSet));
    if newFlag ~= G.Nodes.bridge(i) || ~isequal(newSet, oldSet)
        LOG = local_log(LOG, "F2", "attribute", "update bridge flag", string(G.Nodes.Name{i}), "bridge, bridge_sys", ...
            sprintf("%d; %s", G.Nodes.bridge(i), strjoin(oldSet, ", ")), sprintf("%d; %s", newFlag, strjoin(newSet, ", ")), ...
            "recomputed from the remaining bridge links");
        G.Nodes.bridge(i) = newFlag;
        if newFlag
            G.Nodes.bridge_sys{i} = char(strjoin(newSet, ", "));
        else
            G.Nodes.bridge_sys{i} = '';
        end
    end
end

% --- F3. Station ridership = sum of the system columns ------------------------
newR = sum(G.Nodes{:, cellstr(LAY.rshpVar)}, 2, 'omitnan');
chg = find(abs(newR - G.Nodes.rshp) > 1e-6);
for i = chg.'
    LOG = local_log(LOG, "F3", "ridership", "recompute station total", string(G.Nodes.Name{i}), "rshp", ...
        G.Nodes.rshp(i), newR(i), "sum of rshp_<sys> after the corrections above");
end
G.Nodes.rshp = newR;

% --- F4. Straight-line lengths and Rev1 edge weights --------------------------
% Hub coordinates changed in D, so recompute havdist_km for every link
% (Haversine, R = 6371.0088 km, as in addEdgeDistances.m). segment_km stays
% as measured. Weight is stored as in the Rev1 file; loadNetwork.m
% recomputes it the same way for net.G.
hvAll = local_havIdx(G.Nodes.lat, G.Nodes.lon, s, t);
nH = sum(abs(hvAll - G.Edges.havdist_km) > 1e-9 | isnan(G.Edges.havdist_km));
G.Edges.havdist_km = hvAll;
wNew = rescale(G.Edges.segment_km, 1, 2);
nW = sum(abs(wNew - G.Edges.Weight) > 1e-12 | isnan(G.Edges.Weight));
G.Edges.Weight = wNew;
LOG = local_log(LOG, "F4", "attribute", "recompute", "G.Edges", "havdist_km, Weight", "", ...
    sprintf("%d havdist_km and %d Weight values changed", nH, nW), "hub coordinates changed (D); Weight = rescale(segment_km, 1, 2)");

% --- F5. Explicit layer lists; drop working variables -------------------------
G.Nodes.layers = arrayfun(@(i) LAY.key(G.Nodes.L_(i, :)), (1:N).', 'UniformOutput', false);
G.Edges.layers = arrayfun(@(e) LAY.key(G.Edges.L_(e, :)), (1:numedges(G)).', 'UniformOutput', false);
Mn = G.Nodes.L_;   Me = G.Edges.L_;      % kept for the checks below
% A graph does not allow removing an edge variable in place, so rebuild it
% from its node and edge tables without the working variables; the
% station and link order is unchanged (checked).
Et = G.Edges;   Et.L_ = [];
Nt = G.Nodes;   Nt.L_ = [];
G  = graph(Et, Nt);
local_assert(isequal(G.Edges.EndNodes, Et.EndNodes) && isequal(G.Nodes.Name, Nt.Name), "F5", ...
    "rebuilding the graph changed the station or link order");
clear Et Nt
LOG = local_log(LOG, "F5", "attribute", "add variables", "G.Nodes, G.Edges", "layers", "", "", ...
    "explicit layer lists; read by splitByLayers.m");


% =========================================================================
% 3. CHECKS ON G_new
% =========================================================================
% Logical checks; all must hold (error "[checks] failed: ..." otherwise).
[s, t] = findedge(G);
C = struct();
C.simpleGraph        = ~ismultigraph(G) && all(s ~= t);
[~, binSize]         = conncomp(G);
C.connected          = isscalar(binSize);
C.uniqueNames        = numel(unique(G.Nodes.Name)) == N;
C.uniqueIndex        = numel(unique(G.Nodes.index)) == N;
C.everyStationLayer  = all(any(Mn, 2));
C.linkLayersAtEnds   = ~any(Me & ~(Mn(s, :) & Mn(t, :)), 'all');
C.bridgesCrossSystem = ~any(any(Mn(s(~any(Me, 2)), :) & Mn(t(~any(Me, 2)), :), 2));
R = G.Nodes{:, cellstr(LAY.rshpVar)};
C.rshpIsColumnSum    = isequal(G.Nodes.rshp, sum(R, 2, 'omitnan'));
C.noRidershipOutside = ~any(~isnan(R) & R ~= 0 & ~Mn, 'all');
C.noNegativeRidership= all(G.Nodes.rshp >= 0) && ~any(R < 0, 'all');
% No two stations of different systems within 50 m remain unmerged.
D50 = local_closePairs(G.Nodes.lat, G.Nodes.lon, 0.05);
C.noColocatedPairs   = ~any(arrayfun(@(q) ~any(Mn(D50(q, 1), :) & Mn(D50(q, 2), :)), 1:size(D50, 1)));
C.expectedCounts     = N == 1641 && numedges(G) == 1797;
C.weightRev1Rule     = isequal(G.Edges.Weight, rescale(G.Edges.segment_km, 1, 2));
layAfter = local_layerStats(G, Mn, Me, K);
C.expectedLayerSizes = isequal(layAfter.nodes.', [22 125 42 140 112 166 155 19 99 47 126 423 13 172 97]);
C.layersConnectedAsExpected = isequal(layAfter.components.', [1 1 1 2 1 2 1 1 2 1 1 1 1 1 1]);
info.checks = C;
fn = fieldnames(C);
bad = fn(~cellfun(@(f) C.(f), fn));
local_assert(isempty(bad), "checks", "failed: " + strjoin(string(bad), ", "));


% =========================================================================
% 4. OUTPUTS
% =========================================================================
G_new = G;
changeLog = cell2table(LOG, 'VariableNames', ...
    {'step', 'category', 'action', 'target', 'variable', 'oldValue', 'newValue', 'note'});
changeLog = convertvars(changeLog, 1:8, 'string');

info.file   = oldFile;
info.layers = [LAY, table(layBefore.nodes, layAfter.nodes, layBefore.edges, layAfter.edges, ...
    layBefore.components, layAfter.components, 'VariableNames', ...
    {'stationsRev1', 'stations', 'linksRev1', 'links', 'componentsRev1', 'components'})];
info.counts = struct( ...
    'stationsRev1', numnodes(G_old), 'stations', N, ...
    'linksRev1', numedges(G_old), 'links', numedges(G), ...
    'interchangesRev1', sum(sum(M0, 2) >= 2), 'interchanges', sum(sum(Mn, 2) >= 2), ...
    'threeScaleRev1', sum(any(M0(:, 1:8), 2) & M0(:, kAMT) & any(M0(:, 10:15), 2)), ...
    'threeScale', sum(any(Mn(:, 1:8), 2) & Mn(:, kAMT) & any(Mn(:, 10:15), 2)), ...
    'bridgeLinks', sum(~any(Me, 2)), 'changes', height(changeLog));
info.reportOnly = local_reportOnly();
% (station, layer) memberships whose layer ridership is NaN or 0.
[ii, kk] = find(Mn);
Rk = R(sub2ind(size(R), ii, kk));
miss = isnan(Rk) | Rk == 0;
info.missingRidership = sortrows(table(string(G.Nodes.Name(ii(miss))), LAY.code(kk(miss)), Rk(miss), ...
    'VariableNames', {'station', 'layer', 'value'}), {'layer', 'station'});
info.componentSizes = binSize;

% --- Optional save ------------------------------------------------------------
if strlength(saveTo) > 0
    pOld = local_fullpath(oldFile);   pNew = local_fullpath(saveTo);
    if strcmpi(pOld, pNew)
        error("fixBosWashGraph:saveOverInput", "SaveTo must differ from the input file.");
    end
    if isfile(saveTo) && ~opts.Overwrite
        error("fixBosWashGraph:exists", "%s exists; pass Overwrite=true to replace it.", saveTo);
    end
    G = G_new;           % saved under the name G, as in the Rev1 file
    save(saveTo, "G", "changeLog", "info");
end

% --- Summary ------------------------------------------------------------------
if opts.Verbose
    c = info.counts;
    fprintf("fixBosWashGraph_24Oct2026: %d -> %d stations, %d -> %d links, %d -> %d interchanges, %d changes logged\n", ...
        c.stationsRev1, c.stations, c.linksRev1, c.links, c.interchangesRev1, c.interchanges, c.changes);
    [g, ~, j] = unique(changeLog.step, 'stable');
    fprintf("  changes by step: %s\n", strjoin(g + "=" + string(accumarray(j, 1)), ", "));
    fprintf("  checks: %d of %d passed; G_new connected: %d; bridge links: %d\n", ...
        sum(cellfun(@(f) C.(f), fn)), numel(fn), C.connected, c.bridgeLinks);
    if strlength(saveTo) > 0, fprintf("  saved G, changeLog, info to %s\n", saveTo); end
end
end


% =========================================================================
% LOCAL FUNCTIONS
% =========================================================================

function local_assert(cond, step, msg)
%LOCAL_ASSERT  Stop with a step-tagged error if an expectation fails.
%   LOCAL_ASSERT(cond, step, msg) throws fixBosWashGraph:check with the
%   message "[step] msg" when the logical scalar cond is false.
if ~cond
    error("fixBosWashGraph:check", "[%s] %s", step, msg);
end
end

function i = local_node(G, name)
%LOCAL_NODE  Index of the station called name (error if absent).
%   i = LOCAL_NODE(G, name) is the node index of the station name (text);
%   fixBosWashGraph:node if G has no such station.
i = findnode(G, char(name));
if i == 0
    error("fixBosWashGraph:node", "station not found: %s", name);
end
end

function e = local_edge(G, a, b)
%LOCAL_EDGE  Index of the link between stations a and b (error if absent).
%   e = LOCAL_EDGE(G, a, b) is the edge index of the link a -- b;
%   fixBosWashGraph:edge if there is none.
e = findedge(G, local_node(G, a), local_node(G, b));
if e == 0
    error("fixBosWashGraph:edge", "link not found: %s -- %s", a, b);
end
end

function L = local_log(L, step, category, action, target, variable, oldValue, newValue, note)
%LOCAL_LOG  Append one row to the change log (values stored as text).
%   L = LOCAL_LOG(L, step, category, action, target, variable, oldValue,
%   newValue, note) returns the k-by-8 cell L with one more row: the
%   text arguments as strings and oldValue, newValue as LOCAL_TXT text.
L(end + 1, :) = {string(step), string(category), string(action), string(target), string(variable), ...
                 local_txt(oldValue), local_txt(newValue), string(note)};
end

function s = local_txt(x)
%LOCAL_TXT  Text form of a logged value (numbers with 10 significant digits).
%   s = LOCAL_TXT(x): "NaN" or sprintf('%.10g') for a numeric scalar; the
%   elements of text or a cell joined with ", "; string(x) otherwise.
if isnumeric(x) && isscalar(x)
    if isnan(x), s = "NaN"; else, s = string(sprintf('%.10g', x)); end
elseif isstring(x) || ischar(x)
    s = strjoin(string(x), ", ");
elseif iscell(x)
    s = strjoin(string(x), ", ");
else
    s = string(x);
end
end

function v = local_list(x, keepEmpty)
%LOCAL_LIST  Label entry (char, cellstr, string or []) as a string column.
%   v = LOCAL_LIST(x, keepEmpty) drops empty strings unless keepEmpty is
%   true (default false). A char with commas (bridge_sys is a comma-joined
%   char) is split at the commas, without its empty parts in either case.
if nargin < 2, keepEmpty = false; end
if isempty(x) && ~iscell(x)
    v = strings(0, 1);
elseif iscell(x)
    v = strings(numel(x), 1);
    for q = 1:numel(x), v(q) = string(x{q}); end
else
    v = string(x);  v = v(:);
end
if ~keepEmpty
    v = v(strlength(v) > 0);
end
if ischar(x) && contains(x, ",")            % bridge_sys is a comma-joined char
    v = strtrim(split(string(x), ","));
    v = v(strlength(v) > 0);
end
end

function tf = local_lineHas(G, name, service)
%LOCAL_LINEHAS  True if the station's 'line' attribute lists the service.
%   tf = LOCAL_LINEHAS(G, name, service): service (e.g. "F" or "2") is
%   one of the alphanumeric tokens of G.Nodes.line at station name.
ln = string(G.Nodes.line{local_node(G, name)});
tok = regexp(ln, '[A-Za-z0-9]+', 'match');
tf = any(tok == service);
end

function d = local_hav(G, a, b)
%LOCAL_HAV  Straight-line (Haversine) distance in km between two stations.
%   d = LOCAL_HAV(G, a, b) for the stations named a and b.
i = local_node(G, a);  j = local_node(G, b);
d = local_havIdx(G.Nodes.lat, G.Nodes.lon, i, j);
end

function d = local_havIdx(lat, lon, i, j)
%LOCAL_HAVIDX  Haversine distance (km) between node index vectors i and j,
%   with the Earth radius of addEdgeDistances.m.
%   d = LOCAL_HAVIDX(lat, lon, i, j) is the column of distances between
%   the nodes i(q) and j(q), from the coordinate vectors lat and lon
%   (degrees).
R = 6371.0088;
p1 = deg2rad(lat(i));  p2 = deg2rad(lat(j));
dp = p2 - p1;  dl = deg2rad(lon(j)) - deg2rad(lon(i));
a = sin(dp / 2).^2 + cos(p1) .* cos(p2) .* sin(dl / 2).^2;
d = R * 2 * atan2(sqrt(a), sqrt(1 - a));
d = d(:);
end

function P = local_closePairs(lat, lon, km)
%LOCAL_CLOSEPAIRS  Station index pairs [i j] (i < j) closer than km.
%   P = LOCAL_CLOSEPAIRS(lat, lon, km) is an m-by-2 matrix of node
%   indices, in order of i, then j.
n = numel(lat);
P = zeros(0, 2);
for i = 1:n - 1
    j = (i + 1:n).';
    d = local_havIdx(lat, lon, repmat(i, numel(j), 1), j);
    P = [P; [repmat(i, sum(d < km), 1), j(d < km)]]; %#ok<AGROW>
end
end

function row = local_edgeRow(G, a, b, seg, status, L)
%LOCAL_EDGEROW  One-row edge table for addedge, with G's edge variables.
%   Uses an existing row as a type template; Weight is set in F4.
%   row = LOCAL_EDGEROW(G, a, b, seg, status, L) is the link a -- b with
%   segment_km seg, measure_status status, layer row L (1-by-K logical),
%   matchTF 0, Weight NaN and havdist_km from the station positions.
row = G.Edges(1, :);
row.EndNodes       = {char(a), char(b)};
row.Weight         = NaN;
row.matchTF        = 0;
row.segment_km     = seg;
row.measure_status = string(status);
row.havdist_km     = local_hav(G, a, b);
row.L_             = L;
end

function txt = local_layerText(Lrow, LAY)
%LOCAL_LAYERTEXT  Layer codes of a logical layer row, e.g. "NJT, SEPTAReg".
%   txt = LOCAL_LAYERTEXT(Lrow, LAY); "no layer" for a row of false.
if any(Lrow)
    txt = strjoin(LAY.code(Lrow), ", ");
else
    txt = "no layer";
end
end

function S = local_layerStats(G, Mn, Me, K)
%LOCAL_LAYERSTATS  Stations, links and connected components of each layer.
%   S = LOCAL_LAYERSTATS(G, Mn, Me, K) from the N-by-K station memberships
%   Mn and E-by-K link layers Me: S.nodes, S.edges and S.components, each
%   K-by-1.
[s, t] = findedge(G);
S.nodes = zeros(K, 1);  S.edges = zeros(K, 1);  S.components = zeros(K, 1);
for k = 1:K
    S.nodes(k) = sum(Mn(:, k));
    S.edges(k) = sum(Me(:, k));
    idx = find(Mn(:, k));
    [~, loc_s] = ismember(s(Me(:, k)), idx);
    [~, loc_t] = ismember(t(Me(:, k)), idx);
    H = graph(loc_s, loc_t, ones(numel(loc_s), 1), numel(idx));
    [~, sz] = conncomp(H);
    S.components(k) = numel(sz);
end
end

function [M, Own] = local_rev1Layers(G, LAY)
%LOCAL_REV1LAYERS  Rev1 layer memberships and link ownership.
%   Reproduces splitByScaleSys.m (Jul 2026 version): station i is in layer
%   (scale s, system y) if its lower-case scale list contains s and its
%   system list contains y; a layer owns every link between two of its
%   stations except those on that file's hard-coded removal lists, which
%   are copied here verbatim (same order as LAY).
%   [M, Own] = LOCAL_REV1LAYERS(G, LAY): M, N-by-K memberships; Own,
%   E-by-K link ownership. A removal-list link missing from G is the
%   error fixBosWashGraph:rev1.
n = numnodes(G);  K = height(LAY);
sc = cell(n, 1);  sy = cell(n, 1);
for i = 1:n
    sc{i} = lower(local_list(G.Nodes.scale{i}, true));
    sy{i} = lower(local_list(G.Nodes.system{i}, true));
end
M = false(n, K);
for k = 1:K
    M(:, k) = cellfun(@(a, b) any(a == lower(LAY.scale(k))) && any(b == lower(LAY.system(k))), sc, sy);
end
rm = cell(K, 1);
rm{1}  = ["Bridgeport", "New Haven"; "Old Saybrook", "New Haven"; "Bridgeport", "Stamford"];
rm{3}  = ["Martinsburg", "Harpers Ferry"; "Harpers Ferry", "Rockville"; "Union Station, Washington, DC", "Rockville"; ...
          "Penn Station, Baltimore", "BWI Airport"; "BWI Airport", "New Carrollton"; "Penn Station, Baltimore", "Aberdeen"];
rm{5}  = ["Croton-Harmon", "Poughkeepsie"; "Croton-Harmon", "Yonkers"; "New Rochelle", "Stamford"; "Stamford", "South Norwalk"; ...
          "Stamford", "Bridgeport"; "South Norwalk", "Bridgeport"; "Bridgeport", "New Haven"];
rm{6}  = ["Trenton", "Princeton Junction"; "Princeton Junction", "New Brunswick"; "New Brunswick", "Metropark"; ...
          "Metropark", "Liberty International"; "Penn Station Newark", "Penn Station NYC"];
rm{7}  = ["Trenton", "Cornwells Heights"; "Cornwells Heights", "North Philadelphia"; "Trenton", "Princeton Junction"; ...
          "30th St", "Wilmington"; "Wilmington", "Newark, DE"];
rm{8}  = ["Quantico", "Woodbridge"; "Quantico", "Fredericksburg"; "Woodbridge", "Alexandria"; ...
          "Backlick Road_ 723", "Burke Centre_ 724"; "Alexandria", "Union Station, Washington, DC"];
rm{10} = ["Cherry Hill Light Rail Station_ 1518", "Mt Vernon Light Rail Station_ 1503"; "Camden Yards", "Penn Station, Baltimore"];
rm{11} = ["Braintree", "Quincy Center"; "Quincy Center", "JFK UMass"; "JFK UMass", "South Station"; "South Station", "Back Bay"; ...
          "Back Bay", "Ruggles"; "Forest Hills", "Ruggles"; "North Station", "Porter Square"; "North Station", "Malden Center"];
rm{12} = ["Penn Station NYC", "Woodside"; "Grand Central Station", "125th St"; "Atlantic Ave/Barclays Center", "Nostrand Ave"; ...
          "Nostrand Ave", "Broadway"; "Broadway", "Jamaica"; "Forest Hills, NY", "Woodside"; "Woodside", "Hunters Point"];
rm{13} = ["Penn Station Newark", "Hoboken"];
rm{14} = ["30th St", "Pennsauken"; "15th St", "30th St"; "30th St", "15th St"];
rm{15} = ["Alexandria", "Franconia/Springfield"; "Alexandria", "Crystal City"; "Crystal City", "L'Enfants Plaza"; ...
          "Union Station, Washington, DC", "Alexandria"; "Union Station, Washington, DC", "L'Enfants Plaza"; ...
          "Union Station, Washington, DC", "New Carrollton"; "Silver Springs", "Union Station, Washington, DC"; ...
          "Union Station, Washington, DC", "Rockville"];
[s, t] = findedge(G);
Own = M(s, :) & M(t, :);
for k = 1:K
    for r = 1:size(rm{k}, 1)
        e = findedge(G, char(rm{k}(r, 1)), char(rm{k}(r, 2)));
        if e == 0
            error("fixBosWashGraph:rev1", "Rev1 removal-list link not found: %s -- %s", rm{k}(r, 1), rm{k}(r, 2));
        end
        Own(e, k) = false;
    end
end
end

function R = local_compareWithSplit(G, LAY, M, Own)
%LOCAL_COMPAREWITHSPLIT  Compare the embedded Rev1 logic with splitByScaleSys.m.
%   R = LOCAL_COMPAREWITHSPLIT(G, LAY, M, Own) has the fields available
%   (splitByScaleSys.m on the path), identical (same stations and links in
%   all 15 layers as M and Own) and detail (text).
R = struct('available', false, 'identical', false, 'detail', "");
if exist('splitByScaleSys', 'file') ~= 2
    R.detail = "splitByScaleSys.m not on the path; comparison skipped";
    return
end
R.available = true;
Sx = splitByScaleSys(G, struct());
ok = numel(Sx) == height(LAY);
for k = 1:min(numel(Sx), height(LAY))
    nodesOk = isequal(sort(string(Sx{k}.Nodes.Name)), sort(string(G.Nodes.Name(M(:, k)))));
    en = Sx{k}.Edges.EndNodes;
    eS = sort(findedge(G, en(:, 1), en(:, 2)));
    edgesOk = isequal(eS(:), find(Own(:, k)));
    ok = ok && nodesOk && edgesOk;
end
R.identical = ok;
R.detail = "node and link sets of all 15 layers compared with splitByScaleSys(G, struct())";
end

function [G, L, nextIndex] = local_merge(G, names, hubName, mode, step, note, L, nextIndex, LAY)
%LOCAL_MERGE  Replace stations names(1..m) by one hub (createHub 'replace').
%   Node attributes: mean lat/lon; union of system and scale labels (sorted,
%   as createHub's unique); union of layers; each rshp_<sys> taken from the
%   one station that has it (mode "duplicate": equal copies kept once);
%   hub conventions of the Rev1 file for el_plt, el_trk, line, bridge,
%   bridge_sys (bridge flags are recomputed in F2, rshp in F3).
%   Links: every link to a station outside the group is re-attached to the
%   hub with its measured attributes and layers; links within the group are
%   dropped; parallel links to one neighbour (mode "duplicate") must have the
%   same measured attributes and are kept once with the union of layers.
%   [G, L, nextIndex] = LOCAL_MERGE(G, names, hubName, mode, step, note, L,
%   nextIndex, LAY): names, column of the stations; hubName, the hub; mode,
%   "duplicate" or "facility"; step and note, for the log L. A new hub
%   takes the index nextIndex, which then increases by one; a hub that
%   keeps a Rev1 hub's name keeps its index.
idx  = arrayfun(@(x) local_node(G, x), names);
nm   = string(G.Nodes.Name);
if any(nm == hubName) && ~any(names == hubName)
    error("fixBosWashGraph:merge", "hub name %s already exists", hubName);
end
rows = G.Nodes(idx, :);

% --- hub node row (template: the first station's row, so types match) ---
hub = rows(1, :);
hub.Name = {char(hubName)};
isOldHub = ~contains(names, "_ ");               % Rev1 hubs carry no index suffix
if any(isOldHub)
    hub.index = rows.index(find(isOldHub, 1));
else
    hub.index = nextIndex;
    nextIndex = nextIndex + 1;
end
hub.lat = mean(rows.lat);
hub.lon = mean(rows.lon);
hub.el_plt = {[]};   hub.el_trk = 0;   hub.line = {[]};   % Rev1 hub conventions
hub.bridge = 0;      hub.bridge_sys = {[]};
sysAll = strings(0, 1);  scAll = strings(0, 1);
for q = 1:height(rows)
    sysAll = [sysAll; local_list(rows.system{q})]; %#ok<AGROW>
    scAll  = [scAll;  local_list(rows.scale{q})];  %#ok<AGROW>
end
sysU = unique(sysAll);
scU  = unique(scAll);
hub.system = {cellstr(sysU)};
hub.scale  = {cellstr(scU)};
hub.L_ = any(rows.L_, 1);
for v = LAY.rshpVar.'
    x = rows.(v);  x = x(~isnan(x));
    if isempty(x)
        hub.(v) = NaN;
    elseif isscalar(x)
        hub.(v) = x;
    elseif mode == "duplicate" && all(x == x(1))
        hub.(v) = x(1);
        L = local_log(L, step, "ridership", "keep one of duplicated values", hubName, v, ...
            strjoin(string(x), " + "), x(1), "the merged nodes were copies");
    else
        error("fixBosWashGraph:merge", "%s: %s has values at both stations", hubName, v);
    end
end
hub.rshp = sum(hub{1, cellstr(LAY.rshpVar)}, 'omitnan');

% --- links to re-attach -----------------------------------------------------
[s, t] = findedge(G);
inc = find(ismember(s, idx) | ismember(t, idx));
internal = inc(ismember(s(inc), idx) & ismember(t(inc), idx));
ext = setdiff(inc, internal);
other = s(ext);  other(ismember(other, idx)) = t(ext(ismember(other, idx)));
for e = internal.'
    L = local_log(L, step, "edge", "drop link inside merged station", ...
        string(G.Edges.EndNodes{e, 1}) + " -- " + string(G.Edges.EndNodes{e, 2}), "", ...
        sprintf("%s; %.3f km", local_layerText(G.Edges.L_(e, :), LAY), G.Edges.segment_km(e)), "", ...
        "bridge between the two parts of one station");
end
[uOther, firstPos, grp] = unique(other, 'stable');
newE = G.Edges(ext(firstPos), :);
for q = 1:numel(uOther)
    members = ext(grp == q);
    if numel(members) > 1
        if mode ~= "duplicate"
            error("fixBosWashGraph:merge", "%s: two stations linked to the same neighbour %s", hubName, nm(uOther(q)));
        end
        same = all(G.Edges.segment_km(members) == G.Edges.segment_km(members(1))) && ...
               all(G.Edges.measure_status(members) == G.Edges.measure_status(members(1))) && ...
               all(G.Edges.matchTF(members) == G.Edges.matchTF(members(1)));
        if ~same
            error("fixBosWashGraph:merge", "%s: parallel links to %s differ", hubName, nm(uOther(q)));
        end
        newE.L_(q, :) = any(G.Edges.L_(members, :), 1);
        L = local_log(L, step, "edge", "drop duplicated link", hubName + " -- " + nm(uOther(q)), "", ...
            sprintf("%d copies", numel(members)), "1 copy", "the merged nodes were copies");
    end
end
newE.EndNodes = [repmat({char(hubName)}, numel(uOther), 1), cellstr(nm(uOther))];

% --- apply: remove the stations, add the hub, re-attach the links ------------
oldText = strjoin(names, " + ");
rowSum  = sum(rows{:, cellstr(LAY.rshpVar)}, 2, 'omitnan');      % column sums of the merged rows now
oldRow  = strjoin(compose("%.6f, %.6f; rshp %.2f", rows.lat, rows.lon, rowSum), " + ");
G = rmnode(G, idx);
G = addnode(G, hub);
G = addedge(G, newE);
L = local_log(L, step, "merge", "merge stations", hubName, "Name", oldText, hubName, ...
    note + sprintf("; %d link(s) re-attached; layers %s", numel(uOther), local_layerText(hub.L_, LAY)));
% Final hub row (position and ridership), so that the log shows the hub as
% it enters G. Ridership is given as column sums for the merged stations
% and the hub (their stored rshp is recomputed only in F3, which logs only
% stations whose stored rshp changes).
L = local_log(L, step, "attribute", "hub position and ridership", hubName, "lat, lon; rshp", oldRow, ...
    sprintf("%.6f, %.6f; rshp %.2f", hub.lat, hub.lon, hub.rshp), "mean position of the merged stations; rshp = sum of the hub's system columns");
end

function [G, L] = local_splice(G, name, L, LAY, step, note)
%LOCAL_SPLICE  Remove a degree-2 node on a line and join its neighbours.
%   The new link gets the summed measured length of the two old links,
%   their common layers, measure_status "SPLICED" and matchTF 0.
%   [G, L] = LOCAL_SPLICE(G, name, L, LAY, step, note) splices out the
%   station name and logs the removal and the new link in L.
i  = local_node(G, name);
nb = neighbors(G, i);
local_assert(numel(nb) == 2, step, name + ": expected exactly two neighbours");
e1 = findedge(G, i, nb(1));   e2 = findedge(G, i, nb(2));
Lnew = G.Edges.L_(e1, :) & G.Edges.L_(e2, :);
local_assert(any(Lnew) && findedge(G, nb(1), nb(2)) == 0 && G.Nodes.rshp(i) <= 1, step, ...
    name + ": expected two links of one layer, unlinked neighbours and placeholder ridership");
a = string(G.Nodes.Name{nb(1)});   b = string(G.Nodes.Name{nb(2)});
seg = G.Edges.segment_km(e1) + G.Edges.segment_km(e2);
L = local_log(L, step, "node", "splice out", name, "rshp", G.Nodes.rshp(i), "", ...
    note + sprintf("; links to %s (%.3f km) and %s (%.3f km) replaced by one link", a, G.Edges.segment_km(e1), b, G.Edges.segment_km(e2)));
G = rmnode(G, i);
G = addedge(G, local_edgeRow(G, a, b, seg, "SPLICED", Lnew));
L = local_log(L, step, "edge", "add link", a + " -- " + b, "segment_km", "", seg, ...
    "sum of the two measured links through " + name + "; layers " + local_layerText(Lnew, LAY));
end

function [G, L, nextIndex] = local_carve(G, L, LAY, step, hubName, k, newBase, template, latlonNew, latlonHub, ...
                                          moveRshp, nbName, segNew, note, nextIndex)
%LOCAL_CARVE  Split the station of layer k off a hub that joined it in error.
%   Adds the station newBase + "_ " + nextIndex in layer k only. Its row
%   copies the attribute types and the system, scale and line labels of
%   'template' (a single-layer station of layer k); its position is
%   latlonNew [lat lon]; its track elevation el_trk is unknown (NaN; no
%   code reads it). The hub's link to nbName, a link of layer k, moves to
%   the new station with length segNew (km, measure_status "GTFS"; 'note'
%   names the GTFS shape). The hub loses layer k and the labels that only
%   layer k gave it and takes the position latlonHub of the station that
%   remains in it. moveRshp true: the hub's rshp_<k> moves to the new
%   station; false: it must already be NaN (the new station has none).
%   Returns G, the log L and nextIndex, increased by one.
iH = local_node(G, hubName);
iT = local_node(G, template);
K  = height(LAY);
rv = LAY.rshpVar(k);
local_assert(G.Nodes.L_(iH, k) && sum(G.Nodes.L_(iH, :)) >= 2 && isequal(find(G.Nodes.L_(iT, :)), k), step, ...
    hubName + ": expected a hub in layer " + LAY.code(k) + " and another layer, and a single-layer template station");
newName = newBase + "_ " + nextIndex;
local_assert(findnode(G, char(newName)) == 0, step, newName + " already exists");

% --- new station row ----------------------------------------------------------
row = G.Nodes(iT, :);
row.Name   = {char(newName)};
row.index  = nextIndex;
nextIndex  = nextIndex + 1;
row.lat    = latlonNew(1);
row.lon    = latlonNew(2);
row.el_trk = NaN;
row.bridge = 0;
for v = LAY.rshpVar.'
    row.(v) = NaN;
end
if moveRshp
    row.(rv) = G.Nodes.(rv)(iH);
    local_assert(~isnan(row.(rv)), step, hubName + ": no " + rv + " to move");
    rtxt = sprintf("%s = %.0f moved from the hub", rv, row.(rv));
else
    local_assert(isnan(G.Nodes.(rv)(iH)), step, hubName + ": " + rv + " must be removed first");
    rtxt = rv + " not in the data (NaN)";
end
row.rshp = sum(row{1, cellstr(LAY.rshpVar)}, 'omitnan');
row.L_   = false(1, K);
row.L_(k) = true;
G = addnode(G, row);
L = local_log(L, step, "node", "add station", newName, "layers", "", LAY.key(k), ...
    "station joined to hub " + hubName + " in error; position from GTFS; " + rtxt);

% --- move the hub's link to nbName to the new station -------------------------
e = local_edge(G, hubName, nbName);
local_assert(isequal(find(G.Edges.L_(e, :)), k), step, ...
    "link " + hubName + " -- " + nbName + " should belong to layer " + LAY.code(k) + " only");
segOld = G.Edges.segment_km(e);
G = rmedge(G, e);
G = addedge(G, local_edgeRow(G, newName, nbName, segNew, "GTFS", row.L_));
L = local_log(L, step, "edge", "move link", hubName + " -- " + nbName, "EndNodes, segment_km", ...
    sprintf("%s -- %s; %.3f km", hubName, nbName, segOld), sprintf("%s -- %s; %.3f km", newName, nbName, segNew), ...
    "link of the station split off; length along " + note);

% --- the hub keeps its other layers -------------------------------------------
iH = local_node(G, hubName);
if moveRshp
    L = local_log(L, step, "ridership", "move value", hubName, rv, G.Nodes.(rv)(iH), NaN, "moved to " + newName);
    G.Nodes.(rv)(iH) = NaN;
end
G.Nodes.L_(iH, k) = false;
L = local_log(L, step, "membership", "remove layer", hubName, "layers", LAY.key(k), "", ...
    "layer of the station split off (" + newName + ")");
sysOld = sort(local_list(G.Nodes.system{iH}));   scOld = sort(local_list(G.Nodes.scale{iH}));
sysNew = unique(LAY.system(G.Nodes.L_(iH, :)));  scNew = unique(LAY.scale(G.Nodes.L_(iH, :)));
G.Nodes.system{iH} = cellstr(sysNew);
G.Nodes.scale{iH}  = cellstr(scNew);
L = local_log(L, step, "label", "keep labels of remaining layers", hubName, "system; scale", ...
    strjoin(sysOld, ", ") + "; " + strjoin(scOld, ", "), strjoin(sysNew, ", ") + "; " + strjoin(scNew, ", "), ...
    "labels of the layer split off removed");
latOld = G.Nodes.lat(iH);   lonOld = G.Nodes.lon(iH);
G.Nodes.lat(iH) = latlonHub(1);
G.Nodes.lon(iH) = latlonHub(2);
L = local_log(L, step, "attribute", "move position", hubName, "lat, lon", sprintf("%.6f, %.6f", latOld, lonOld), ...
    sprintf("%.6f, %.6f", latlonHub(1), latlonHub(2)), ...
    "GTFS position of the station that remains (the old position was the midpoint of the two)");
end

function T = local_reportOnly()
%LOCAL_REPORTONLY  Problems found by the audit and left unchanged here.
%   T = LOCAL_REPORTONLY() is the table (item, finding, status) saved as
%   info.reportOnly. The text is that of 24 Oct 2026 and must stay so for
%   a rerun to reproduce the saved file; e.g. the item "Callers of
%   splitByScaleSys" describes the code of that date (since tracker row 18
%   only splitByLayers.m calls splitByScaleSys.m, for a graph without
%   layer lists).
items = [ ...
  "LIRR Valley Stream - Rockville Centre", ...
      "passes Lynbrook; no train runs it in the current GTFS feed (0 of 2,333 trips serving both); 2019 timetable not checked", ...
      "user decision: kept";
  "Times Sq-42 St_ 653", ...
      "also stands for the 42 St-Bryant Pk/5 Av complex: rshp 82,233,996 = MTA 2019 Times Sq-42 St/42 St 65,020,294 + 42 St-Bryant Pk/5 Av 17,213,702; the links 47-50 Sts - Times Sq (B/D/F/M) and Times Sq - Grand Central (7) follow from this; the line label omits B/D/F/M", ...
      "Rev1 consolidation: kept";
  "Hubs joining stations 230-520 m apart", ...
      "Broadway (351 m), Nostrand Ave (294 m), Crystal City (288 m), Forest Hills, NY (237 m), Woodlawn/233rd St (517 m), Times Sq/Bryant Pk (274 m): consolidations of nearby stations, as S5 describes", ...
      "Rev1 consolidation: kept";
  "Branch links at the junction station", ...
      "Woodlawn - Mt Vernon East, Bethpage - Babylon, St. Albans - Valley Stream - Westwood, Woodside - Hunters Point, Wilmington - Ballardvale, and 21 St-Queensbridge - 36 St (C7): branches join at the station nearest the junction, which some trains pass without stopping", ...
      "convention: kept";
  "Transfers inside one layer", ...
      "Philadelphia lines meet at separate nodes joined by links (8th St: three nodes at one position with 0 km links; City Hall - 15th St; City Hall - 13th St; Walnut-Locust - 12-13th and 15-16th & Locust; the Girard pairs; Broadway - Walter Rand), as do Lexington Market (C4) and 34 St-Penn Station (A/C/E) - Penn Station NYC; each such transfer costs one link, while NYC complexes are single nodes", ...
      "Rev1 design: kept";
  "Bridge links (7)", ...
      "walking links between distinct stations of different systems; 0 km at WTC Cortlandt, North Philadelphia and Clifton-Aldan; Fulton St - WTC 0.194 km (passage length) against 0.437 km between the node positions", ...
      "Rev1 design: kept";
  "Missing station", ...
      "Assembly (MBTA Orange Line, opened 2014): Wellington - Sullivan Square passes it", ...
      "missing data: kept";
  "Baltimore Cultural Center (Light RailLink) - State Center (SubwayLink)", ...
      "294 m apart; a possible second transfer besides Lexington Market (C4)", ...
      "judgment: kept";
  "Measured lengths", ...
      "only the 52 links under S3's flag rule were compared with GTFS (nine corrected in C9). Not changed: links 10-25% off GTFS (e.g. 28 St - Penn Station NYC, Clark St - Court St (Borough Hall), 33rd Street - 30th St, Gilroy Road - Warren Road, Smithsonian - Federal Triangle); Grand Central Madison - Woodside 8.290 km against 7.299 km in GTFS (+14%, not flagged); West 4th - 14th St, one link for both the F/M (about 0.6 km) and PATH (0.394 km); no GTFS counterpart for Meadowlands - Secaucus (event service), Cooper St - Aquarium (River LINE) and the 40th St Portal trolley links; the CHECK link Hyattsville Crossing - College Park", ...
      "kept";
  "Station positions", ...
      "not audited systematically. Downtown Largo_ 928 lies about 0.5 km northeast of the station (its measured link to Morgan Blvd, 2.280 km, matches GTFS); Times Sq-42 St_ 653 sits at the Times Sq stop rather than at the midpoint of the complexes it stands for", ...
      "kept";
  "Exact repeats of non-integer ridership values", ...
      "Boyds = Washington Grove (MARC, 8,873.95); Metro Grove = College Park (MARC, 68,571.46); Drexeline = Clifton-Aldan_ 1283 (SEPTA Metro, 24,462.44); Gwynedd Valley = West Trenton (SEPTA Regional, 258,941.43); Allen Lane = Wallingford (SEPTA Regional, 315,933.57); Branchville (Metro-North) = Campbell Hall (NJT column, 33,720.65). The source counts are small integers scaled by constants, so coincidences are possible", ...
      "unverified: kept";
  "Callers of splitByScaleSys", ...
      "bosWashMain.m, runPEGStationMetrics.m, sensitivity/gravityResilienceSensitivity.m, tests/testPEGStationMetrics.m and the default branch of utilities/buildPEG.m call splitByScaleSys, which fails on G_new; replace with splitByLayers (or pass Layers= to buildPEG)", ...
      "integration: to do";
  "Names that changed meaning", ...
      "'Jamaica' is now LIRR Jamaica + Sutphin Blvd-Archer Av (Rev1: + Jamaica Center); 'Norristown' is now the NHSL terminal + Norristown TC (Rev1: + Elm Street). Rev1 results keyed by these names are not comparable", ...
      "note";
  "Edge weights", ...
      "Weight = rescale(segment_km, 1, 2): median 1.012, so path costs are close to link counts and length errors matter little", ...
      "Rev1 design: kept";
  "Stations without ridership in a layer", ...
      "see info.missingRidership: PATCO (13), River LINE (19, although S5 cites DVRPC data), GLX (6), the NJT stations in New York on the Pascack Valley Line, Glen Rock-Boro Hall and University City (probable name misses), the NHSL at Norristown, Norristown Elm Street (D4), East New York (A9), 233 St at Woodlawn/233rd St, Harpers Ferry and Martinsburg (Amtrak), Penn Station Baltimore (Light RailLink), MARC Jessup and Laurel Race Track, Eastwick", ...
      "missing data: kept";
  "Ridership count bases", ...
      "column sum / published 2019 trips: LIRR 2.00, MBTA Commuter Rail 2.87, SEPTA Regional Rail 3.42 (cause unknown; even on+off counts give at most 2), PATH 1.00, MBTA subway 0.97, Metro-North 0.77", ...
      "documentation: kept";
  "Metro-North S5 series", ...
      "implies partial counts at Fordham, 125th St and Grand Central (weekday boardings 3,246, 3,220 and 42,059)", ...
      "source data: kept";
  "Placeholders and possible copies", ...
      "Herndon_ 1004 = 365 (one per day); VRE Manassas = Manassas Park = 164,040; LIRR Belmont_ 1558 = Amtrak Aberdeen = 35,483 (unverified); Oak Grove lacks the 1.00075 factor", ...
      "unverified: kept";
  "CT Rail Hartford Line allocation", ...
      "487,000 of the line's 731,239 trips fall on New Haven Union Station (in proportion to Amtrak, as S5 states)", ...
      "documented method: kept";
  "Metro-North top-level series (before A6)", ...
      "counts weekday boardings 52 instead of 260.71 times a year (about one third of the S5 series)", ...
      "replaced in A6";
  "MARC Dickerson - Monocacy", ...
      "checked and correct: Frederick trains use the Point of Rocks wye, which has no platform", ...
      "no error";
  "Station names", ...
      "typos (e.g. Silver Springs, L'Enfants Plaza, Chalres Center, Framingham, MA'_ 1725) kept so that names match Rev1 outputs", ...
      "cosmetic: kept"];
T = table(items(:, 1), items(:, 2), items(:, 3), 'VariableNames', {'item', 'finding', 'status'});
end

function p = local_fullpath(f)
%LOCAL_FULLPATH  Absolute path of a (possibly relative) file name, with
%   forward slashes turned into backslashes, for comparing two paths.
%   p = LOCAL_FULLPATH(f): a relative f is taken from the current folder.
f = char(f);
isAbs = ~isempty(regexp(f, '^([A-Za-z]:|[\\/]{2}|/)', 'once'));
if ~isAbs
    f = fullfile(pwd, f);
end
p = string(strrep(f, '/', '\'));
end
