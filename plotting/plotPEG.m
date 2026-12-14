function P = plotPEG(H, peg, opts)
%PLOTPEG  Interactive inspection plot of a platform-expanded L-space graph.
%
%   P = PLOTPEG(H, peg) draws the platform-expanded L-space graph (PEG) H
%   returned by buildPEG on a geographic layout and returns handles and
%   helper functions in P. It is a development tool (tracker row 8) for
%   checking the PEG by eye: which platforms each station has, which edges
%   join them, what each edge costs, and what a closure removes. It does
%   not make publication figures; tests/testPlotPEG.m checks it.
%
%   P = PLOTPEG(H, peg, Name=Value) sets the options listed under INPUTS.
%
%   ---------------------------------------------------------------------
%   WHAT IS DRAWN
%   ---------------------------------------------------------------------
%   Positions. Stations are projected from (lat, lon) with a spherical
%   Lambert conformal conic projection. Its standard parallels sit at 1/6
%   and 5/6 of the stations' latitude range, coordinates are in km, and
%   the axes are equally scaled. Angles are preserved and the scale error
%   is P.projection.maxScaleError (under 0.2% on the NEC), so distances
%   and bearings between stations are true to that tolerance. (For
%   comparison, plotBosWash.m z-scores lon and lat separately, which
%   stretches the map unevenly.)
%
%   View="flat" (default). Every platform sits on a small ring around its
%   station's true position (the ring is drawn at interchanges). Each
%   layer has a fixed ring direction, so a layer's network is drawn
%   translated by a small vector and layers that run the same segment
%   appear as parallel lines, as on a transit map. The ring radius is set
%   in screen pixels (RingPx to RingMaxPx, see below): it shrinks in km as
%   the view zooms in, so platforms stay separable at any zoom while the
%   geography stays true to within one ring radius. Directions are chosen
%   so that layers which share stations or segments are far apart on the
%   ring. Where two platforms of an interchange would still sit closer
%   than 45 degrees, that station's platforms are spread evenly around its
%   ring, keeping their order. A key below the legend shows the
%   directions.
%
%   View="stacked". One horizontal plane per layer, stacked in layer order
%   (the z ticks name the layers), with platforms at their stations' true
%   x-y plus a small ring offset (1.2% of the area shown) so the edges of
%   a transfer clique do not overlap. Transfers run between planes;
%   connectors run between planes and stations. The station graph lies on
%   a base plane below. Drag to rotate; Focus= or P.focus() sets the area.
%
%   Encodings
%     platform          filled circle in its layer's colour
%     intra edge        solid line in the layer colour (Amtrak in ink)
%     transfer edge     dotted grey line between two platforms of one
%                       station (a chord of its ring); cost tau
%     connector edge    dashed grey line between platforms of two stations
%                       of different systems; cost w_G + tau (ledger D2)
%     station           small grey dot at the true position, with a grey
%                       ring at interchanges (flat view)
%     station graph     faint grey lines: G (when G= is given), otherwise
%                       the projection of H onto stations
%     flags             yellow halo: intra edge outside its layer's S^k;
%                       suspect phantom platform; station that shares its
%                       coordinates with another station (drawn apart)
%     closure           removed platform: red x; removed edge: light grey
%     focus             black ring (flat) or dashed pole (stacked)
%
%   Colours. Each layer has a fixed colour from the validated 8-hue
%   categorical palette, with Amtrak in ink. Fifteen layers need more than
%   eight hues, so a hue is reused only by layers in different metro areas
%   that never share a station (LIRR and MARC are both yellow, for
%   example). Within each metro area, every pair of layers that meet
%   passes the palette validator's normal-vision floor (Delta E >= 15). The
%   colour-vision floor (Delta E >= 6) is also met; only two NYC pairs sit
%   between 6 and 8 and rely on the ring direction as secondary encoding.
%   Data tips and labels name the layer in every case.
%
%   ---------------------------------------------------------------------
%   INTERACTION
%   ---------------------------------------------------------------------
%   Data tips. Click a platform, a station dot, a flag halo, a station-
%   graph edge, or the MIDDLE of a PEG edge to see its fields: platform
%   and station names, layer, cost and its parts (w_G, tau added), G edge
%   index and length, flags, closure status. Each edge is drawn with a
%   vertex at its midpoint, and a data tip snaps to the nearest vertex,
%   so a click near the middle of an edge reports that edge. A click near
%   an end may report another edge that ends at the same platform.
%
%   Legend. Click an entry to hide or show it. Double-click a layer to
%   show it alone; double-click it again to show all layers. Click a
%   scale heading (Commuter, National, Urban) to hide or show all of its
%   layers, or double-click it to show that scale alone.
%
%   Zoom and pan as usual (scroll, drag, axes toolbar). In the flat view,
%   platform offsets, rings and labels are recomputed after each zoom or
%   pan. Labels appear automatically once few enough items are in view.
%
%   Helper functions in P (they act on this figure):
%     P.focus("Penn Station NYC")   zoom to stations (names or indices),
%     P.focus(names, radiusKm)      ring and label them; [] clears focus
%     P.show("NJT", false)          hide (or show) layers, given as for
%                                   Layers= (code, key, name, system,
%                                   scale, index or mask)
%     P.showAll()                   show every layer, edge type and flag
%     P.refresh()                   redraw
%     P.positions()                 drawn positions at the current zoom:
%                                   platform and station [x y z] (km),
%                                   ring radius, km per pixel, labels
%
%   ---------------------------------------------------------------------
%   INPUTS
%   ---------------------------------------------------------------------
%   H      graph from buildPEG. Requires the node variables Name, station,
%          stationIdx and layer and the edge variables EndNodes, Weight,
%          edgeType, layer, layerA, layerB, GEdge, wG, tauAdded and inSk.
%          Uses the node variables lat and lon (copied by buildPEG's
%          default CopyNodeVars; G= gives the coordinates of stations
%          without them) and, when present, rshpLayer, rshpStation and
%          suspectPhantom, and the edge variables multiLayer and
%          segment_km. H may itself be a reduced graph (after rmnode), but
%          to see what a closure removed, pass the intact H and Reduced=
%          or Remove=.
%   peg    struct from buildPEG. Uses peg.layers (short, name, key, scale,
%          system), peg.stationNames, peg.platformOf and peg.tau; the
%          stationIdx and layer of H index its stations and layers.
%
%   Name-value options
%   View            "flat" (default) | "stacked"
%   Reduced         graph: H after a closure (rmnode, rmedge, subgraph).
%                   Platforms and edges of H that are missing from it are
%                   drawn as removed. Matching is by platform name and, for
%                   edges, end-point names and edge type.
%   Remove          alternative to Reduced (with both, their removals
%                   combine): platform indices into H (or a logical mask,
%                   or platform names); an edge goes with either end. A 0
%                   among the indices is ignored with a warning. Example:
%                   peg.platforms{i} closes station i, and
%                   peg.platformOf(i,k) closes system k at station i.
%   G               single-layer station graph whose node names are
%                   stations of peg. It is drawn underneath, G edges with
%                   no PEG copy in H are drawn in red, and it gives the
%                   coordinates of stations that H lacks.
%   Layers          layers visible at start: short codes ("NJT"), keys
%                   ("Commuter|NJT"), names ("NJ Transit"), systems,
%                   scales ("Urban"), indices, or a logical mask.
%                   Default: all.
%   EdgeTypes       edge types visible at start, any of "intra",
%                   "transfer", "connector" (default: all three).
%   Focus           stations to zoom to, ring and label: indices or names
%                   (case-insensitive exact match, else every station whose
%                   name contains the text, up to 12; more is an error).
%   FocusRadius     km of margin around the focus stations (default 2).
%   RingPx          flat view: smallest ring radius in screen pixels
%                   (default 9).
%   RingMaxPx       flat view: largest ring radius in screen pixels
%                   (default 40). Between the two, the ring radius is 0.22
%                   times the median distance from each station in view to
%                   its nearest neighbour (RingMaxPx with fewer than two
%                   stations in view), so rings open up on a zoom to a few
%                   stations yet stay small beside the typical distance
%                   between neighbours.
%   StackHeight     stacked view: height of the stack of layer planes as a
%                   fraction of the width of the area shown (default 0.6).
%   StationLabels   "auto" (default: focus stations, plus every station in
%                   view once at most LabelLimit/2 are in view; stacked
%                   view: focus stations) | "focus" | "interchanges" |
%                   "all" | "none". In the flat view "interchanges" and
%                   "all" label the stations in view.
%   PlatformLabels  "auto" (default: layer code beside each platform of an
%                   interchange in view once at most LabelLimit platforms
%                   are in view; stacked view: focus stations' platforms) |
%                   "all" | "none"
%   EdgeLabels      "auto" (default: cost at the midpoint of each intra and
%                   connector edge in view once at most LabelLimit edges are
%                   in view, transfers, which all cost tau, left out;
%                   stacked view: edges at focus stations) | "all" | "none"
%   LabelLimit      threshold for the "auto" labels (default 60).
%   StationGraph    draw the station graph and station dots (default true).
%   DirectionKey    flat view: draw the ring-direction key (default true).
%   LayerColors     K-by-3 RGB in [0, 1], overriding the colour table.
%   LayerAngles     K-by-1 ring directions in degrees (90 = north),
%                   overriding the computed ones.
%   Projection      P.projection from an earlier call, so that two figures
%                   use identical coordinates.
%   Parent          axes to draw into (default: a new figure).
%   Title           title text (default: an automatic summary).
%
%   ---------------------------------------------------------------------
%   OUTPUT
%   ---------------------------------------------------------------------
%   P   struct with fields
%       fig, ax, legend      figure, axes and legend
%       h                    graphics handles, by group: bg, missing,
%                            rings, focus, remE, flagE, intra (K-by-1),
%                            conn, trans, flagS, stations, flagP,
%                            plat (K-by-1), remP; planes (stacked view);
%                            key (flat view: axes of the direction key)
%       projection           projection parameters, maxScaleError, and
%                            forward(lat, lon) -> [x, y] in km
%       stationXY            N-by-2 true station positions (km)
%       layerColors          K-by-3 RGB
%       layerAngles          K-by-1 ring direction of each layer (degrees)
%       platformAngles       numnodes(H)-by-1 drawn direction of each
%                            platform (degrees; differs from its layer's at
%                            interchanges whose platforms were spread)
%       removedPlatforms     indices into H of removed platforms (closure)
%       removedEdges         indices into H of removed edges (closure)
%       missingGEdges        G edges with no PEG copy in H (needs G=)
%       coLocated            table of stations that share coordinates
%       focusStations        focus stations at creation (indices)
%       counts               platforms, edges by type, removed
%       focus, show, showAll, refresh, positions   function handles (above)
%
%   Errors: plotPEG:vars and plotPEG:peg (H or peg not from buildPEG),
%   plotPEG:index (H does not match peg), plotPEG:coords (no station
%   coordinates), and plotPEG:G, plotPEG:parent, plotPEG:colors,
%   plotPEG:angles, plotPEG:remove, plotPEG:reduced, plotPEG:layers and
%   plotPEG:focus (an invalid G, Parent, LayerColors, LayerAngles, Remove,
%   Reduced, Layers or Focus). Warnings plotPEG:remove (a 0 in Remove) and
%   plotPEG:reduced (platforms or edges of Reduced that are not in H).
%
%   Examples
%     [H, peg] = buildPEG(G, 2, Layers=S);
%     P = plotPEG(H, peg);                               % whole corridor
%     P.focus("Penn Station NYC")                        % zoom to Penn
%     plotPEG(H, peg, G=G, Layers=["NJT" "Amtrak" "PATH"])
%     i = find(peg.stationNames == "Penn Station NYC");
%     k = find(peg.layers.short == "NJT");
%     plotPEG(H, peg, Remove=peg.platformOf(i,k), Focus=i)   % NJT closure
%     plotPEG(H, peg, Reduced=rmnode(H, peg.platforms{i}), Focus=i)
%     plotPEG(H, peg, View="stacked", Focus="14th St")
%
% See also BUILDPEG, PEGSTATIONCENTRALITY, PLOTBOSWASH.

arguments
    H (1,1) graph
    peg (1,1) struct
    opts.View (1,1) string {mustBeMember(opts.View, ["flat", "stacked"])} = "flat"
    opts.Reduced = []
    opts.Remove = []
    opts.G = []
    opts.Layers = []
    opts.EdgeTypes (1,:) string {mustBeMember(opts.EdgeTypes, ["intra", "transfer", "connector"])} = ["intra", "transfer", "connector"]
    opts.Focus = []
    opts.FocusRadius (1,1) double {mustBePositive} = 2
    opts.RingPx (1,1) double {mustBePositive} = 9
    opts.RingMaxPx (1,1) double {mustBePositive} = 40
    opts.StackHeight (1,1) double {mustBePositive} = 0.6
    opts.StationLabels (1,1) string {mustBeMember(opts.StationLabels, ["auto", "focus", "interchanges", "all", "none"])} = "auto"
    opts.PlatformLabels (1,1) string {mustBeMember(opts.PlatformLabels, ["auto", "all", "none"])} = "auto"
    opts.EdgeLabels (1,1) string {mustBeMember(opts.EdgeLabels, ["auto", "all", "none"])} = "auto"
    opts.LabelLimit (1,1) double {mustBePositive} = 60
    opts.StationGraph (1,1) logical = true
    opts.DirectionKey (1,1) logical = true
    opts.LayerColors = []
    opts.LayerAngles = []
    opts.Projection = []
    opts.Parent = []
    opts.Title = []
end

%% 0. Fixed styling ----------------------------------------------------------
% Neutral inks and status colours of the reference data-viz palette (light
% mode). Layer colours come from local_layerColors.
SURF  = local_hex("#fcfcfb");      % chart surface
INK   = local_hex("#0b0b0b");      % primary ink: text, focus rings
INK2  = local_hex("#52514e");      % secondary ink: transfer and connector edges
MUTED = local_hex("#898781");      % muted ink: station dots, axes, notes
HAIR  = local_hex("#c3c2b7");      % hairline: interchange rings, removed edges
BACK  = local_hex("#d9d8d0");      % station graph underneath
WARN  = local_hex("#fab219");      % status "warning": flags
CRIT  = local_hex("#d03b3b");      % status "critical": removed, G edges without a copy
WARNT = 0.45*WARN + 0.55*SURF;     % warning tint used for flag halos
OFF   = [0.86 0.86 0.84];          % legend symbol of a hidden entry
NUDGE = 2.6;                       % co-located stations are drawn NUDGE ring radii from their shared point
SPREAD = deg2rad(45);              % interchange platforms closer than this on the ring are spread evenly
is3   = opts.View == "stacked";

%% 1. Inputs and the quantities used throughout ------------------------------
local_requireVars(H.Nodes, ["Name", "station", "stationIdx", "layer"], "H.Nodes");
local_requireVars(H.Edges, ["EndNodes", "Weight", "edgeType", "layer", "layerA", ...
    "layerB", "GEdge", "wG", "tauAdded", "inSk"], "H.Edges");
needPeg = ["layers", "stationNames", "platformOf", "tau"];
if ~all(isfield(peg, needPeg))
    error("plotPEG:peg", "peg must be the second output of buildPEG (missing: %s).", ...
        strjoin(needPeg(~isfield(peg, needPeg)), ", "));
end
L  = peg.layers;                   % layer table: k, key, scale, system, short, name, ...
K  = height(L);                    % number of layers (15 on the NEC)
stName = string(peg.stationNames(:));
N  = numel(stName);                % number of stations (1,659 on the NEC)
nP = numnodes(H);                  % platforms (nodes of H)
nE = numedges(H);                  % edges of H
stIdx = double(H.Nodes.stationIdx);    % station of each platform
lyr   = double(H.Nodes.layer);         % layer of each platform
if any(stIdx < 1 | stIdx > N | stIdx ~= round(stIdx)) || ...
        any(lyr < 1 | lyr > K | lyr ~= round(lyr))
    error("plotPEG:index", "H.Nodes.stationIdx or H.Nodes.layer do not match peg.");
end
names = string(H.Nodes.Name);
[ea, eb] = findedge(H);                % end platforms of each edge, as node indices
etype = string(H.Edges.edgeType);
isIntra     = etype == "intra";
isTransfer  = etype == "transfer";
isConnector = etype == "connector";
eLayer  = double(H.Edges.layer);       % layer of an intra edge (0 for the other types)
suspect = logical(local_getVar(H.Nodes, "suspectPhantom", false(nP, 1)));
flagE   = isIntra & ~logical(H.Edges.inSk);   % intra edges outside their layer's S^k (ledger D3)
lShort  = string(L.short);
lName   = string(L.name);
lScale  = string(L.scale);

%% 2. Station coordinates and projection --------------------------------------
[latS, lonS] = local_stationCoords(H, opts.G, stIdx, stName);
if isempty(opts.Projection)
    prj = local_lccParams(latS, lonS);
else
    prj = opts.Projection;
end
[xS, yS] = local_lccForward(latS, lonS, prj);   % true station positions (km)
hasXY = isfinite(xS) & isfinite(yS);

%% 3. Stations that share coordinates ------------------------------------------
% Distinct stations at identical coordinates would hide each other (on the
% NEC: the two levels of Secaucus Junction, and three 8th St stations in
% Philadelphia). Each is drawn NUDGE ring radii from the shared point, in
% its own direction, and its data tip says so.
nudge  = zeros(N, 2);              % unit nudge direction (zero for most stations)
coNote = strings(N, 1);
okc = find(hasXY);
[~, ~, grp] = unique(round([latS(okc) lonS(okc)] * 1e6), "rows");
cnt = accumarray(grp, 1);
coLoc = okc(cnt(grp) > 1);
for g = unique(grp(cnt(grp) > 1))'
    m = okc(grp == g);
    a = 2*pi*(0:numel(m)-1)' / numel(m);
    nudge(m, :) = [cos(a) sin(a)];
    for j = 1:numel(m)
        others = stName(setdiff(m, m(j)));
        coNote(m(j)) = "shares its coordinates with " + join(others(:)', "; ") + " (drawn apart)";
    end
end
coLocated = table(stName(coLoc), coLoc, latS(coLoc), lonS(coLoc), ...
    'VariableNames', ["station", "index", "lat", "lon"]);
% Distance from each station to its nearest other station (km), ignoring
% stations at identical coordinates; sets the ring radius when zoomed in.
nnKm = Inf(N, 1);
for i = find(hasXY)'
    d = hypot(xS - xS(i), yS - yS(i));
    d(i) = Inf;
    d(d < 1e-9 | ~hasXY) = Inf;
    nnKm(i) = min(d);
end

%% 4. Layer colours, ring directions and platform directions -------------------
cols   = local_layerColors(L, peg, opts.LayerColors);
angDeg = local_layerAngles(peg, H, isIntra, eLayer, opts.LayerAngles);
thL    = deg2rad(angDeg(:));               % ring direction of each layer (radians)
platOf = accumarray(stIdx, (1:nP)', [N 1], @(v) {sort(v)}, {zeros(0, 1)});
nPlatS = cellfun(@numel, platOf);          % platforms of each station in H
inH    = nPlatS > 0;                       % stations that appear in H
isIx   = nPlatS >= 2;                      % interchanges
% Each platform points in its layer's direction, except at interchanges
% where two platforms would sit closer than SPREAD on the ring: there the
% platforms are spread evenly, keeping their cyclic order, with the rotation
% that moves them least (circular mean of the offsets).
thP = thL(lyr);
for i = find(isIx)'
    p = platOf{i};
    [as, o] = sort(mod(thP(p), 2*pi));
    if min(diff([as; as(1) + 2*pi])) < SPREAD
        base = 2*pi*(0:numel(p)-1)' / numel(p);
        thP(p(o)) = angle(sum(exp(1i*(as - base)))) + base;
    end
end

%% 5. Closure overlay ----------------------------------------------------------
[remNode, remEdge] = local_closure(H, opts.Reduced, opts.Remove, ea, eb, names);
hasClosure = ~isempty(opts.Reduced) || ~isempty(opts.Remove);
openS = accumarray(stIdx, double(~remNode), [N 1]) > 0;   % some platform survives
platList = strings(N, 1);                  % e.g. "NJT, LIRR x, Amtrak" (x = removed)
for i = find(inH)'
    p = platOf{i};
    code = lShort(lyr(p));
    code(remNode(p)) = code(remNode(p)) + " ×";
    platList(i) = join(code(:)', ", ");
end

%% 6. Station graph drawn underneath --------------------------------------------
proj = ~isTransfer;                        % PEG edges that project onto a station edge
if ~isempty(opts.G)
    Gb = opts.G;
    gi = local_mapStations(Gb, stName);    % G node -> station index
    [ga, gb] = findedge(Gb);
    bgA = gi(ga);  bgB = gi(gb);  nB = numedges(Gb);
    bgOf = zeros(nE, 1);
    bgOf(proj) = double(H.Edges.GEdge(proj));          % PEG edge -> G edge
    bgOf(bgOf < 1 | bgOf > nB) = 0;
    bgSrc = "G edge #" + (1:nB)' + compose(", weight %.6g", Gb.Edges.Weight);
    if ismember("segment_km", string(Gb.Edges.Properties.VariableNames))
        bgSrc = bgSrc + compose(", %.3g km", Gb.Edges.segment_km);
    end
    bgName = "Station graph G";
else
    sp = sort([stIdx(ea(proj)) stIdx(eb(proj))], 2);
    [up, ~, ic] = unique(sp, "rows");
    bgA = up(:, 1);  bgB = up(:, 2);  nB = size(up, 1);
    bgOf = zeros(nE, 1);
    bgOf(proj) = ic;
    bgSrc = repmat("projection of H onto stations (pass G= for G itself)", nB, 1);
    bgName = "Station graph (projection of H)";
end
% Which PEG edges project onto each station edge
eShort = strings(nE, 1);
eShort(isIntra) = lShort(eLayer(isIntra));
eShort(isConnector) = "connector " + lShort(lyr(ea(isConnector))) + "–" + lShort(lyr(eb(isConnector)));
hasB = bgOf > 0;
nCopy = accumarray(bgOf(hasB), 1, [nB 1]);
copyOf = accumarray(bgOf(hasB), find(hasB), [nB 1], @(v) {sort(v)}, {zeros(0, 1)});
copyTxt = strings(nB, 1);
for b = 1:nB
    if nCopy(b) == 0
        copyTxt(b) = "none";
    else
        copyTxt(b) = nCopy(b) + ": " + join(eShort(copyOf{b})', ", ");
    end
end
if ~isempty(opts.G)
    missingG = find(nCopy == 0);           % G edges with no PEG copy in H
else
    missingG = zeros(0, 1);
end

%% 7. Data-tip text (built once) ----------------------------------------------
st = local_tern(hasClosure, "REMOVED", "");
% Platforms
rL = local_getVar(H.Nodes, "rshpLayer", NaN(nP, 1));
rS = local_getVar(H.Nodes, "rshpStation", NaN(nP, 1));
pFlag = strings(nP, 1);
pFlag(suspect) = "suspect phantom platform (D3)";
pCo = coNote(stIdx) ~= "";
pFlag(pCo) = strtrim(pFlag(pCo) + " station drawn apart (shares coordinates)");
pFlag(pFlag == "") = "—";
pLab = ["Platform", "Station", "Layer", "At station", "Ridership", "Flags", "Status", "Index", "Lat, lon"];
pVal = {names, stName(stIdx) + " (#" + stIdx + ")", ...
    lName(lyr) + " (" + lShort(lyr) + ", " + lScale(lyr) + ")", ...
    nPlatS(stIdx) + " platform(s): " + platList(stIdx), ...
    "layer " + local_fmtInt(rL) + " · station " + local_fmtInt(rS), pFlag, ...
    local_status(remNode, st), "H node " + (1:nP)', ...
    compose("%.5f, %.5f", latS(stIdx), lonS(stIdx))};
% Edges
w  = double(H.Edges.Weight);
wG = double(H.Edges.wG);
tA = double(H.Edges.tauAdded);
cst = compose("%.6g", w);
cst(isIntra) = cst(isIntra) + " (= w_G)";
cst(isTransfer) = cst(isTransfer) + " (= τ)";
parts = isConnector & isfinite(wG);
cst(parts) = cst(parts) + compose(" = w_G %.6g + τ %.6g", wG(parts), tA(parts));
ty = strings(nE, 1);
ty(isIntra) = "intra, " + lName(eLayer(isIntra));
ty(isTransfer) = "transfer at " + stName(stIdx(ea(isTransfer))) + " (" + ...
    lShort(lyr(ea(isTransfer))) + "–" + lShort(lyr(eb(isTransfer))) + ")";
ty(isConnector) = "connector, " + lShort(lyr(ea(isConnector))) + "–" + lShort(lyr(eb(isConnector)));
gE = double(H.Edges.GEdge);
km = double(local_getVar(H.Edges, "segment_km", NaN(nE, 1)));
gTxt = repmat("—", nE, 1);
hasG = gE > 0;
gTxt(hasG) = "#" + gE(hasG) + compose(", %.3g km", km(hasG));
eFlag = strings(nE, 1);
eFlag(flagE) = "not in its layer's S^k (D3)";
ml = logical(local_getVar(H.Edges, "multiLayer", false(nE, 1)));
eFlag(ml) = strtrim(eFlag(ml) + " segment run by several layers");
eFlag(eFlag == "") = "—";
eLab = ["Edge", "Type", "Cost", "G edge", "Flags", "Status", "Index"];
eVal = {names(ea) + "  —  " + names(eb), ty, cst, gTxt, eFlag, ...
    local_status(remEdge, st), "H edge " + (1:nE)'};
% Stations
sStatus = repmat("", N, 1);
if hasClosure
    sStatus(openS) = "open";
    sStatus(inH & ~openS) = "CLOSED: no platform left";
end
sLab = ["Station", "Platforms", "Note", "Status", "Lat, lon"];
sVal = {stName + " (#" + (1:N)' + ")", nPlatS + ": " + platList, ...
    local_dash(coNote), sStatus, compose("%.5f, %.5f", latS, lonS)};
% Station-graph edges
bLab = ["Station edge", "Source", "PEG copies"];
bVal = {stName(bgA) + "  —  " + stName(bgB), bgSrc, copyTxt};
if ~hasClosure                             % no "Status" rows without a closure
    pLab(7) = [];  pVal(7) = [];
    eLab(6) = [];  eVal(6) = [];
    sLab(4) = [];  sVal(4) = [];
end

%% 8. Figure and axes ----------------------------------------------------------
ownFig = isempty(opts.Parent);
if ownFig
    fig = figure("Name", "PEG inspector", "NumberTitle", "off", "Color", SURF);
    try
        fig.Theme = "light";               % R2025a+: keep the light palette in a dark desktop
    catch
    end
    fig.Position(3:4) = max(fig.Position(3:4), [1250 860]);
    ax = axes(fig);
else
    ax = opts.Parent;
    if ~isgraphics(ax, "axes")
        error("plotPEG:parent", "Parent must be an axes handle.");
    end
    fig = ancestor(ax, "figure");
    cla(ax, "reset");
end
hold(ax, "on");
set(ax, "Color", SURF, "FontSize", 8.5, "XColor", MUTED, "YColor", MUTED, ...
    "ZColor", MUTED, "TickDir", "out", "Box", "off", "DataAspectRatio", [1 1 1]);
xlabel(ax, "Easting (km)");
ylabel(ax, "Northing (km)");

%% 9. Graphics objects (created empty, filled by render) -----------------------
spanXY = max([range(xS(hasXY)), range(yS(hasXY)), 1]);
zL    = (0:K-1)';                          % stacked view: plane of each layer (layer units)
zBase = -1;                                % stacked view: plane of the station graph
zTop  = K - 0.3;                           % stacked view: height of station labels
h = struct();
if is3
    h.planes = local_planes(ax, xS(hasXY), yS(hasXY), zL, zBase, cols, HAIR);
end
% Drawing order = stacking order in the flat view (later objects on top)
h.bg       = mkLine(BACK, "-", 1.0);
h.missing  = mkLine(CRIT, "--", 2.0);
h.rings    = mkLine(HAIR, "-", 0.75);
h.focus    = mkLine(INK, "-", 1.4);
set([h.rings h.focus], "PickableParts", "none");
if is3, h.focus.LineStyle = "--"; end
h.remE     = mkLine(HAIR, "-", 1.0);
h.flagE    = mkLine(WARNT, "-", 6.5);
h.intra    = gobjects(K, 1);
for k = 1:K
    h.intra(k) = mkLine(cols(k, :), "-", 1.5);
end
h.conn     = mkLine(INK2, "--", 1.5);
h.trans    = mkLine(INK2, ":", 1.6);
h.flagS    = mkScat(WARNT, "o", 90, "none");
h.stations = mkScat(MUTED, "o", 6, "none");
h.flagP    = mkScat(WARNT, "o", 110, "none");
h.plat     = gobjects(K, 1);
for k = 1:K
    h.plat(k) = mkScat(cols(k, :), "o", 22, SURF);
end
h.remP     = mkScat(CRIT, "x", 50, CRIT);

%% 10. Interactive state -------------------------------------------------------
layerOn = local_resolveLayers(opts.Layers, L);
typeOn  = struct("intra", any(opts.EdgeTypes == "intra"), ...
    "transfer", any(opts.EdgeTypes == "transfer"), "connector", any(opts.EdgeTypes == "connector"));
flagOn  = struct("edge", true, "platform", true, "coloc", true);
remOn   = struct("edge", true, "platform", true);
showBg  = opts.StationGraph;
showMissing = true;
focusSt = local_resolveStations(opts.Focus, stName);
busy    = false;                           % re-entrancy guard for render
lastLim = [];                              % axes limits of the last render (flat view)
kmPx    = NaN;                             % km per screen pixel at the last render (flat view)
cache   = struct();                        % element indices behind each graphics object
labelH  = gobjects(0);                     % text labels of the last render
isolated = "";                             % legend key of the layer or scale shown alone

%% 11. Legend: one dummy entry per toggle ---------------------------------------
leg = gobjects(0);
legKey = strings(0);
for s = unique(lScale, "stable")'
    addEntry("scale:" + s, "\bf" + s, NaN, "none", "none", 1, 6);
    for k = find(lScale == s)'
        addEntry("layer:" + k, local_layerLabel(lName(k), lShort(k)), cols(k, :), "-", "o", 1.5, 5.5);
    end
end
addEntry("type:intra", "Intra-layer edge (layer colour; cost w_G)", INK2, "-", "none", 1.5, 6);
addEntry("type:transfer", "Transfer edge (cost τ)", INK2, ":", "none", 1.6, 6);
addEntry("type:connector", "Connector edge (cost w_G + τ)", INK2, "--", "none", 1.5, 6);
if any(flagE)
    addEntry("flag:edge", "Flag: intra edge not in S^k", WARNT, "-", "none", 6, 6);
end
if any(suspect)
    addEntry("flag:platform", "Flag: suspect phantom platform", WARNT, "none", "o", 1, 9);
end
if ~isempty(coLoc)
    addEntry("flag:coloc", "Flag: station sharing coordinates", WARNT, "none", "o", 1, 8);
end
if hasClosure
    addEntry("removed:platform", "Removed platform (closure)", CRIT, "none", "x", 1.5, 7);
    addEntry("removed:edge", "Removed edge (closure)", HAIR, "-", "none", 1.5, 6);
end
addEntry("bg", bgName, BACK, "-", "none", 1.5, 6);
if ~isempty(missingG)
    addEntry("missing", "G edge with no PEG copy (" + numel(missingG) + ")", CRIT, "--", "none", 2, 6);
end
lgd = legend(ax, leg, "Location", "eastoutside", "Interpreter", "tex", "FontSize", 8, ...
    "Box", "off", "AutoUpdate", "off", "ItemHitFcn", @onLegend);
title(lgd, "click: show/hide · double-click: only this", "FontWeight", "normal", ...
    "FontSize", 7.5, "Color", INK2);
refreshLegend();

%% 12. Title -------------------------------------------------------------------
if isscalar(peg.tau)
    tauTxt = sprintf("τ = %g", peg.tau);
else
    tauTxt = "τ: layer-pair matrix";
end
cnts = struct("platforms", nP, "edges", nE, "intra", nnz(isIntra), ...
    "transfer", nnz(isTransfer), "connector", nnz(isConnector), ...
    "removedPlatforms", nnz(remNode), "removedEdges", nnz(remEdge));
if isempty(opts.Title)
    ttl = sprintf("PEG, %s: %s platforms, %s edges (%s intra, %s transfer, %s connector)", ...
        tauTxt, local_fmtInt(nP), local_fmtInt(nE), local_fmtInt(cnts.intra), ...
        local_fmtInt(cnts.transfer), local_fmtInt(cnts.connector));
    if hasClosure
        ttl = ttl + sprintf(" · closure: %d platform(s), %d edge(s) removed", ...
            cnts.removedPlatforms, cnts.removedEdges);
    end
else
    ttl = string(opts.Title);
end
title(ax, ttl, "FontWeight", "normal", "FontSize", 10, "Color", INK, "Interpreter", "none");
if is3
    sub = "Drag to rotate · click a platform, station dot or edge midpoint for details · " + ...
        "click legend entries to show/hide";
else
    sub = "Click a platform, station dot or edge midpoint for details · zoom in to separate " + ...
        "platforms · P.focus(""station"") zooms to a station";
end
subtitle(ax, sub, "FontSize", 8, "Color", MUTED, "Interpreter", "none");

%% 13. First draw and callbacks ------------------------------------------------
setBox(initialBox());
if is3
    zlim(ax, [zBase - 0.5, zTop + 0.5]);
    ax.ZTick = zL;
    ax.ZTickLabel = lShort;
    zlabel(ax, "Layer");
    view(ax, [-35 28]);
end
render("full");
if ~is3
    ax.XAxis.LimitsChangedFcn = @onLimits;
    ax.YAxis.LimitsChangedFcn = @onLimits;
    if ownFig
        fig.SizeChangedFcn = @(~, ~) render("geometry");
    end
    if opts.DirectionKey
        h.key = drawKey();
    end
end

%% 14. Output ------------------------------------------------------------------
P = struct("fig", fig, "ax", ax, "legend", lgd, "h", h, "projection", prj, ...
    "stationXY", [xS yS], "layerColors", cols, "layerAngles", angDeg(:), ...
    "platformAngles", rad2deg(thP), "removedPlatforms", find(remNode), ...
    "removedEdges", find(remEdge), "missingGEdges", missingG, "coLocated", coLocated, ...
    "focusStations", focusSt, "counts", cnts, "focus", @focusOn, "show", @showLayers, ...
    "showAll", @showAll, "refresh", @() render("full"), "positions", @getPositions);

% =============================================================================
% Nested functions: they share the workspace above (state, handles, data).
% =============================================================================

    function hL = mkLine(c, style, width)
        %MKLINE  Empty line object for one group of edges.
        %   c is its colour, style its line style and width its line width.
        %   render adds the edges as NaN-separated blocks
        %   [start; midpoint; end; NaN]. Not in the legend.
        if is3
            hL = plot3(ax, NaN, NaN, NaN);
        else
            hL = plot(ax, NaN, NaN);
        end
        set(hL, "LineStyle", style, "Color", c, "LineWidth", width, "Marker", "none", ...
            "HandleVisibility", "off");
    end

    function hS = mkScat(face, marker, sz, edge)
        %MKSCAT  Empty scatter object for one group of markers.
        %   face is the face colour (the edge colour for marker "x"),
        %   marker the marker, sz the marker area and edge the edge colour:
        %   one marker style, one colour. Not in the legend.
        if is3
            hS = scatter3(ax, NaN, NaN, NaN, sz, "Marker", marker);
        else
            hS = scatter(ax, NaN, NaN, sz, "Marker", marker);
        end
        if marker == "x"
            set(hS, "MarkerEdgeColor", face, "LineWidth", 1.6);
        else
            set(hS, "MarkerFaceColor", face, "MarkerEdgeColor", edge, "LineWidth", 0.5);
        end
        hS.HandleVisibility = "off";
    end

    function addEntry(key, label, c, style, marker, width, msize)
        %ADDENTRY  Dummy object that stands for one legend entry.
        %   key names the toggle behind it ("layer:<k>", "scale:<name>",
        %   "type:<edge type>", "flag:<edge|platform|coloc>",
        %   "removed:<platform|edge>", "bg" or "missing"), label is its text,
        %   and c, style, marker, width and msize draw its symbol (c NaN: a
        %   heading without symbol). Appends to leg and legKey.
        if all(isnan(c)), c = SURF; end    % scale headings carry no symbol
        if is3
            d = plot3(ax, NaN, NaN, NaN);
        else
            d = plot(ax, NaN, NaN);
        end
        face = c;  edge = SURF;
        if marker == "x", face = "none"; edge = c; end
        set(d, "LineStyle", style, "Marker", marker, "Color", c, "LineWidth", width, ...
            "MarkerFaceColor", face, "MarkerEdgeColor", edge, "MarkerSize", msize, ...
            "DisplayName", label, "Tag", key, ...
            "UserData", struct("label", label, "color", c, "face", face, "edge", edge));
        leg(end+1) = d;
        legKey(end+1) = key;
    end

    function tf = entryOn(key)
        %ENTRYON  Current state of the toggle behind a legend entry.
        %   key as in addEntry; tf is true if the entry is shown (a scale:
        %   if any of its layers is).
        q = split(key, ":");
        switch q(1)
            case "layer",   tf = layerOn(str2double(q(2)));
            case "scale",   tf = any(layerOn(lScale == q(2)));
            case "type",    tf = typeOn.(q(2));
            case "flag",    tf = flagOn.(q(2));
            case "removed", tf = remOn.(q(2));
            case "bg",      tf = showBg;
            case "missing", tf = showMissing;
            otherwise,      tf = true;
        end
    end

    function refreshLegend()
        %REFRESHLEGEND  Legend symbols and labels from the current toggles.
        %   Entries that are off get a grey symbol and "(hidden)"; a scale
        %   heading whose layers are all hidden gets "(all hidden)".
        for qj = 1:numel(leg)
            u = leg(qj).UserData;
            on = entryOn(legKey(qj));
            if startsWith(legKey(qj), "scale:")
                leg(qj).DisplayName = u.label + local_tern(on, "", "\rm  (all hidden)");
            elseif on
                set(leg(qj), "Color", u.color, "MarkerFaceColor", u.face, ...
                    "MarkerEdgeColor", u.edge, "DisplayName", u.label);
            else
                set(leg(qj), "Color", OFF, "MarkerFaceColor", local_offColor(u.face, OFF), ...
                    "MarkerEdgeColor", local_offColor(u.edge, OFF), ...
                    "DisplayName", u.label + "  (hidden)");
            end
        end
    end

    function onLegend(~, evt)
        %ONLEGEND  ItemHitFcn of the legend: toggle the entry clicked.
        %   A click toggles it; a double-click on a layer or a scale shows it
        %   alone, and a second double-click on it shows all layers again.
        %   evt is the legend's ItemHit event data.
        key = string(evt.Peer.Tag);
        dbl = string(evt.SelectionType) == "open";
        q = split(key, ":");
        if dbl && ~ismember(q(1), ["layer", "scale"])
            return                         % the first click of the double-click already toggled it
        end
        switch q(1)
            case "layer"
                kk = str2double(q(2));
                if ~dbl
                    layerOn(kk) = ~layerOn(kk);
                elseif isolated == key
                    layerOn(:) = true;  isolated = "";
                else
                    layerOn(:) = false;  layerOn(kk) = true;  isolated = key;
                end
            case "scale"
                ms = lScale == q(2);
                if ~dbl
                    layerOn(ms) = ~any(layerOn(ms));
                elseif isolated == key
                    layerOn(:) = true;  isolated = "";
                else
                    layerOn(:) = ms;  isolated = key;
                end
            case "type",    typeOn.(q(2)) = ~typeOn.(q(2));
            case "flag",    flagOn.(q(2)) = ~flagOn.(q(2));
            case "removed", remOn.(q(2)) = ~remOn.(q(2));
            case "bg",      showBg = ~showBg;
            case "missing", showMissing = ~showMissing;
        end
        render("full");
        refreshLegend();
    end

    function onLimits(~, ~)
        %ONLIMITS  LimitsChangedFcn of the x and y axes (flat view).
        %   Recomputes offsets and labels after a zoom or pan, unless a
        %   render is under way or the limits are those last drawn.
        if busy || ~isgraphics(ax), return; end
        if isequal([xlim(ax) ylim(ax)], lastLim), return; end
        render("geometry");
    end

    function rr = radius()
        %RADIUS  Ring radius rr in km at the current zoom.
        %   Flat view: RingPx pixels, growing up to RingMaxPx pixels when the
        %   stations in view are far apart on screen: 0.22 times their
        %   median nearest-neighbour distance (RingMaxPx with fewer than two
        %   stations in view). Also sets kmPx, km per pixel. Stacked view:
        %   1.2% of the larger side of the area shown.
        if is3
            rr = 0.012 * max(diff(xlim(ax)), diff(ylim(ax)));
            return
        end
        pp = getpixelposition(ax);
        xl = xlim(ax);  yl = ylim(ax);
        kmPerPx = max(diff(xl) / max(pp(3), 1), diff(yl) / max(pp(4), 1));
        kmPx = kmPerPx;
        vis = inH & hasXY & xS >= xl(1) & xS <= xl(2) & yS >= yl(1) & yS <= yl(2);
        if nnz(vis) >= 2
            want = 0.22 * median(nnKm(vis));
        else
            want = Inf;
        end
        rr = min(max(want, opts.RingPx * kmPerPx), opts.RingMaxPx * kmPerPx);
    end

    function [px, py, pz, sx, sy, sz] = geometry(rr)
        %GEOMETRY  Drawn positions of stations and platforms, ring radius rr.
        %   sx, sy, sz (N-by-1): stations, co-located ones nudged NUDGE*rr
        %   apart; px, py, pz (numnodes(H)-by-1): platforms, rr from their
        %   station in the direction thP. z is the layer's plane (stacked
        %   view; stations on the base plane) or 0.
        sx = xS + NUDGE * rr * nudge(:, 1);
        sy = yS + NUDGE * rr * nudge(:, 2);
        px = sx(stIdx) + rr * cos(thP);
        py = sy(stIdx) + rr * sin(thP);
        if is3
            pz = zL(lyr);
            sz = repmat(zBase, N, 1);
        else
            pz = zeros(nP, 1);
            sz = zeros(N, 1);
        end
    end

    function c = subsets()
        %SUBSETS  Indices of the elements each graphics object holds.
        %   From the closure and the layer toggles; c has one field per
        %   object (plat and intra: K-by-1 cells, by layer). Visibility of
        %   whole objects (edge types, flags, removed elements) is set
        %   separately in drawAll.
        onP = layerOn(lyr);
        both = onP(ea) & onP(eb);
        tOn = (isIntra & typeOn.intra) | (isTransfer & typeOn.transfer) | ...
            (isConnector & typeOn.connector);
        c.plat = cell(K, 1);
        c.intra = cell(K, 1);
        for qk = 1:K
            c.plat{qk} = find(lyr == qk & ~remNode);
            c.intra{qk} = find(isIntra & eLayer == qk & ~remEdge);
        end
        c.trans = find(isTransfer & ~remEdge & both);
        c.conn  = find(isConnector & ~remEdge & both);
        c.remE  = find(remEdge & both & tOn);
        c.remP  = find(remNode & onP);
        c.flagE = find(flagE & ~remEdge & both & typeOn.intra);
        c.flagP = find(suspect & ~remNode & onP);
        c.st    = find(inH & hasXY);
        c.co    = coLoc;
        c.ix    = find(isIx & hasXY);
        c.miss  = missingG;
    end

    function render(mode)
        %RENDER  Draw everything (drawAll), guarded against re-entry.
        %   mode is "full" or "geometry", as for drawAll. busy blocks
        %   re-entry from the limits callbacks while drawing, and is reset
        %   even if drawing fails.
        if busy || ~isgraphics(ax), return; end
        busy = true;
        try
            drawAll(mode);
        catch ME
            busy = false;
            rethrow(ME);
        end
        busy = false;
    end

    function drawAll(mode)
        %DRAWALL  Fill and place every graphics object; set its visibility.
        %   mode "full": recompute which elements each object holds and their
        %   data-tip rows (after a toggle); "geometry": only move them (after
        %   a zoom, pan or resize).
        full = mode == "full";
        if full
            delete(findall(ax, "Type", "datatip"));
            cache = subsets();
        end
        % Ring radius and drawn positions at the current zoom; then the
        % platforms and intra edges of each layer (and its plane)
        rr = radius();
        [px, py, pz, sx, sy, sz] = geometry(rr);
        for qk = 1:K
            qi = cache.plat{qk};
            local_setScatter(h.plat(qk), px(qi), py(qi), pz(qi), is3, pLab, pVal, qi, full);
            h.plat(qk).Visible = layerOn(qk);
            qe = cache.intra{qk};
            [X, Y, Z] = local_segments(ea(qe), eb(qe), px, py, pz);
            local_setLine(h.intra(qk), X, Y, Z, is3, eLab, eVal, qe, full);
            h.intra(qk).Visible = layerOn(qk) && typeOn.intra;
            if is3
                h.planes(qk).Visible = layerOn(qk);
            end
        end
        % Transfer, connector, removed and flagged edges
        drawEdges(h.trans, cache.trans, typeOn.transfer);
        drawEdges(h.conn,  cache.conn,  typeOn.connector);
        drawEdges(h.remE,  cache.remE,  remOn.edge);
        drawEdges(h.flagE, cache.flagE, flagOn.edge);
        % Removed and flagged platforms, station dots, co-location halos
        qi = cache.remP;
        local_setScatter(h.remP, px(qi), py(qi), pz(qi), is3, pLab, pVal, qi, full);
        h.remP.Visible = remOn.platform;
        qi = cache.flagP;
        local_setScatter(h.flagP, px(qi), py(qi), pz(qi), is3, pLab, pVal, qi, full);
        h.flagP.Visible = flagOn.platform;
        qi = cache.st;
        local_setScatter(h.stations, sx(qi), sy(qi), sz(qi), is3, sLab, sVal, qi, full);
        h.stations.Visible = showBg;
        qi = cache.co;
        local_setScatter(h.flagS, sx(qi), sy(qi), sz(qi), is3, sLab, sVal, qi, full);
        h.flagS.Visible = flagOn.coloc;
        % Station graph, and the G edges with no PEG copy
        qb = (1:nB)';
        [X, Y, Z] = local_segments(bgA, bgB, sx, sy, sz);
        local_setLine(h.bg, X, Y, Z, is3, bLab, bVal, qb, full);
        h.bg.Visible = showBg;
        qb = cache.miss;
        [X, Y, Z] = local_segments(bgA(qb), bgB(qb), sx, sy, sz);
        local_setLine(h.missing, X, Y, Z, is3, bLab, bVal, qb, full);
        h.missing.Visible = showMissing;
        if is3                             % focus: dashed vertical pole through all planes
            f = focusSt(:);
            X = reshape([sx(f) sx(f) NaN(numel(f), 1)]', [], 1);
            Y = reshape([sy(f) sy(f) NaN(numel(f), 1)]', [], 1);
            Z = reshape(repmat([zBase zTop NaN], numel(f), 1)', [], 1);
            local_setLine(h.focus, X, Y, Z, true, strings(1, 0), {}, [], false);
            h.rings.Visible = false;
        else                               % rings at interchanges; black ring at focus stations
            [X, Y] = local_circles(sx(cache.ix), sy(cache.ix), rr);
            local_setLine(h.rings, X, Y, [], false, strings(1, 0), {}, [], false);
            [X, Y] = local_circles(sx(focusSt), sy(focusSt), 1.75*rr);
            local_setLine(h.focus, X, Y, [], false, strings(1, 0), {}, [], false);
        end
        h.focus.Visible = ~isempty(focusSt);
        % Labels, and the limits this render drew
        updateLabels(px, py, pz, sx, sy, rr);
        lastLim = [xlim(ax) ylim(ax)];

        function drawEdges(hL, qe, vis)
            %DRAWEDGES  Put the edges qe (indices into the edges of H) into
            %   the line hL, with their data-tip rows on a full render, and
            %   set its visibility to vis.
            [X2, Y2, Z2] = local_segments(ea(qe), eb(qe), px, py, pz);
            local_setLine(hL, X2, Y2, Z2, is3, eLab, eVal, qe, full);
            hL.Visible = vis;
        end
    end

    function updateLabels(px, py, pz, sx, sy, rr)
        %UPDATELABELS  Station names, platform layer codes and edge costs.
        %   Replaces the labels of the last render as the StationLabels,
        %   PlatformLabels and EdgeLabels options ask; px, py, pz and sx, sy
        %   are the drawn positions (geometry) and rr the ring radius.
        % The old labels go; then the visible platforms and edges
        delete(labelH(isgraphics(labelH)));
        labelH = gobjects(0);
        visP = vertcat(cache.plat{layerOn});
        visE = vertcat(cache.intra{layerOn & typeOn.intra});
        if typeOn.transfer, visE = [visE; cache.trans]; end
        if typeOn.connector, visE = [visE; cache.conn]; end
        if is3
            % Stacked view: labels for the focus stations (or as requested)
            switch opts.StationLabels
                case "none",          ls = zeros(0, 1);
                case "interchanges",  ls = find(isIx & hasXY);
                case "all",           ls = cache.st;
                otherwise,            ls = focusSt(:);
            end
            atF = ismember(stIdx, focusSt);
            switch opts.PlatformLabels
                case "none", lp = zeros(0, 1);
                case "all",  lp = visP;
                otherwise,   lp = visP(atF(visP));
            end
            switch opts.EdgeLabels
                case "none", le = zeros(0, 1);
                case "all",  le = visE;
                otherwise,   le = visE(atF(ea(visE)) | atF(eb(visE)));
            end
            addText(sx(ls), sy(ls), repmat(zTop, numel(ls), 1), stName(ls), ...
                "FontSize", 8, "Color", INK, "HorizontalAlignment", "center");
            addText(px(lp), py(lp), pz(lp), "  " + lShort(lyr(lp)), ...
                "FontSize", 7, "Color", INK2, "HorizontalAlignment", "left");
            addText((px(ea(le)) + px(eb(le)))/2, (py(ea(le)) + py(eb(le)))/2, ...
                (pz(ea(le)) + pz(eb(le)))/2, compose("%.4g", w(le)), ...
                "FontSize", 7, "Color", INK2, "HorizontalAlignment", "center");
            return
        end
        % Flat view: what is inside the current axes limits
        xl = xlim(ax);  yl = ylim(ax);
        inBox = @(x, y) x >= xl(1) & x <= xl(2) & y >= yl(1) & y <= yl(2);
        sIn = cache.st(inBox(sx(cache.st), sy(cache.st)));
        switch opts.StationLabels
            case "none",          ls = zeros(0, 1);
            case "focus",         ls = focusSt(:);
            case "interchanges",  ls = sIn(isIx(sIn));
            case "all",           ls = sIn;
            otherwise
                ls = focusSt(:);
                if numel(sIn) <= opts.LabelLimit/2, ls = union(ls, sIn); end
        end
        pIn = visP(inBox(px(visP), py(visP)));
        switch opts.PlatformLabels
            case "none", lp = zeros(0, 1);
            case "all",  lp = visP;
            otherwise                      % "auto": platforms of interchanges in view
                lp = zeros(0, 1);
                if numel(pIn) <= opts.LabelLimit, lp = pIn(isIx(stIdx(pIn))); end
        end
        mx = (px(ea(visE)) + px(eb(visE)))/2;
        my = (py(ea(visE)) + py(eb(visE)))/2;
        eIn = inBox(mx, my);
        switch opts.EdgeLabels
            case "none", le = false(size(visE));
            case "all",  le = true(size(visE));
            otherwise                      % "auto": no labels on transfers (all cost tau)
                le = eIn & ~isTransfer(visE) & nnz(eIn) <= opts.LabelLimit;
        end
        % Station names below the ring (bold for focus stations)
        isF = ismember(ls, focusSt);
        addText(sx(ls(~isF)), sy(ls(~isF)) - rr - 5*kmPx, [], stName(ls(~isF)), ...
            "FontSize", 8, "Color", INK, "HorizontalAlignment", "center", "VerticalAlignment", "top");
        addText(sx(ls(isF)), sy(ls(isF)) - 1.75*rr - 5*kmPx, [], stName(ls(isF)), ...
            "FontSize", 8.5, "FontWeight", "bold", "Color", INK, ...
            "HorizontalAlignment", "center", "VerticalAlignment", "top");
        % Layer codes outside the ring, aligned away from the station
        cth = cos(thP(lp));  sth = sin(thP(lp));
        lx = sx(stIdx(lp)) + (rr + 5*kmPx)*cth;
        ly = sy(stIdx(lp)) + (rr + 5*kmPx)*sth;
        pc = lShort(lyr(lp));
        gR = cth > 0.3;  gL = cth < -0.3;  gU = ~gR & ~gL & sth >= 0;  gD = ~gR & ~gL & sth < 0;
        args = {"FontSize", 7, "Color", INK2};
        addText(lx(gR), ly(gR), [], pc(gR), args{:}, "HorizontalAlignment", "left");
        addText(lx(gL), ly(gL), [], pc(gL), args{:}, "HorizontalAlignment", "right");
        addText(lx(gU), ly(gU), [], pc(gU), args{:}, "HorizontalAlignment", "center", "VerticalAlignment", "bottom");
        addText(lx(gD), ly(gD), [], pc(gD), args{:}, "HorizontalAlignment", "center", "VerticalAlignment", "top");
        % Edge costs at the midpoints
        addText(mx(le), my(le), [], compose("%.4g", w(visE(le))), "FontSize", 7, "Color", INK2, ...
            "HorizontalAlignment", "center", "BackgroundColor", SURF, "Margin", 0.5);

        function addText(x, y, z, str, varargin)
            %ADDTEXT  Text labels str at (x, y), or (x, y, z) unless z is
            %   empty, with the text options varargin: not pickable, clipped
            %   to the axes, and added to labelH.
            if isempty(x), return; end
            if isempty(z)
                t = text(ax, x, y, str, varargin{:});
            else
                t = text(ax, x, y, z, str, varargin{:});
            end
            set(t, "Interpreter", "none", "PickableParts", "none", "HitTest", "off", ...
                "HandleVisibility", "off", "Clipping", "on");
            labelH = [labelH; t(:)];
        end
    end

    function bx = initialBox()
        %INITIALBOX  Axes limits [xmin xmax ymin ymax] (km) at start.
        %   The focus stations plus FocusRadius, or every station plus 2% of
        %   the network's extent.
        if ~isempty(focusSt)
            f = focusSt(hasXY(focusSt));
            bx = [min(xS(f)) max(xS(f)) min(yS(f)) max(yS(f))] + ...
                [-1 1 -1 1] * opts.FocusRadius;
        else
            f = find(inH & hasXY);
            bx = [min(xS(f)) max(xS(f)) min(yS(f)) max(yS(f))] + [-1 1 -1 1] * 0.02 * spanXY;
        end
    end

    function setBox(bx)
        %SETBOX  Set the axes limits bx = [xmin xmax ymin ymax] (km).
        %   In the stacked view also the z scale, so that the stack is
        %   StackHeight times the width of the area shown. busy keeps the
        %   limits callbacks from rendering meanwhile.
        busy = true;
        xlim(ax, bx(1:2));
        ylim(ax, bx(3:4));
        if is3
            ax.DataAspectRatio = [1 1 (zTop - zBase + 1) / ...
                (opts.StackHeight * max(bx(2) - bx(1), bx(4) - bx(3)))];
        end
        busy = false;
    end

    function focusOn(spec, radiusKm)
        %FOCUSON  P.focus(stations, radiusKm): zoom to, ring and label stations.
        %   spec as for Focus=; radiusKm is the margin (default FocusRadius),
        %   kept for later calls. P.focus([]) clears the focus and returns
        %   to the whole network.
        if nargin < 2 || isempty(radiusKm), radiusKm = opts.FocusRadius; end
        opts.FocusRadius = radiusKm;
        focusSt = local_resolveStations(spec, stName);
        setBox(initialBox());
        render("full");
    end

    function showLayers(spec, tf)
        %SHOWLAYERS  P.show(layers, tf): show (tf true, default) or hide layers.
        %   spec as for Layers=; ends any "show alone" state.
        if nargin < 2, tf = true; end
        layerOn(local_resolveLayers(spec, L)) = tf;
        isolated = "";
        render("full");
        refreshLegend();
    end

    function out = getPositions()
        %GETPOSITIONS  P.positions(): drawn positions at the current zoom.
        %   For checks or annotation: out.platform, [x y z] per node of H;
        %   out.station, [x y z] (co-located stations nudged); ringRadius
        %   (km); kmPerPixel; and labels, the number of labels on screen.
        rr = radius();
        [px, py, pz, sx, sy, sz] = geometry(rr);
        out = struct("platform", [px py pz], "station", [sx sy sz], "ringRadius", rr, ...
            "kmPerPixel", kmPx, "labels", nnz(isgraphics(labelH)));
    end

    function showAll()
        %SHOWALL  P.showAll(): show every layer, edge type, flag and closure
        %   element, and the station graph.
        layerOn(:) = true;
        typeOn = struct("intra", true, "transfer", true, "connector", true);
        flagOn = struct("edge", true, "platform", true, "coloc", true);
        remOn = struct("edge", true, "platform", true);
        showBg = true;  showMissing = true;  isolated = "";
        render("full");
        refreshLegend();
    end

    function kax = drawKey()
        %DRAWKEY  Ring-direction key below the legend, outside the map.
        %   Flat view. kax is the key's axes: each layer's colour at its ring
        %   direction, with its code.
        par = ax.Parent;
        ppx = getpixelposition(par);
        side = 160;                        % key size in pixels
        lp = lgd.Position;                 % normalized, like the key
        kw = side/ppx(3);  kh = side/ppx(4);
        kax = axes(par, "Units", "normalized", ...
            "Position", [lp(1) + 0.01, max(0.01, lp(2) - kh - 0.01), kw, kh], ...
            "Color", "none", "XColor", "none", "YColor", "none", ...
            "HandleVisibility", "off", "HitTest", "off", "PickableParts", "none");
        hold(kax, "on");
        tt = linspace(0, 2*pi, 73);
        plot(kax, cos(tt), sin(tt), "Color", HAIR, "LineWidth", 0.75, "HitTest", "off");
        scatter(kax, cos(thL), sin(thL), 26, cols, "filled", "MarkerEdgeColor", SURF, "HitTest", "off");
        cth = cos(thL);  sth = sin(thL);
        lx = 1.22*cth;  ly = 1.22*sth;
        gR = cth > 0.2;  gL = cth < -0.2;  gC = ~gR & ~gL;
        kargs = {"FontSize", 6.5, "Color", INK2, "Interpreter", "none", "HitTest", "off"};
        if any(gR), text(kax, lx(gR), ly(gR), lShort(gR), kargs{:}, "HorizontalAlignment", "left"); end
        if any(gL), text(kax, lx(gL), ly(gL), lShort(gL), kargs{:}, "HorizontalAlignment", "right"); end
        if any(gC), text(kax, lx(gC), ly(gC), lShort(gC), kargs{:}, "HorizontalAlignment", "center"); end
        text(kax, 0, 0, ["ring"; "direction"], "FontSize", 6.5, "Color", MUTED, ...
            "HorizontalAlignment", "center", "HitTest", "off");
        axis(kax, "equal");
        xlim(kax, [-2.2 2.2]);
        ylim(kax, [-2.2 2.2]);
        disableDefaultInteractivity(kax);
        kax.Toolbar.Visible = "off";
        fig.CurrentAxes = ax;              % keep gca on the map
    end
end

% =============================================================================
% Local functions
% =============================================================================

function rgb = local_hex(hx)
%LOCAL_HEX  "#rrggbb" to 1-by-3 RGB in [0, 1].
hx = char(erase(string(hx), "#"));
rgb = [hex2dec(hx(1:2)) hex2dec(hx(3:4)) hex2dec(hx(5:6))] / 255;
end

function out = local_tern(cond, a, b)
%LOCAL_TERN  Inline if-else: a if cond, else b.
if cond, out = a; else, out = b; end
end

function c = local_offColor(c, off)
%LOCAL_OFFCOLOR  Legend colour of a hidden entry: off, but "none" stays.
if isnumeric(c), c = off; end
end

function s = local_layerLabel(name, short)
%LOCAL_LAYERLABEL  Legend label of a layer: "name (short)", or the name.
%   Just the name when it already contains the short code, ignoring case
%   and punctuation (e.g. "NYC Subway", "MTA (Baltimore)").
sq = @(x) lower(regexprep(x, "[^A-Za-z0-9]", ""));
if contains(sq(name), sq(short))
    s = name;
else
    s = name + " (" + short + ")";
end
end

function s = local_dash(s)
%LOCAL_DASH  Empty strings to an em dash, for data tips.
s(s == "") = "—";
end

function s = local_status(removed, txt)
%LOCAL_STATUS  "present", or txt (e.g. "REMOVED") where removed is true.
%   One string per element of removed; txt is "" without a closure.
s = repmat("present", numel(removed), 1);
s(removed) = txt;
end

function local_requireVars(T, vars, label)
%LOCAL_REQUIREVARS  Error plotPEG:vars if table T lacks any of vars.
%   label names the table in the message.
miss = vars(~ismember(vars, string(T.Properties.VariableNames)));
if ~isempty(miss)
    error("plotPEG:vars", "%s lacks variable(s) %s; pass the outputs of buildPEG.", ...
        label, strjoin(miss, ", "));
end
end

function v = local_getVar(T, name, default)
%LOCAL_GETVAR  Variable name of table T if present, else default.
if ismember(name, string(T.Properties.VariableNames))
    v = T.(name);
else
    v = default;
end
end

function s = local_fmtInt(x)
%LOCAL_FMTINT  Integers as strings with thousands separators; NaN to "n/a".
x = double(x(:));
s = compose("%.0f", x);
s = regexprep(s, "(\d)(?=(\d{3})+$)", "$1,");
s(isnan(x)) = "n/a";
end

function [latS, lonS] = local_stationCoords(H, G, stIdx, stName)
%LOCAL_STATIONCOORDS  Latitude and longitude of each station (N-by-1, degrees).
%   From H (first platform of each station) and, for stations missing from
%   H, from G when given. Error plotPEG:coords if no station has
%   coordinates.
N = numel(stName);
latS = NaN(N, 1);
lonS = NaN(N, 1);
if all(ismember(["lat", "lon"], string(H.Nodes.Properties.VariableNames)))
    latS = accumarray(stIdx, double(H.Nodes.lat), [N 1], @(x) x(1), NaN);
    lonS = accumarray(stIdx, double(H.Nodes.lon), [N 1], @(x) x(1), NaN);
end
if ~isempty(G) && all(ismember(["lat", "lon"], string(G.Nodes.Properties.VariableNames)))
    gi = local_mapStations(G, stName);
    miss = isnan(latS(gi));
    latS(gi(miss)) = G.Nodes.lat(miss);
    lonS(gi(miss)) = G.Nodes.lon(miss);
end
if all(isnan(latS))
    error("plotPEG:coords", ['No coordinates found: H.Nodes needs lat and lon ' ...
        '(buildPEG copies them by default), or pass G=.']);
end
end

function gi = local_mapStations(G, stName)
%LOCAL_MAPSTATIONS  Station index (into stName) of each node of G, by name.
%   Error plotPEG:G if G is not a graph with node names or a node is not a
%   station of peg.
if ~isa(G, "graph") || ~ismember("Name", string(G.Nodes.Properties.VariableNames))
    error("plotPEG:G", "G must be the station graph with node names.");
end
[tf, gi] = ismember(string(G.Nodes.Name), stName);
if ~all(tf)
    error("plotPEG:G", "%d node(s) of G are not stations of peg (first: %s).", ...
        nnz(~tf), string(G.Nodes.Name{find(~tf, 1)}));
end
end

function prm = local_lccParams(lat, lon)
%LOCAL_LCCPARAMS  Projection parameters for stations at lat, lon (degrees).
% prm holds name, type, R, phi1, phi2, phi0, lambda0, n, F, rho0,
% maxScaleError and forward, a handle: [x, y] = forward(lat, lon).
% Spherical Lambert conformal conic (Snyder 1987, eqs. 15-1 to 15-5) with
% standard parallels at 1/6 and 5/6 of the latitude range, origin at the
% middle latitude and central meridian at the middle longitude. Falls back
% to an equirectangular projection for data at or near the equator.
ok = isfinite(lat) & isfinite(lon);
lat = lat(ok);  lon = lon(ok);
p1 = min(lat);  p2 = max(lat);  d = p2 - p1;
prm.name = "spherical Lambert conformal conic";
prm.type = "lcc";
prm.R = 6371.0088;                         % mean Earth radius (km)
prm.phi1 = p1 + d/6;                       % standard parallels (degrees)
prm.phi2 = p2 - d/6;
prm.phi0 = (p1 + p2)/2;                    % latitude of the origin
prm.lambda0 = (min(lon) + max(lon))/2;     % central meridian
if abs(prm.phi2 - prm.phi1) < 1e-9
    n = sind(prm.phi1);
else
    n = log(cosd(prm.phi1)/cosd(prm.phi2)) / log(tand(45 + prm.phi2/2)/tand(45 + prm.phi1/2));
end
if abs(n) < 0.01 || ~isfinite(n)
    prm.name = "equirectangular";
    prm.type = "eqc";
    prm.n = NaN;  prm.F = NaN;  prm.rho0 = NaN;
    prm.maxScaleError = abs(1 - cosd(max(abs(lat - prm.phi0))));   % rough bound
else
    prm.n = n;
    prm.F = cosd(prm.phi1) * tand(45 + prm.phi1/2)^n / n;
    prm.rho0 = prm.R * prm.F / tand(45 + prm.phi0/2)^n;
    kfun = @(phi) cosd(prm.phi1) .* tand(45 + prm.phi1/2).^n ./ (cosd(phi) .* tand(45 + phi/2).^n);
    prm.maxScaleError = max(abs(kfun(linspace(p1, p2, 401)) - 1));   % |k - 1| over the data
end
prm.forward = @(la, lo) local_lccForward(la, lo, prm);
end

function [x, y] = local_lccForward(lat, lon, prm)
%LOCAL_LCCFORWARD  Projected coordinates x, y (km) of lat, lon (degrees).
%   prm from local_lccParams.
if prm.type == "eqc"
    x = prm.R * cosd(prm.phi0) * deg2rad(lon - prm.lambda0);
    y = prm.R * deg2rad(lat - prm.phi0);
    return
end
rho = prm.R * prm.F ./ tand(45 + lat/2).^prm.n;
t = prm.n * deg2rad(lon - prm.lambda0);
x = rho .* sin(t);
y = prm.rho0 - rho .* cos(t);
end

function cols = local_layerColors(L, peg, override)
%LOCAL_LAYERCOLORS  K-by-3 layer colours (RGB in [0, 1]).
% override (LayerColors=) when given, checked (error plotPEG:colors). On
% the NEC (all 15 short codes known) the fixed table below is used;
% otherwise a greedy assignment over the same 8 hues.
%
% NEC table. The 8 hues are the validated categorical palette (light mode:
% blue, orange, aqua, yellow, magenta, green, violet, red); Amtrak, which
% meets every other layer, is drawn in ink. Layers that share a station
% conflict; the conflicts form groups (NYC: LIRR, MNR, NJT, NYC Subway,
% PATH, with CT Rail on MNR and SEPTA on NJT; DC-Baltimore: MARC, VRE,
% WMATA, MTA Baltimore; Boston: MBTA Commuter, MBTA Subway). Each group
% was assigned by exhaustive search (24 Oct 2026, palette validator,
% all-pairs mode) to maximise the weakest conflicting pair. All conflicting
% pairs clear the normal-vision floor (Delta E >= 15) and the colour-vision
% floor (Delta E >= 6). Only NJT-PATH (6.9) and MNR-PATH (7.2) sit below the
% colour-vision target of 8, and there the ring direction separates them.
K = height(L);
if ~isempty(override)
    cols = double(override);
    if ~isequal(size(cols), [K 3]) || any(cols(:) < 0 | cols(:) > 1)
        error("plotPEG:colors", "LayerColors must be %d-by-3 RGB in [0, 1].", K);
    end
    return
end
PAL = ["#2a78d6" "#eb6834" "#1baf7a" "#eda100" "#e87ba4" "#008300" "#6250d6" "#e34948"];
necCode = ["CTRail" "LIRR" "MARC" "MBTACom" "MNR" "NJT" "SEPTAReg" "VRE" ...
           "Amtrak" "Baltimore" "T" "NYC" "PATH" "SEPTAMetro" "WMATA"];
necSlot = [5 4 4 3 6 3 7 7 0 5 2 1 8 2 6];          % 0 = ink
[tf, loc] = ismember(string(L.short), necCode);
if all(tf)
    slot = necSlot(loc);
else
    slot = local_greedySlots(peg, K);
end
cols = zeros(K, 3);
for k = 1:K
    if slot(k) == 0
        cols(k, :) = local_hex("#0b0b0b");
    else
        cols(k, :) = local_hex(PAL(slot(k)));
    end
end
end

function slot = local_greedySlots(peg, K)
%LOCAL_GREEDYSLOTS  Hue (1 to 8) of each of the K layers, for non-NEC sets.
% Greedy hue assignment for layer sets other than the NEC: layers in order
% of decreasing number of conflicts (shared stations) take the hue that is
% best separated from the hues of their conflicting layers, preferring
% less-used hues. S(i, j) = min(normal Delta E/15, CVD Delta E/8) for hues
% i and j (palette validator, light mode); -1 marks pairs below the
% normal-vision floor (15) or the colour-vision floor (6), and same hues.
S = [ -1   2.24 1.60 2.50 1.63 1.93 -1   2.15
      2.24 -1   1.15 -1   -1   -1   2.33 -1
      1.60 1.15 -1   1.14 0.76 1.04 2.19 0.86
      2.50 -1   1.14 -1   1.31 2.02 2.81 1.39
      1.63 -1   0.76 1.31 -1   2.20 1.87 -1
      1.93 -1   1.04 2.02 2.20 -1   2.37 0.90
     -1    2.33 2.19 2.81 1.87 2.37 -1   2.10
      2.15 -1   0.86 1.39 -1   0.90 2.10 -1  ];
A = double(peg.platformOf > 0);
W = A' * A;
W(1:K+1:end) = 0;
[~, order] = sort(sum(W > 0, 2), "descend");
slot = zeros(K, 1);
used = zeros(8, 1);
for k = order'
    nb = find(W(k, :) > 0 & slot' > 0);
    sc = 10 * ones(8, 1);
    for s = 1:8
        if ~isempty(nb), sc(s) = min(S(s, slot(nb))); end
    end
    [~, s] = max(sc - 0.01*used - 1e-4*(1:8)');
    slot(k) = s;
    used(s) = used(s) + 1;
end
end

function ang = local_layerAngles(peg, H, isIntra, eLayer, override)
%LOCAL_LAYERANGLES  Ring direction of each layer, K-by-1 degrees.
% override (LayerAngles=) when given (error plotPEG:angles unless it has
% K elements). Otherwise:
% Ring direction of each layer (degrees, 90 = north, clockwise steps of
% 360/K). Layers that share stations (peg.platformOf) or G segments (intra
% edges with the same GEdge) should point far apart. The positions on the
% ring minimise sum W(k,l) / (1.05 - cos(angle between k and l)), by
% pairwise-swap descent from three fixed starts (deterministic). The ring
% is then rotated so that the layer with the most shared stations and
% segments (Amtrak on the NEC) points north.
K = height(peg.layers);
if ~isempty(override)
    ang = double(override(:));
    if numel(ang) ~= K
        error("plotPEG:angles", "LayerAngles must have %d elements.", K);
    end
    return
end
if K == 1
    ang = 90;
    return
end
A = double(peg.platformOf > 0);
W = A' * A;                                % stations shared by two layers
g = double(H.Edges.GEdge(isIntra));
k = eLayer(isIntra);
ok = g > 0 & k > 0;
if any(ok)
    B = double(sparse(g(ok), k(ok), 1, max(g(ok)), K) > 0);
    W = W + full(B' * B);                  % G segments run by both layers
end
W(1:K+1:end) = 0;
cost = @(p) sum(W ./ (1.05 - cos(2*pi*(p(:) - p(:)')/K)), "all");
starts = {1:K, K:-1:1, [1:2:K, 2:2:K]};
best = 0:K-1;
bestC = Inf;
for s = 1:numel(starts)
    pos = zeros(1, K);
    pos(starts{s}) = 0:K-1;
    c = cost(pos);
    improved = true;
    while improved
        improved = false;
        for a = 1:K-1
            for b = a+1:K
                q = pos;
                q([a b]) = pos([b a]);
                cq = cost(q);
                if cq < c - 1e-12
                    pos = q;  c = cq;  improved = true;
                end
            end
        end
    end
    if c < bestC - 1e-12
        bestC = c;  best = pos;
    end
end
[~, hub] = max(sum(W, 2));
best = mod(best - best(hub), K);
ang = mod(90 - 360 * best(:) / K, 360);
end

function [remNode, remEdge] = local_closure(H, Hr, rem, ea, eb, names)
%LOCAL_CLOSURE  Platforms and edges of H removed by a closure.
%   remNode (numnodes(H)-by-1) and remEdge (numedges(H)-by-1) logical,
%   from Remove= (rem: indices, mask or names; an edge goes with either
%   end, ea or eb) and/or Reduced= (Hr: a reduced copy of H, matched by the
%   platform names names and by local_edgeKeys). Errors and warnings
%   plotPEG:remove and plotPEG:reduced.
nP = numnodes(H);
remNode = false(nP, 1);
remEdge = false(numedges(H), 1);
if ~isempty(rem)
    if islogical(rem)
        if numel(rem) ~= nP
            error("plotPEG:remove", "A logical Remove must have numnodes(H) = %d elements.", nP);
        end
        idx = find(rem(:));
    elseif isnumeric(rem)
        idx = unique(double(rem(:)));
        if any(idx == 0)
            warning("plotPEG:remove", "Remove contains 0 (no such platform; ignored).");
        end
        idx = idx(idx > 0);
        if any(idx > nP | idx ~= round(idx))
            error("plotPEG:remove", "Remove indices must be in 1..numnodes(H) = %d.", nP);
        end
    else
        [tf, idx] = ismember(string(rem(:)), names);
        if ~all(tf)
            bad = string(rem(~tf));
            error("plotPEG:remove", "Unknown platform name(s): %s.", join(bad(:)', ", "));
        end
    end
    remNode(idx) = true;
    remEdge = remNode(ea) | remNode(eb);
end
if ~isempty(Hr)
    if ~isa(Hr, "graph")
        error("plotPEG:reduced", "Reduced must be a graph (H after removing platforms or edges).");
    end
    rn = string(Hr.Nodes.Name);
    extra = setdiff(rn, names);
    if ~isempty(extra)
        warning("plotPEG:reduced", "%d platform(s) of Reduced are not in H and are ignored (e.g. %s).", ...
            numel(extra), extra(1));
    end
    remNode = remNode | ~ismember(names, rn);
    kH = local_edgeKeys(H);
    kR = local_edgeKeys(Hr);
    extraE = setdiff(kR, kH);
    if ~isempty(extraE)
        warning("plotPEG:reduced", "%d edge(s) of Reduced are not in H and are ignored (e.g. %s).", ...
            numel(extraE), extraE(1));
    end
    remEdge = remEdge | ~ismember(kH, kR);
end
end

function key = local_edgeKeys(g)
%LOCAL_EDGEKEYS  Edge identities of graph g, to match H with a reduced copy.
%   One string per edge: sorted end-node names, plus the edge type when
%   present.
e = sort(string(g.Edges.EndNodes), 2);
key = e(:, 1) + "||" + e(:, 2);
if ismember("edgeType", string(g.Edges.Properties.VariableNames))
    key = key + "||" + string(g.Edges.edgeType);
end
end

function on = local_resolveLayers(spec, L)
%LOCAL_RESOLVELAYERS  Logical K-by-1 mask of the layers named by spec.
%   spec: codes, keys, names, systems or scales (case-insensitive),
%   indices, or a mask; empty spec = all layers. Error plotPEG:layers.
K = height(L);
on = true(K, 1);
if isempty(spec), return; end
if islogical(spec)
    if numel(spec) ~= K, error("plotPEG:layers", "A logical Layers must have %d elements.", K); end
    on = spec(:);
    return
end
on(:) = false;
if isnumeric(spec)
    if any(spec(:) < 1 | spec(:) > K | spec(:) ~= round(spec(:)))
        error("plotPEG:layers", "Layer indices must be in 1..%d.", K);
    end
    on(spec(:)) = true;
    return
end
cand = string(L.short);
for v = ["key", "name", "system", "scale"]
    if ismember(v, string(L.Properties.VariableNames))
        cand = [cand string(L.(v))]; %#ok<AGROW>
    end
end
for s = string(spec(:))'
    m = any(lower(cand) == lower(s), 2);
    if ~any(m)
        error("plotPEG:layers", "Unknown layer ""%s"". Use a short code (%s), a key, a name, a system or a scale.", ...
            s, join(string(L.short)', ", "));
    end
    on = on | m;
end
end

function idx = local_resolveStations(spec, stName)
%LOCAL_RESOLVESTATIONS  Station indices (sorted column) from indices or names.
%   Names match case-insensitively, exactly, else every station whose name
%   contains the text, at most 12 per name. Error plotPEG:focus.
idx = zeros(0, 1);
if isempty(spec), return; end
if isnumeric(spec)
    idx = unique(double(spec(:)));
    if any(idx < 1 | idx > numel(stName) | idx ~= round(idx))
        error("plotPEG:focus", "Station indices must be in 1..%d.", numel(stName));
    end
    return
end
low = lower(stName);
for s = string(spec(:))'
    hit = find(low == lower(s));
    if isempty(hit), hit = find(contains(low, lower(s))); end
    if isempty(hit)
        error("plotPEG:focus", "No station name matches ""%s"".", s);
    end
    if numel(hit) > 12
        error("plotPEG:focus", """%s"" matches %d stations (e.g. %s); be more specific.", ...
            s, numel(hit), join(stName(hit(1:5))', "; "));
    end
    idx = [idx; hit(:)]; %#ok<AGROW>
end
idx = unique(idx);
end

function rows = local_rows(lab, vals)
%LOCAL_ROWS  Data-tip rows from the labels lab and the value arrays vals.
rows = dataTipTextRow(lab(1), vals{1});
for j = 2:numel(lab)
    rows(j, 1) = dataTipTextRow(lab(j), vals{j});
end
end

function local_setScatter(hS, x, y, z, is3, lab, vals, idx, withRows)
%LOCAL_SETSCATTER  Set scatter positions and, when withRows, data-tip rows.
%   One value per point: vals{j}(idx) under the label lab(j). An empty set
%   becomes a single NaN point.
if isempty(x)
    x = NaN;  y = NaN;  z = NaN;  idx = [];
end
if is3
    set(hS, "XData", x, "YData", y, "ZData", z);
else
    set(hS, "XData", x, "YData", y);
end
if withRows && ~isempty(lab)
    if isempty(idx)
        v = cellfun(@(~) "", vals, "UniformOutput", false);
    else
        v = cellfun(@(a) a(idx), vals, "UniformOutput", false);
    end
    hS.DataTipTemplate.DataTipRows = local_rows(lab, v);
end
end

function local_setLine(hL, X, Y, Z, is3, lab, vals, idx, withRows)
%LOCAL_SETLINE  Set line vertices and, when withRows, data-tip rows.
%   X, Y, Z: blocks of [start; midpoint; end; NaN] per edge (an empty Z is
%   0 in the stacked view and unused in the flat one). Each edge's values
%   (vals at idx) go on its three vertices and "" on its NaN separator. An
%   empty set becomes a single NaN point.
if isempty(X)
    X = NaN;  Y = NaN;  Z = NaN;  idx = [];
end
if is3
    if isempty(Z), Z = zeros(size(X)); end
    set(hL, "XData", X, "YData", Y, "ZData", Z);
else
    set(hL, "XData", X, "YData", Y);
end
if withRows && ~isempty(lab)
    if isempty(idx)
        v = cellfun(@(~) "", vals, "UniformOutput", false);
    else
        m = numel(idx);
        v = cellfun(@(a) reshape([a(idx) a(idx) a(idx) repmat("", m, 1)]', [], 1), ...
            vals, "UniformOutput", false);
    end
    hL.DataTipTemplate.DataTipRows = local_rows(lab, v);
end
end

function [X, Y, Z] = local_segments(a, b, px, py, pz)
%LOCAL_SEGMENTS  Vertices of straight edges from nodes a to nodes b.
%   [start; midpoint; end; NaN] per edge, flattened, from the node
%   positions px, py, pz. The midpoint vertex gives each edge a data tip of
%   its own.
m = numel(a);
a = a(:);  b = b(:);
X = reshape([px(a) (px(a) + px(b))/2 px(b) NaN(m, 1)]', [], 1);
Y = reshape([py(a) (py(a) + py(b))/2 py(b) NaN(m, 1)]', [], 1);
Z = reshape([pz(a) (pz(a) + pz(b))/2 pz(b) NaN(m, 1)]', [], 1);
end

function [X, Y] = local_circles(cx, cy, rad)
%LOCAL_CIRCLES  Circles of radius rad around (cx, cy), NaN-separated.
t = [linspace(0, 2*pi, 41) NaN]';
X = reshape(cx(:)' + rad*cos(t), [], 1);
Y = reshape(cy(:)' + rad*sin(t), [], 1);
end

function hp = local_planes(ax, xs, ys, zL, zBase, cols, hair)
%LOCAL_PLANES  Stacked view: a faint plane per layer and a base plane.
%   The planes span the stations xs, ys plus 3% of their extent, at the
%   heights zL (layers, in the colours cols) and zBase (station graph, in
%   hair); hp holds the K layer planes. The layers are named by the z-axis
%   tick labels.
m = 0.03 * max(range(xs), range(ys));
x = [min(xs) - m, max(xs) + m];
y = [min(ys) - m, max(ys) + m];
K = numel(zL);
hp = gobjects(K, 1);
for k = 1:K
    hp(k) = patch(ax, x([1 2 2 1]), y([1 1 2 2]), repmat(zL(k), 1, 4), cols(k, :), ...
        "FaceAlpha", 0.04, "EdgeColor", cols(k, :), "EdgeAlpha", 0.35, ...
        "PickableParts", "none", "HandleVisibility", "off");
end
patch(ax, x([1 2 2 1]), y([1 1 2 2]), repmat(zBase, 1, 4), hair, "FaceAlpha", 0.06, ...
    "EdgeColor", hair, "PickableParts", "none", "HandleVisibility", "off");
end
