classdef testPlotPEG < matlab.unittest.TestCase
%TESTPLOTPEG  Checks of plotting/plotPEG.m on the NEC PEG.
%
%   results = runtests("tests/testPlotPEG.m");
%   table(results)
%
%   Draws the PEG of the configured graph, necConfig("rev2").graphFile
%   (tracker row 19), at tau = 2 with plotPEG.m and checks:
%     geometry          projected lengths of all G edges and of 2,000 random
%                       station pairs are within 0.5% of great-circle
%                       lengths; every platform sits on its station's ring,
%                       and co-located stations are drawn apart
%     contentAndDataTips  every platform and every intra, transfer and
%                       connector edge of H is drawn exactly once; sampled
%                       data tips at edge midpoints name the edge's end
%                       platforms and type and give a cost equal to
%                       H.Edges.Weight (transfer = tau, connector =
%                       w_G + tau); sampled data tips at platforms name the
%                       platform under the cursor
%     closures          for the four closures of testPEGStationMetrics.m
%                       (W, L1, L2, L3), Remove= and Reduced= mark the same
%                       platforms and edges: the closed platforms and every
%                       edge that touches them. A Reduced graph made with
%                       rmedge marks edges only. With G=, the intact PEG
%                       has a copy of every G edge, and H without Penn
%                       Station NYC lacks exactly the G edges at Penn.
%     interaction       legend clicks hide and show a layer (with its
%                       transfers), a scale and an edge type; a double-click
%                       shows one layer alone and a second double-click
%                       restores all; zooming in shrinks the ring in km,
%                       moves the platforms and brings up labels; P.focus
%                       resolves names and rejects unknown ones with error
%                       plotPEG:focus; Layers= sets the layers shown at start
%     stackedView       every platform lies on its layer's plane
%     errors            missing coordinates fail with error plotPEG:coords
%   The figures are invisible (DefaultFigureVisible is off while the class
%   runs, then restored); each test closes the figures it opens, and the
%   class closes any figure left open. Reads only the graph file, which git
%   tracks, so it runs in the unit suite (untagged). Under a minute.
%
% See also PLOTPEG, BUILDPEG, TESTPEGSTATIONMETRICS.

    properties (SetAccess = private)
        Data      % the PEG drawn and its indices: G, tau, H, peg, names,
                  % iPenn, i14, iWell, kOf, ea, eb, etype
    end

    methods (TestClassSetup)
        function setUp(tc)
            %SETUP  NEC code folders on the path, invisible figures, the PEG.
            %   Until the class ends, the path holds the NEC code folders and
            %   new figures are invisible; at its end, any figure the tests
            %   left open is closed. Builds the PEG of the configured graph at
            %   tau = 2.
            import matlab.unittest.fixtures.PathFixture
            root = string(fileparts(fileparts(mfilename("fullpath"))));
            tc.applyFixture(PathFixture(root));       % the repository root, which holds necPaths.m
            [~, folders] = necPaths(Add=false);       % the NEC code folders
            tc.applyFixture(PathFixture(folders));
            figsBefore = findall(groot, "Type", "figure");
            tc.addTeardown(@local_closeNew, figsBefore);
            oldVis = get(groot, "DefaultFigureVisible");
            set(groot, "DefaultFigureVisible", "off");
            tc.addTeardown(@set, groot, "DefaultFigureVisible", oldVis);

            % Data
            graphFile = necConfig("rev2").graphFile;             % the configured graph (tracker row 19)
            net = loadNetwork(graphFile);                            % weights as NEC_main.m Section 1 (tracker row 18)
            G = net.G;                                               % rescale(segment_km, 1, 2)
            S = net.S;                                               % splitByLayers (splitByScaleSys for the Rev1 graph)
            tc.log(1, sprintf("Graph: %s", net.file));
            tau = 2;
            [H, peg] = buildPEG(G, tau, Layers=S, Verbose=false);
            names = string(G.Nodes.Name);
            iPenn = find(names == "Penn Station NYC");
            i14   = find(names == "14th St");
            iWell = find(names == "Wellington_ 3");
            kOf = @(code) find(peg.layers.short == code);
            [ea, eb] = findedge(H);
            etype = string(H.Edges.edgeType);
            tc.log(1, sprintf("PEG at tau = %g: %d platforms, %d edges", tau, numnodes(H), numedges(H)));
            tc.Data = struct("G", G, "tau", tau, "H", H, "peg", peg, "names", names, "iPenn", iPenn, ...
                "i14", i14, "iWell", iWell, "kOf", kOf, "ea", ea, "eb", eb, "etype", etype);
        end
    end

    methods (Test)
        function geometry(tc)
            %GEOMETRY  Projected lengths, platform rings, co-located stations.
            G = tc.Data.G; H = tc.Data.H; peg = tc.Data.peg;
            P = plotPEG(H, peg);
            tc.addTeardown(@close, P.fig);
            tc.log(1, sprintf("%s, standard parallels %.2f and %.2f deg, max scale error %.3f%%", ...
                P.projection.name, P.projection.phi1, P.projection.phi2, 100*P.projection.maxScaleError));
            lat = G.Nodes.lat;  lon = G.Nodes.lon;  xy = P.stationXY;
            gc  = @(a, b) 2*6371.0088*asin(sqrt(sind((lat(b) - lat(a))/2).^2 + ...
                cosd(lat(a)).*cosd(lat(b)).*sind((lon(b) - lon(a))/2).^2));     % great-circle km
            pl  = @(a, b) hypot(xy(b, 1) - xy(a, 1), xy(b, 2) - xy(a, 2));       % projected km
            [gs, gt] = findedge(G);
            use = gc(gs, gt) > 0.05;
            e1 = max(abs(pl(gs(use), gt(use)) - gc(gs(use), gt(use))) ./ gc(gs(use), gt(use)));
            tc.verifyLessThan(e1, 0.005, "G-edge lengths within 0.5% of great-circle lengths: " + ...
                sprintf("max rel. error %.3f%%", 100*e1));
            tc.addTeardown(@rng, rng);    % the global random state comes back (tracker row 40)
            rng(7);
            a = randi(numel(lat), 2000, 1);  b = randi(numel(lat), 2000, 1);
            use = gc(a, b) > 1;
            e2 = max(abs(pl(a(use), b(use)) - gc(a(use), b(use))) ./ gc(a(use), b(use)));
            tc.verifyLessThan(e2, 0.005, "random station-pair distances within 0.5%: " + ...
                sprintf("max rel. error %.3f%% over %d pairs", 100*e2, nnz(use)));
            pos = P.positions();
            st = H.Nodes.stationIdx;
            dR = hypot(pos.platform(:, 1) - pos.station(st, 1), pos.platform(:, 2) - pos.station(st, 2));
            tc.verifyLessThan(max(abs(dR - pos.ringRadius)), 1e-9 * max(1, pos.ringRadius), ...
                "every platform on its station's ring: " + ...
                sprintf("ring radius %.2f km at the full view", pos.ringRadius));
            c = P.coLocated.index;
            dc = min(pdist(pos.station(c, 1:2)));
            tc.verifyGreaterThan(dc, pos.ringRadius, "co-located stations drawn apart: " + ...
                sprintf("%d stations, closest pair %.2f km apart on screen", numel(c), dc));
        end

        function contentAndDataTips(tc)
            %CONTENTANDDATATIPS  Every element drawn once, and the data tips.
            H = tc.Data.H; peg = tc.Data.peg; tau = tc.Data.tau; etype = tc.Data.etype;
            P = plotPEG(H, peg);
            tc.addTeardown(@close, P.fig);
            pos = P.positions();                % drawn positions at the full view
            nDrawn = @(hL) nnz(~isnan(hL.XData)) / 3;          % edges per line (3 vertices + NaN each)
            nIntra = sum(arrayfun(nDrawn, P.h.intra));
            nPlat  = sum(arrayfun(@(hS) nnz(~isnan(hS.XData)), P.h.plat));
            tc.verifyTrue(nPlat == numnodes(H) && nIntra == nnz(etype == "intra") && ...
                nDrawn(P.h.trans) == nnz(etype == "transfer") && nDrawn(P.h.conn) == nnz(etype == "connector"), ...
                "all platforms and edges drawn once: " + ...
                sprintf("%d platforms; %d intra, %d transfer, %d connector edges", nPlat, nIntra, ...
                nDrawn(P.h.trans), nDrawn(P.h.conn)));
            tc.addTeardown(@rng, rng);    % the global random state comes back (tracker row 40)
            rng(11);
            bad = 0;  nTip = 0;
            edgeLines = [P.h.intra; P.h.trans; P.h.conn];
            for hL = edgeLines'
                m = nDrawn(hL);
                if m < 1, continue; end
                for j = unique(randi(m, 1, 4))
                    dt = datatip(hL, "DataIndex", 4*(j - 1) + 2);            % midpoint vertex of edge j
                    [n, cost, edgeTxt, typeTxt] = local_edgeTip(string(dt.Content));
                    ends = string(H.Edges.EndNodes(n, :));
                    ok = abs(cost - H.Edges.Weight(n)) <= 1e-5 * max(1, H.Edges.Weight(n)) && ...
                        edgeTxt == ends(1) + "  —  " + ends(2) && startsWith(typeTxt, etype(n));
                    if etype(n) == "transfer", ok = ok && abs(cost - tau) < 1e-9; end
                    if etype(n) == "connector"
                        ok = ok && abs(cost - (H.Edges.wG(n) + tau)) <= 1e-5 * cost;
                    end
                    bad = bad + ~ok;  nTip = nTip + 1;
                    delete(dt);
                end
            end
            tc.verifyEqual(bad, 0, "edge data tips name the right edge and cost: " + ...
                sprintf("%d of %d sampled tips wrong", bad, nTip));
            bad = 0;  nTip = 0;
            for hS = P.h.plat'
                m = nnz(~isnan(hS.XData));
                for j = unique(randi(m, 1, 3))
                    dt = datatip(hS, "DataIndex", j);
                    ctt = string(dt.Content);
                    n = sscanf(extractAfter(ctt(startsWith(ctt, "Index")), "H node "), "%d");
                    ok = extractAfter(ctt(startsWith(ctt, "Platform")), "Platform ") == string(H.Nodes.Name{n}) && ...
                        abs(hS.XData(j) - pos.platform(n, 1)) < 1e-9 && abs(hS.YData(j) - pos.platform(n, 2)) < 1e-9;
                    bad = bad + ~ok;  nTip = nTip + 1;
                    delete(dt);
                end
            end
            tc.verifyEqual(bad, 0, "platform data tips name the platform under the cursor: " + ...
                sprintf("%d of %d sampled tips wrong", bad, nTip));
        end

        function closures(tc)
            %CLOSURES  Remove=, Reduced= and G= mark what each closure removes.
            G = tc.Data.G; H = tc.Data.H; peg = tc.Data.peg; kOf = tc.Data.kOf;
            iPenn = tc.Data.iPenn; i14 = tc.Data.i14; iWell = tc.Data.iWell;
            ea = tc.Data.ea; eb = tc.Data.eb; etype = tc.Data.etype;
            nDrawn = @(hL) nnz(~isnan(hL.XData)) / 3;          % edges per line (3 vertices + NaN each)
            [gs, gt] = findedge(G);                             % end stations of the G edges
            cases = {"W ", peg.platforms{iPenn}; "L1", peg.platformOf(iPenn, kOf("NJT")); ...
                     "L2", peg.platformOf(i14, kOf("PATH")); "L3", peg.platformOf(iWell, kOf("T"))};
            for cc = 1:size(cases, 1)
                rem = sort(cases{cc, 2}(:));
                expE = find(ismember(ea, rem) | ismember(eb, rem));
                Pa = plotPEG(H, peg, Remove=rem);
                tc.addTeardown(@close, Pa.fig);
                Pb = plotPEG(H, peg, Reduced=rmnode(H, rem));
                tc.addTeardown(@close, Pb.fig);
                ok = isequal(Pa.removedPlatforms, rem) && isequal(Pa.removedEdges, expE) && ...
                    isequal(Pb.removedPlatforms, rem) && isequal(Pb.removedEdges, expE) && ...
                    nnz(~isnan(Pa.h.remP.XData)) == numel(rem) && nDrawn(Pa.h.remE) == numel(expE);
                tc.verifyTrue(ok, cases{cc, 1} + ": Remove= and Reduced= mark the closed elements: " + ...
                    sprintf("%d platform(s), %d edge(s)", numel(rem), numel(expE)));
            end
            fe = find(etype == "intra" & ~H.Edges.inSk);
            Pr = plotPEG(H, peg, Reduced=rmedge(H, fe));
            tc.addTeardown(@close, Pr.fig);
            tc.verifyTrue(isempty(Pr.removedPlatforms) && isequal(Pr.removedEdges, fe), ...
                "Reduced made with rmedge marks edges only: " + sprintf("%d intra edges outside S^k", numel(fe)));
            Pg = plotPEG(H, peg, G=G);
            tc.addTeardown(@close, Pg.fig);
            tc.verifyEmpty(Pg.missingGEdges, "intact PEG: every G edge has a copy: " + ...
                sprintf("%d G edges without a copy", numel(Pg.missingGEdges)));
            Pm = plotPEG(rmnode(H, peg.platforms{iPenn}), peg, G=G);
            tc.addTeardown(@close, Pm.fig);
            expM = find(gs == iPenn | gt == iPenn);
            tc.verifyTrue(isequal(Pm.missingGEdges, expM), "H without Penn: exactly Penn's G edges lack a copy: " + ...
                sprintf("%d G edges at Penn", numel(expM)));
        end

        function interaction(tc)
            %INTERACTION  Legend clicks, zoom, P.focus and Layers=.
            H = tc.Data.H; peg = tc.Data.peg; names = tc.Data.names; iPenn = tc.Data.iPenn;
            kOf = tc.Data.kOf; ea = tc.Data.ea; eb = tc.Data.eb; etype = tc.Data.etype;
            nDrawn = @(hL) nnz(~isnan(hL.XData)) / 3;          % edges per line (3 vertices + NaN each)
            P = plotPEG(H, peg);
            tc.addTeardown(@close, P.fig);
            lg = P.legend;
            click = @(tag, kind) lg.ItemHitFcn(lg, struct("Peer", findobj(lg.PlotChildren, "Tag", tag), ...
                "SelectionType", kind));
            visible = @(hs) arrayfun(@(x) logical(x.Visible), hs);
            kN = kOf("NJT");
            isN = H.Nodes.layer == kN;
            nT0 = nDrawn(P.h.trans);
            click("layer:" + kN, "normal");
            dropT = nT0 - nDrawn(P.h.trans);
            expT = nnz(etype == "transfer" & (isN(ea) | isN(eb)));
            ok = ~P.h.plat(kN).Visible && ~P.h.intra(kN).Visible && dropT == expT && ...
                endsWith(findobj(lg.PlotChildren, "Tag", "layer:" + kN).DisplayName, "(hidden)");
            click("layer:" + kN, "normal");
            ok = ok && P.h.plat(kN).Visible && nDrawn(P.h.trans) == nT0;
            tc.verifyTrue(ok, "click hides and shows a layer with its transfers: " + ...
                sprintf("NJT: %d transfers hidden", dropT));
            kY = kOf("NYC");
            click("layer:" + kY, "normal");  click("layer:" + kY, "open");      % double-click
            ok = isequal(find(visible(P.h.plat)), kY);
            click("layer:" + kY, "normal");  click("layer:" + kY, "open");      % double-click again
            ok = ok && all(visible(P.h.plat));
            tc.verifyTrue(ok, "double-click isolates a layer; again restores all");
            urb = peg.layers.scale == "Urban";
            click("scale:Urban", "normal");
            ok = ~any(visible(P.h.plat(urb))) && all(visible(P.h.plat(~urb)));
            click("scale:Urban", "normal");
            ok = ok && all(visible(P.h.plat));
            click("type:transfer", "normal");
            ok = ok && ~P.h.trans.Visible;
            click("type:transfer", "normal");
            ok = ok && P.h.trans.Visible;
            tc.verifyTrue(ok, "scale heading and edge-type entries toggle");
            pos0 = P.positions();
            xyP = P.stationXY(iPenn, :);
            xlim(P.ax, xyP(1) + [-1.5 1.5]);
            ylim(P.ax, xyP(2) + [-1.5 1.5]);
            drawnow
            pos1 = P.positions();
            inY = find(H.Nodes.layer == kY);
            drawnX = sort(P.h.plat(kY).XData(:));
            ok = pos1.ringRadius < pos0.ringRadius && pos1.labels > 0 && ...
                max(abs(drawnX - sort(pos1.platform(inY, 1)))) < 1e-9;
            tc.verifyTrue(ok, "zoom: ring shrinks in km, platforms move, labels appear: " + ...
                sprintf("ring %.2f km -> %.4f km (%.1f px); %d labels", pos0.ringRadius, pos1.ringRadius, ...
                pos1.ringRadius / pos1.kmPerPixel, pos1.labels));
            P.focus("Secaucus");
            nSec = nnz(contains(lower(names), "secaucus"));   % 2 levels on the Rev1 graph, 1 station from 24 Oct 2026
            ok = nnz(isnan(P.h.focus.XData)) == nSec && P.h.focus.Visible;          % one focus ring per station
            P.focus([]);
            ok = ok && ~P.h.focus.Visible;
            try
                P.focus("no such station");
                ok = false;
            catch ME
                ok = ok && ME.identifier == "plotPEG:focus";
            end
            tc.verifyTrue(ok, sprintf("P.focus resolves names (%d Secaucus station(s)) and rejects unknown ones", nSec));
            Pl = plotPEG(H, peg, Layers=["NJT" "Amtrak"]);
            tc.addTeardown(@close, Pl.fig);
            tc.verifyTrue(isequal(find(visible(Pl.h.plat)), sort([kOf("NJT"); kOf("Amtrak")])), ...
                "Layers= sets the layers shown at start");
        end

        function stackedView(tc)
            %STACKEDVIEW  Every platform on its layer's plane.
            H = tc.Data.H; peg = tc.Data.peg;
            Ps = plotPEG(H, peg, View="stacked", Focus="Penn Station NYC");
            tc.addTeardown(@close, Ps.fig);
            posS = Ps.positions();
            tc.verifyTrue(isequal(posS.platform(:, 3), H.Nodes.layer - 1), "every platform on its layer's plane");
        end

        function errors(tc)
            %ERRORS  Missing coordinates fail with plotPEG:coords.
            H = tc.Data.H; peg = tc.Data.peg;
            H2 = H;
            H2.Nodes = removevars(H2.Nodes, ["lat", "lon"]);
            try
                plotPEG(H2, peg);
                ok = false;
            catch ME
                ok = ME.identifier == "plotPEG:coords";
            end
            tc.verifyTrue(ok, "missing coordinates fail with plotPEG:coords");
        end
    end
end


function local_closeNew(before)
%LOCAL_CLOSENEW  Close the figures opened since a list of figures was taken.
%   LOCAL_CLOSENEW(before) closes every figure that is not in before (a
%   graphics array from findall), if there is any: the figures a test left
%   open, e.g. after an error.
f = setdiff(findall(groot, "Type", "figure"), before);
if ~isempty(f)
    close(f);
end
end

function [n, cost, edgeTxt, typeTxt] = local_edgeTip(ctt)
%LOCAL_EDGETIP  H edge index, cost, edge and type of an edge data tip.
%   [n, cost, edgeTxt, typeTxt] = LOCAL_EDGETIP(ctt) reads the data-tip
%   rows ctt (string column, each "Label value"): n from the "Index" row
%   ("H edge n"), cost from the "Cost" row, and the text of the "Edge" and
%   "Type" rows.
row = @(lab) extractAfter(ctt(startsWith(ctt, lab + " ")), lab + " ");
n = sscanf(extractAfter(row("Index"), "H edge "), "%d");
cost = sscanf(row("Cost"), "%f", 1);
edgeTxt = row("Edge");
typeTxt = row("Type");
end
