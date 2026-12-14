classdef testDisplayItems < matlab.unittest.TestCase
%TESTDISPLAYITEMS  The display items of the Rev2 manuscript: their index and the composites built in code.
%
%   results = runtests("tests/testDisplayItems.m");
%   table(results)
%
%   Checks the pieces of tracker rows 54-55 that need no saved run:
%     necNames().items  the 33 display items of the Rev2 manuscript and
%                       Supplement in the numbering of D58 (as confirmed in
%                       D62): numbers and file stems unique, the main text's
%                       ten items and Supplementary Figs. 1-11 and Tables
%                       1-10 present, every function named in drawnBy on the
%                       path, and the run sources those of makeDisplayItems
%     compositeFigure   composites of toy figures (D64): the regions and the
%                       composite's size in centimetres for both layouts,
%                       each copied plot box at the place and size it had in
%                       its own figure, a legend placed by hand over an axes
%                       still drawn over it, colour bars and tiled layouts
%                       copied, the panel letters, a vector PDF written by
%                       exportgraphics, and the error for a wrong number of
%                       letters
%   The figures are drawn invisibly and closed; the PDF goes to a temporary
%   folder. A few seconds. makeDisplayItems.m itself reads the analysis
%   runs (results/rev2) and is checked by viewing its output (tracker row
%   55).
%
% See also NECNAMES, COMPOSITEFIGURE, MAKEDISPLAYITEMS.

    methods (TestClassSetup)
        function setPath(tc)
            % The repository root and its code folders (necPaths), on the
            % path while the tests run
            import matlab.unittest.fixtures.PathFixture
            root = string(fileparts(fileparts(mfilename("fullpath"))));
            tc.applyFixture(PathFixture(root));
            [~, folders] = necPaths(Add=false);
            tc.applyFixture(PathFixture(folders));
        end
    end

    methods (Test)
        % --- necNames().items ---------------------------------------------
        function itemsNumberedAsD58(tc)
            % 33 items; numbers and stems unique; the main text's ten items,
            % Supplementary Figs. 1-11, Tables 1-10 and Data 3
            T = necNames().items;
            tc.verifyEqual(height(T), 33);
            tc.verifyEqual(numel(unique(T.number)), height(T));
            tc.verifyEqual(numel(unique(T.stem)), height(T));
            main = T.number(T.part == "main");
            tc.verifyEqual(sort(main), sort(["Fig. " + ["1", "2", "3a", "3b", "4", "5", "6", "7", "8"], ...
                "Table " + ["1", "2"]].'));
            tc.verifyTrue(all(ismember("Supplementary Fig. " + (1:11), T.number)));
            tc.verifyTrue(all(ismember("Supplementary Table " + (1:10), T.number)));
            tc.verifyTrue(ismember("Supplementary Data 3", T.number));
            tc.verifyTrue(all(ismember(T.part, ["main", "supplement", "data"])));
        end

        function itemsDrawnByFunctionsOnThePath(tc)
            % Every function that drawnBy names exists; static artwork and
            % text have no source run
            T = necNames().items;
            coded = ~ismember(T.drawnBy, ["static artwork", "text"]);
            fns = unique(strtrim(split(strjoin(T.drawnBy(coded), ","), ",")));
            for f = fns.'
                tc.verifyNotEmpty(which(f), "No function " + f + " on the path.");
            end
            tc.verifyTrue(all(T.source(~coded) == "none"));
            tc.verifyTrue(all(ismember(T.source(coded), ["baseline", "gravity", "configurations"])));
        end

        % --- compositeFigure ------------------------------------------------
        function rowsKeepPanelSizesAndPlaces(tc)
            % Rows: width the larger, height the sum; each plot box at its
            % own place and size, mapped into its region
            [a, b] = testDisplayItems.toyFigures(tc);
            pa = testDisplayItems.normalizedInner(findobj(a, "Type", "axes", "Tag", "toyA"));
            c = compositeFigure([a, b], Layout="rows");
            tc.addTeardown(@() close(c.figure));
            c.figure.Units = "centimeters";
            tc.verifyEqual(c.figure.Position(3:4), [12, 8 + 6], AbsTol=1e-6);
            tc.verifyEqual(c.regions, [0, 6/14, 1, 8/14; 0, 0, 10/12, 6/14], AbsTol=1e-12);
            % The plot box of figure a, mapped into region 1
            ax = findobj(c.figure, "Type", "axes", "Tag", "toyA");
            r = c.regions(1, :);
            want = [r(1) + pa(1) * r(3), r(2) + pa(2) * r(4), pa(3) * r(3), pa(4) * r(4)];
            tc.verifyEqual(testDisplayItems.normalizedInner(ax), want, AbsTol=1e-6);
            % Axes, legends and colour bars copied; the tiled layout too
            tc.verifyNumElements(findobj(c.figure, "Type", "legend"), 1);
            tc.verifyNumElements(findobj(c.figure, "Type", "colorbar"), 1);
            tc.verifyNumElements(findobj(c.figure, "Type", "tiledlayout"), 1);
            tc.verifyNumElements(findobj(c.figure, "Type", "axes"), 2 + 2);
        end

        function legendStaysOverTheAxes(tc)
            % A legend placed by hand over another axes of its figure is
            % still above that axes in the composite's stacking order
            [a, b] = testDisplayItems.toyFigures(tc);
            c = compositeFigure([a, b]);
            tc.addTeardown(@() close(c.figure));
            ch = c.figure.Children;
            iLeg = find(arrayfun(@(h) isa(h, "matlab.graphics.illustration.Legend"), ch));
            iUnder = find(arrayfun(@(h) isa(h, "matlab.graphics.axis.Axes") && h.Tag == "toyUnder", ch));
            tc.verifyLessThan(iLeg, iUnder, "The legend is drawn under the axes it was placed over.");
        end

        function columnsLayoutAndLetters(tc)
            % Columns: width the sum, height the larger; one letter per
            % panel, or none
            [a, b] = testDisplayItems.toyFigures(tc);
            c = compositeFigure([a, b], Layout="columns", Letters=["x", "y"]);
            tc.addTeardown(@() close(c.figure));
            c.figure.Units = "centimeters";
            tc.verifyEqual(c.figure.Position(3:4), [12 + 10, 8], AbsTol=1e-6);
            letters = findall(c.figure, "Type", "textboxshape");
            tc.verifyEqual(sort(string({letters.String})), ["x", "y"]);
            d = compositeFigure([a, b], Letters="");
            tc.addTeardown(@() close(d.figure));
            tc.verifyEmpty(findall(d.figure, "Type", "textboxshape"));
        end

        function writesVectorPdfAndRefusesBadLetters(tc)
            % exportgraphics writes the composite (no UI containers); a
            % wrong number of letters is refused
            import matlab.unittest.fixtures.TemporaryFolderFixture
            folder = tc.applyFixture(TemporaryFolderFixture).Folder;
            [a, b] = testDisplayItems.toyFigures(tc);
            c = compositeFigure([a, b], Folder=folder, Name="toy");
            tc.addTeardown(@() close(c.figure));
            tc.verifyEqual(sort(string(c.files)), sort([fullfile(folder, "toy.fig"); fullfile(folder, "toy.png")]));
            pdf = fullfile(folder, "toy.pdf");
            exportgraphics(c.figure, pdf, ContentType="vector");
            tc.verifyTrue(isfile(pdf));
            tc.verifyError(@() compositeFigure([a, b], Letters="a"), "compositeFigure:letters");
        end
    end

    methods (Static)
        function [a, b] = toyFigures(tc)
            % Two invisible toy figures: a (12 by 8 cm) with an axes, a
            % colour bar and, over a second axes, a legend placed by hand;
            % b (10 by 6 cm) with a 1-by-2 tiled layout
            a = figure("Visible", "off", "Units", "centimeters", "Position", [1 1 12 8]);
            tc.addTeardown(@() close(a));
            ax = axes(a, "Position", [0.1 0.55 0.6 0.4]);
            p = plot(ax, 1:5, (1:5).^2);
            ax.Tag = "toyA";            % after plot, which resets it
            colorbar(ax);
            under = axes(a, "Position", [0.1 0.1 0.6 0.35]);
            plot(under, 1:5, 5:-1:1);
            under.Tag = "toyUnder";
            lg = legend(ax, p, "toy");
            lg.Position = [0.15 0.2 0.2 0.1];     % over the second axes
            b = figure("Visible", "off", "Units", "centimeters", "Position", [1 1 10 6]);
            tc.addTeardown(@() close(b));
            tl = tiledlayout(b, 1, 2);
            plot(nexttile(tl), 1:3);
            bar(nexttile(tl), [2 3 1]);
        end

        function p = normalizedInner(ax)
            % The inner position of an axes in normalized units of its
            % figure
            u = ax.Units;
            ax.Units = "normalized";
            p = ax.InnerPosition;
            ax.Units = u;
        end
    end
end
