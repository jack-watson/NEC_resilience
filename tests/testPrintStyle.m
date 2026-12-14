classdef testPrintStyle < matlab.unittest.TestCase
%TESTPRINTSTYLE  The print style of the display items: Arial words and LaTeX math, legends, overlaps (D65).
%
%   results = runtests("tests/testPrintStyle.m");
%   table(results)
%
%   Checks the helpers of decision D65 on toy figures, drawn invisibly:
%     necRichText    a string's pieces (words unescaped, math kept with its
%                    dollar signs), one text object per piece in Arial or
%                    LaTeX, and the measured ink of LaTeX pieces: a flat H
%                    on the baseline, a subscript below it
%     necTexToLatex  TeX markup as math between dollar signs
%     necTypeset     a label of words and math kept as a placeholder of no
%                    colour with its pieces drawn over it, math alone left
%                    to LaTeX, words in Arial, a native legend replaced by
%                    necLegend.m (and kept, invisible), true minus signs in
%                    tick labels, a panel letter at the panel's upper left,
%                    and the figure marked for export at its own size;
%                    ticks outward, but inward on a boxed axes; hyphens in
%                    words kept
%     necOverlaps    two texts that meet found, and two half a point
%                    apart; a clean figure clean
%     compositeFigure  a composite of print figures marked for export at
%                    its own size, its letters in Arial at 8 pt, and the
%                    legends drawn over the copied axes
%     saveFigureFiles  a print figure's PNG at the figure's own size
%   A few seconds (each LaTeX piece is measured once by rendering it).
%
% See also NECRICHTEXT, NECTEXTOLATEX, NECTYPESET, NECLEGEND, NECOVERLAPS,
%          COMPOSITEFIGURE, SAVEFIGUREFILES.

    methods (TestClassSetup)
        function setPath(tc)
            % The repository root and its code folders, on the path while
            % the tests run
            import matlab.unittest.fixtures.PathFixture
            root = string(fileparts(fileparts(mfilename("fullpath"))));
            tc.applyFixture(PathFixture(root));
            [~, folders] = necPaths(Add=false);
            tc.applyFixture(PathFixture(folders));
        end
    end

    methods (Test)
        function richTextPieces(tc)
            % Words and math split at the dollar signs; LaTeX's escapes
            % unescaped in the words
            ax = testPrintStyle.toyAxes(tc);
            m = necRichText(ax, [0 0], "Change in $\rho_r$ (\% of $A_G(0)$)", Draw=false);
            tc.verifyEqual(m.pieces.text, ["Change in "; "$\rho_r$"; " (% of "; "$A_G(0)$"; ")"]);
            tc.verifyEqual(m.pieces.math, logical([0; 1; 0; 1; 0]));
            tc.verifyTrue(all(m.pieces.advance > 0));
            tc.verifyGreaterThan(m.box(4), necStyle().print.text);
            tc.verifyEqual(m.width, sum(m.pieces.advance), AbsTol=1e-9);
        end

        function latexInkOnTheBaseline(tc)
            % A flat H sits on the baseline, about a cap height tall; a
            % subscript falls below it
            ax = testPrintStyle.toyAxes(tc);
            m = necRichText(ax, [0 0], "$H$ $D_f$", Draw=false);
            H = m.pieces(m.pieces.text == "$H$", :);
            D = m.pieces(m.pieces.text == "$D_f$", :);
            tc.verifyEqual(H.inkB, 0, AbsTol=0.03);
            tc.verifyEqual(H.inkT, 0.68, AbsTol=0.05);
            tc.verifyLessThan(D.inkB, -0.15);
        end

        function richTextDrawsOnePiecePerSpan(tc)
            % Five pieces, one group; words in Arial, math in LaTeX
            ax = testPrintStyle.toyAxes(tc);
            o = necRichText(ax, [10 -20], "Change in $\rho_r$ (\% of $A_G(0)$)", HorizontalAlignment="center");
            tc.verifyNumElements(o.handles, 5);
            tc.verifyTrue(all(string(get(o.handles, "Tag")) == "necRich"));
            g = arrayfun(@(h) h.UserData.group, o.handles);
            tc.verifyTrue(all(g == g(1)));
            interp = string(get(o.handles, "Interpreter"));
            tc.verifyEqual(interp, ["none"; "latex"; "none"; "latex"; "none"]);
            tc.verifyEqual(string(o.handles(1).FontName), necStyle().print.font);
        end

        function texToLatex(tc)
            % TeX's subscripts and Greek letters as math; markup escaped
            tc.verifyEqual(necTexToLatex("L_1 of binned shares"), "$L_1$ of binned shares");
            tc.verifyEqual(necTexToLatex("\theta"), "$\theta$");
            tc.verifyEqual(necTexToLatex("Share (%)"), "Share (\%)");
        end

        function typesetLabelsLegendAndTicks(tc)
            % Mixed label as placeholder and pieces; math alone in LaTeX;
            % words in Arial; legend replaced; true minus signs; letter
            % placed; figure marked
            ax = testPrintStyle.toyAxes(tc);
            fig = ancestor(ax, "figure");
            h = plot(ax, -2:2, (-2:2).^2);
            xlabel(ax, "Change in $\rho_r$ (\% of $A_G(0)$)", Interpreter="latex")
            ylabel(ax, "$D_f(G^k)$", Interpreter="latex")
            title(ax, "Recovery, \textbf{RWBC}", Interpreter="latex")
            legend(ax, h, "Connected order ($C$)", Interpreter="latex");
            text(ax, 0, 1, "a", Units="normalized", FontWeight="bold", Tag="necLetter");
            info = necTypeset(fig);
            tc.verifyTrue(isappdata(fig, "necPrint"));
            % The x label: no colour, no-break spaces; its pieces drawn
            tc.verifyEqual(string(ax.XLabel.Color), "none");
            tc.verifyTrue(all(char(ax.XLabel.String) == char(160)));
            tc.verifyEqual(info.rich.kind, "label");
            tc.verifyNotEmpty(findall(ax, "Tag", "necRich"));
            % Math alone stays LaTeX; words go to Arial, unescaped
            tc.verifyEqual(string(ax.YLabel.Interpreter), "latex");
            tc.verifyEqual(string(ax.Title.Interpreter), "none");
            tc.verifyEqual(string(ax.Title.String), "Recovery, RWBC");
            tc.verifyEqual(string(ax.FontName), necStyle().print.font);
            % The native legend kept, invisible; its replacement drawn
            lg = findall(fig, "Type", "legend");
            tc.verifyEqual(string(lg.Visible), "off");
            tc.verifyNumElements(findall(fig, "Type", "axes", "Tag", "necLegend"), 1);
            % Negative tick labels with U+2212
            lab = string(ax.XTickLabel);
            tc.verifyTrue(any(startsWith(lab, char(8722))));
            tc.verifyFalse(any(contains(lab, "-")));
            % The letter at the upper left of the tight box, in points
            L = findall(ax, "Tag", "necLetter");
            tc.verifyEqual(string(L.Units), "points");
            tc.verifyLessThan(L.Position(1), 0);
            tc.verifyEqual(L.FontSize, necStyle().print.letter);
        end

        function minusOnlyInNumbers(tc)
            % A true minus sign in a numeric tick label; a hyphen in words
            % (a system's name) kept
            ax = testPrintStyle.toyAxes(tc);
            fig = ancestor(ax, "figure");
            barh(ax, [1 2 3], [-1 2 3]);
            ax.YTick = 1:3;
            ax.YTickLabel = ["Metro-North", "NJ Transit", "-1"];
            necTypeset(fig);
            lab = string(ax.YTickLabel);
            tc.verifyEqual(lab(1), "Metro-North");
            tc.verifyEqual(lab(3), string(char(8722)) + "1");
            tc.verifyTrue(any(startsWith(string(ax.XTickLabel), char(8722))));
        end

        function boxedAxesTicksInward(tc)
            % Ticks point out, but into a boxed axes, whose top and right
            % ticks would reach into its title
            ax = testPrintStyle.toyAxes(tc);
            fig = ancestor(ax, "figure");
            plot(ax, 1:3);
            box(ax, "off");            % (plot draws the box)
            inset = axes(fig, "Units", "centimeters", "Position", [6 3.5 2 1.5]);
            plot(inset, 1:3);
            box(inset, "on");
            title(inset, "Inset");
            necTypeset(fig);
            tc.verifyEqual(string(ax.TickDir), "out");
            tc.verifyEqual(string(inset.TickDir), "in");
        end

        function overlapsFoundAndClean(tc)
            % Two texts that meet are found; apart, nothing is
            ax = testPrintStyle.toyAxes(tc);
            fig = ancestor(ax, "figure");
            plot(ax, 1:3, [1 3 2]);
            t1 = text(ax, 2, 2, "first label", FontName="Arial", FontSize=7);
            t2 = text(ax, 2.05, 2.02, "second label", FontName="Arial", FontSize=7);
            T = necOverlaps(fig, Print=false);
            tc.verifyTrue(any(T.kind == "text-text"));
            t2.Position(1:2) = [1.1, 1.2];
            t1.Position(1:2) = [2.6, 2.9];
            T = necOverlaps(fig, Print=false);
            tc.verifyFalse(any(T.kind == "text-text"));
            tc.verifyFalse(any(T.kind == "text-near"));
            % Half a point apart: near
            set([t1, t2], "Units", "points");
            t2.Position = t1.Position + [t1.Extent(3) + 0.5, 0, 0];
            T = necOverlaps(fig, Print=false);
            tc.verifyTrue(any(T.kind == "text-near"));
        end

        function compositeKeepsPrintStyle(tc)
            % A composite of print figures: marked for export at its own
            % size, letters in Arial at 8 pt, legends drawn over the axes
            ax1 = testPrintStyle.toyAxes(tc);
            a = ancestor(ax1, "figure");
            h = plot(ax1, 1:3, [1 3 2]);
            legend(ax1, h, "toy");
            necTypeset(a);
            ax2 = testPrintStyle.toyAxes(tc);
            b = ancestor(ax2, "figure");
            plot(ax2, 1:3);
            necTypeset(b);
            c = compositeFigure([a, b]);
            tc.addTeardown(@() close(c.figure));
            P = necStyle().print;
            tc.verifyTrue(isappdata(c.figure, "necPrint"));
            L = findall(c.figure, "Type", "textboxshape");
            tc.verifyEqual(sort(string({L.String})), ["a", "b"]);
            tc.verifyEqual(unique([L.FontSize]), P.letter);
            tc.verifyEqual(unique(string({L.FontName})), P.font);
            ch = c.figure.Children;
            isAx = arrayfun(@(g) isa(g, "matlab.graphics.axis.Axes"), ch);
            isLeg = isAx & string(get(ch, "Tag")) == "necLegend";
            tc.verifyEqual(nnz(isLeg), 1);
            tc.verifyLessThan(find(isLeg), min(find(isAx & ~isLeg)), ...
                "The legend is drawn under an axes of the composite."); %#ok<MXFND>
        end

        function printPngAtFigureSize(tc)
            % A figure marked by necTypeset is saved at its own size
            import matlab.unittest.fixtures.TemporaryFolderFixture
            folder = tc.applyFixture(TemporaryFolderFixture).Folder;
            ax = testPrintStyle.toyAxes(tc);
            fig = ancestor(ax, "figure");
            plot(ax, 1:3);
            necTypeset(fig);
            f = saveFigureFiles(fig, folder, "toy");
            info = imfinfo(f(2));
            tc.verifyEqual(info.Width, round(8.9 / 2.54 * 300), AbsTol=1);
            tc.verifyEqual(info.Height, round(6 / 2.54 * 300), AbsTol=1);
        end
    end

    methods (Static)
        function ax = toyAxes(tc)
            % An invisible figure of 8.9 by 6 cm with one axes, closed after
            % the test
            fig = figure("Visible", "off", "Units", "centimeters", "Position", [1 1 8.9 6], "Color", "w");
            tc.addTeardown(@() close(fig));
            ax = axes(fig, "Units", "centimeters", "Position", [1.6 1.4 6.8 3.8]);
        end
    end
end
