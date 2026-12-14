function s = necTexToLatex(s)
%NECTEXTOLATEX  A string for MATLAB's TeX interpreter as one for necRichText.m: its math between dollar signs.
%
%   s = NECTEXTOLATEX(s) rewrites strings typed for the TeX interpreter
%   (Interpreter "tex") so that necRichText.m sets their words in Arial and
%   their math in LaTeX (decision D65): each run of Greek letters or other
%   backslash commands, and each letter or digit with a subscript or
%   superscript (x_1, A_{G}, d_{ij}, R^k), is wrapped in dollar signs; a
%   lone \it, \rm or \bf switch is dropped; and characters that LaTeX would
%   read as markup in the words (% & # $) are escaped. Strings without TeX
%   markup come back with only those escapes.
%
% EXAMPLE
%   necTexToLatex("L_1 of binned shares")     % "$L_1$ of binned shares"
%   necTexToLatex("\theta = 1.5")              % "$\theta$ = 1.5"
%
% See also NECRICHTEXT, NECLEGEND, NECTYPESET.

arguments
    s string
end
for i = 1:numel(s)
    t = s(i);
    % Font switches have no LaTeX counterpart here
    t = regexprep(t, '\\(it|rm|bf|sl)\s?', '');
    % Escape what LaTeX would read as markup, outside math
    t = regexprep(t, '(?<!\\)([%&#$])', '\\$1');
    % Math: a command or letter/digit run with sub- or superscripts, or a
    % lone command such as \theta
    tok = '((\\[a-zA-Z]+|[A-Za-z0-9])([_^](\{[^{}]*\}|[A-Za-z0-9]))+|\\[a-zA-Z]+)';
    t = regexprep(t, tok, '\$$1\$');
    % Adjacent math spans join: "$a$$b$" becomes "$ab$"
    t = replace(t, "$$", "");
    s(i) = t;
end
end
