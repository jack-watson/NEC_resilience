function opts = parseOpts(varargin)
%PARSEOPTS  Name-value options of graphFromIndvEdgeTables.
%
%   opts = PARSEOPTS(Name1, Value1, ...) returns the three options of
%   graphFromIndvEdgeTables as a struct, with the default (in brackets) of
%   each option not given:
%     NodeAttrNames            [string.empty(1,0)] node attributes to
%                              rebuild, converted with string; empty:
%                              detected from the paired <attr>_u and
%                              <attr>_v columns
%     MergeDuplicateEdges      [false] keep one row per undirected edge,
%                              converted with logical
%     KeepEndpointAttrColumns  [false] keep the <attr>_u and <attr>_v
%                              columns in the edge table, converted with
%                              logical
%   Names are matched without regard to case; a name given twice takes its
%   last value.
%
%   An odd number of arguments, or an unknown name, is an error (without an
%   identifier).
%
% See also GRAPHFROMINDVEDGETABLES.

% Defaults.
opts.NodeAttrNames = string.empty(1,0);
opts.MergeDuplicateEdges = false;
opts.KeepEndpointAttrColumns = false;

% Name-value pairs only.
if mod(numel(varargin), 2) ~= 0
    error("Name-value arguments must occur in pairs.");
end

% Set each option given; names are not case sensitive.
for i = 1:2:numel(varargin)
    name = string(varargin{i});
    val  = varargin{i+1};

    switch lower(name)
        case "nodeattrnames"
            opts.NodeAttrNames = string(val);

        case "mergeduplicateedges"
            opts.MergeDuplicateEdges = logical(val);

        case "keependpointattrcolumns"
            opts.KeepEndpointAttrColumns = logical(val);

        otherwise
            error("Unknown option: %s", name);
    end
end

end