function out = table1(R, opts)
%TABLE1  Table 1: size and structure of the 15 layers.
%
%   out = TABLE1(R) summarizes each layer subgraph S{k} of R.net
%   (loadNetwork.m). out.table has one row per layer, in the order of
%   necNames().layers:
%     system, tableName, scale   display name, name in the manuscript's
%                         tables, scale (Urban, Regional, Intercity)
%     nodes, edges        stations and links of S{k}
%     cycles              numel(allcycles(S{k}, MaxNumCycles=10000))
%     cyclesCapped        true where the count reached the cap (printed
%                         "> 10^4")
%     meanDegree          mean(degree(S{k})), which is 2E/N
%     meanSegmentKm       mean of the links' segment_km, NaN left out:
%                         Table 1's "Mean path (km)" (Rev1 computed it in
%                         the archive copy of bosWashMain.m, as
%                         avg_segment_km, not in commit ba8caa6)
%     meanShortestPath    mean weighted distance over the connected station
%                         pairs of S{k}: Rev1's "Avg Shortest Path" (ssT,
%                         bosWashMain.m Section 12), not in the published
%                         table
%   out.display holds Table 1 as the manuscript prints it, in its row
%   order (necNames().order.table1): System (tableName), Scale, Nodes,
%   Edges, Cycles as text ("> 10^4" where capped), Mean degree to three
%   decimals and Mean path (km), meanSegmentKm, to four significant
%   digits.
%
%   out = TABLE1(R, Folder=folder) also writes <folder>/Table1.csv (all
%   columns, full precision), Table1_display.csv and Table1.tex (a comment
%   line with the run id, then the rows of the tabular); out.files holds
%   the three paths (empty without Folder).
%
% INPUT
%   R    run state (NEC_main.m, loadRun.m) with net.S; R.manifest names the
%        run in Table1.tex
%
% See also LOADNETWORK, SUPPLEMENTARYTABLE2, WRITEWORKBOOK, NECNAMES.

arguments
    R (1,1) struct
    opts.Folder (1,1) string = ""
end

% The layers and their subgraphs; allcycles stops at capCycles cycles
nm = necNames();
L = nm.layers;
S = R.net.S;
capCycles = 10000;

% One row per layer: names and scale, size, cycles (capped), mean degree
% and mean segment length
T = table(L.name, L.tableName, L.scaleLabel, VariableNames=["system", "tableName", "scale"]);
T.nodes = cellfun(@(x) height(x.Nodes), S);
T.edges = cellfun(@(x) height(x.Edges), S);
T.cycles = cellfun(@(x) numel(allcycles(x, MaxNumCycles=capCycles)), S);
T.cyclesCapped = T.cycles >= capCycles;
T.meanDegree = cellfun(@(x) mean(degree(x)), S);
T.meanSegmentKm = cellfun(@(x) mean(x.Edges.segment_km, "omitnan"), S);
% Mean weighted distance over the connected station pairs (i < j)
DS = cellfun(@(x) distances(x), S, 'UniformOutput', false);
DmaskS = cellfun(@(x,y) triu(true(numnodes(y)), 1) & isfinite(x), DS, S, 'UniformOutput', false);
T.meanShortestPath = cellfun(@(x,y) mean(x(y)), DS, DmaskS);

% As printed, in Table 1's row order
o = nm.order.table1(:);
D = table(T.tableName(o), T.scale(o), T.nodes(o), T.edges(o), ...
    VariableNames=["System", "Scale", "Nodes", "Edges"]);
D.Cycles = string(T.cycles(o));
D.Cycles(T.cyclesCapped(o)) = "> 10^4";
D.("Mean degree") = compose("%.3f", T.meanDegree(o));
D.("Mean path (km)") = arrayfun(@local_sig4, T.meanSegmentKm(o));

% The files: full precision, as printed, and Table1.tex
out = struct("table", T, "display", D, "files", strings(0, 1));
if opts.Folder ~= ""
    if ~isfolder(opts.Folder), mkdir(opts.Folder); end
    f = fullfile(opts.Folder, ["Table1.csv"; "Table1_display.csv"; "Table1.tex"]);
    writetable(T, f(1));
    writetable(D, f(2));
    % The rows of the tabular, the cycle cap in math mode, after a comment
    % line with the run id
    cyc = replace(D.Cycles, "> 10^4", "$>10^4$");
    rows = D.System + " & " + D.Scale + " & " + D.Nodes + " & " + D.Edges + " & " + cyc + ...
        " & " + D.("Mean degree") + " & " + D.("Mean path (km)") + "\\";
    writelines(["% Table 1 rows (table1.m, run " + local_runId(R) + ")"; rows], f(3));
    out.files = f;
end
end


function s = local_sig4(x)
%LOCAL_SIG4  x to four significant digits, trailing zeros kept (11.60, 0.8698).
%   x is a nonzero scalar; s is a string with max(0, 3 - floor(log10(|x|)))
%   decimals, so values of 1000 or more have none.
d = max(0, 3 - floor(log10(abs(x))));
s = string(sprintf("%.*f", d, x));
end


function id = local_runId(R)
%LOCAL_RUNID  Run id of R for the comment line of Table1.tex.
%   id is R.manifest.runId as a string, or "not saved" for a run state
%   without a manifest.
id = "not saved";
if isfield(R, "manifest") && isfield(R.manifest, "runId")
    id = string(R.manifest.runId);
end
end
