function out = tableDomirank(R, opts)
%TABLEDOMIRANK  DomiRank settings and diagnostics of the corridor and the 15 layers.
%
%   out = TABLEDOMIRANK(R) is the DomiRank settings table of comment 7
%   (Rev2 Revision Plan; decisions D22, D34 and D37), from the diagnostics
%   that domirankStation.m stores for the run (R.metrics.domirankDiagnostics;
%   tracker row 31): one row per network, the corridor (G, or the stations
%   merged from the PEG) and the 15 layers in the order of
%   necNames().layers, with
%     Network, Stations, Links
%     lambdaMin, lambdaMax   extreme eigenvalues of the adjacency
%     Bipartite              the network has no cycle of odd length (its
%                            stations split into two sets with every link
%                            between the sets), tested by two-colouring
%                            R.net.G and R.net.S; the diagnostics' own
%                            flag, |lambda_min| = lambda_max, also holds
%                            where a bipartite component sets both extreme
%                            eigenvalues of a disconnected network, as in
%                            the MBTA Commuter Rail (audit A14)
%     sigma                  the selected competition parameter
%     Share                  sigma over the bound 1/|lambda_min|
%     GridIndex              its index among the 101 grid values; "101" is
%                            the grid top, 0.9999 of the bound
%     TiedMinima             grid values whose objective ties the minimum
%     Objective              the search objective at sigma (sum of
%                            largest-component fractions under the attack)
%     Converged              the final solve's flag (analytical: a small
%                            residual; iterative: the recursion's own flag)
%     Residual               the final solve's mean absolute residual of
%                            (I + sigma*A)*Gamma = sigma*A*1
%   out.table keeps every column of the diagnostics (as
%   NEC_domirank_settings.csv, writeWorkbook.m), with bipartite tested by
%   two-colouring and the stored flag kept as symmetricSpectrum;
%   out.display holds the
%   printed values: eigenvalues, sigma and share to four decimals, the
%   objective to three, the residual in exponent form.
%
%   out = TABLEDOMIRANK(R, Folder=folder) also writes
%   <folder>/TableDomiRank.csv, TableDomiRank_display.csv and
%   TableDomiRank.tex (writeTableFiles.m), with the run's DomiRank settings
%   in the comment line; Name=name replaces the file name stem
%   TableDomiRank. out.files holds the three paths (empty without Folder).
%
%   A run without R.metrics.domirankDiagnostics (saved before tracker row
%   31) is the error tableDomirank:missing, and one whose R.net holds no
%   network that matches a row of the diagnostics (name, stations and
%   links) the error tableDomirank:network.
%
% See also DOMIRANKSTATION, STATIONMETRICS, WRITEWORKBOOK, NECNAMES.

arguments
    R (1,1) struct
    opts.Folder (1,1) string = ""
    opts.Name (1,1) string = "TableDomiRank"
end

% The diagnostics that stationMetrics.m tabulates (tracker row 31)
if ~isfield(R, "metrics") || ~isfield(R.metrics, "domirankDiagnostics")
    error("tableDomirank:missing", "The run has no DomiRank diagnostics (tracker row 31).");
end
T = R.metrics.domirankDiagnostics;
% Bipartite from the networks themselves (audit A14): the corridor G and
% the layers S{k}, matched to the rows by name and checked against each
% row's station and link counts; the stored spectral flag is kept
if ~isfield(R, "net") || ~all(isfield(R.net, ["G", "S", "layers"]))
    error("tableDomirank:network", "The run has no networks R.net.G and R.net.S.");
end
nets = [{R.net.G}; R.net.S(:)];
names = ["corridor"; string(R.net.layers.name(:))];
T.symmetricSpectrum = T.bipartite;
for i = 1:height(T)
    j = find(names == string(T.network(i)), 1);
    if isempty(j) || numnodes(nets{j}) ~= T.nStations(i) || ...
            nnz(triu(adjacency(nets{j}) ~= 0, 1)) ~= T.nLinks(i)
        error("tableDomirank:network", "No network of the run matches the diagnostics of %s.", ...
            string(T.network(i)));
    end
    T.bipartite(i) = local_bipartite(nets{j});
end
% As printed: no/yes flags; eigenvalues, sigma and share to four
% decimals; the objective to three; the residual in exponent form
yn = ["no", "yes"];
conv = yn(1 + double(T.converged));
D = table(T.network, string(T.nStations), string(T.nLinks), compose("%.4f", T.lambdaMin), ...
    compose("%.4f", T.lambdaMax), yn(1 + double(T.bipartite)).', compose("%.4f", T.sigma), ...
    compose("%.4f", T.share), string(T.gridIndex), string(T.tiedMinima), compose("%.3f", T.objective), ...
    conv(:), compose("%.1e", T.residual), VariableNames=["Network", "Stations", "Links", ...
    "lambdaMin", "lambdaMax", "Bipartite", "sigma", "Share", "GridIndex", "TiedMinima", ...
    "Objective", "Converged", "Residual"]);
% The comment line of the files: the run's settings, those of the first
% row (the same for every network)
note = sprintf("DomiRank settings (tableDomirank.m): adjacency %s, solver %s, bound %s, search %s", ...
    T.adjacency(1), T.solver(1), T.bound(1), T.search(1));
out = struct("table", T, "display", D, ...
    "files", writeTableFiles(T, D, opts.Folder, opts.Name, note));
end


function tf = local_bipartite(g)
%LOCAL_BIPARTITE  True if graph g has no cycle of odd length.
%   The bipartite double cover of g, with nodes i and i + n for each node
%   i of g and links (i, j + n) and (i + n, j) for each link (i, j), has
%   twice as many connected components as g exactly when every component
%   of g can be coloured with two colours. g is a graph; tf is a logical
%   scalar.
A = adjacency(g) ~= 0;
n = size(A, 1);
[i, j] = find(triu(A));
c = graph([i; i + n], [j + n; j], [], 2 * n);
tf = max([0, conncomp(c)]) == 2 * max([0, conncomp(graph(double(A)))]);
end
