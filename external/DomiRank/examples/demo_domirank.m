%% DomiRank Centrality demonstration
% End-to-end example of the package on the bundled crime network. The
% script reads the edge list Networks/Crime_Gcc.txt (754 nodes, 2127
% edges) into a graph, searches 21 values of sigma for the most
% destructive attack (domirank.optimal_sigma with IterationNo 20, a
% reduced grid for speed), computes DomiRank at the chosen sigma, attacks
% the network in descending score order (domirank.network_attack_sampled)
% and prints the network's size, lambda_min and sigma*. It opens two
% figures, the search objective and the attack curves, and writes no
% files.
%
% Run it with run("examples/demo_domirank.m") from the DomiRank folder, or
% with its full path from any folder. It adds the DomiRank folder (the
% parent of examples/, which holds +domirank) to the MATLAB path and
% leaves it there; its variables stay in the workspace.

% The DomiRank folder, parent of this file's folder, goes on the path.
thisFile = mfilename('fullpath');
repoRoot = fileparts(fileparts(thisFile));
addpath(repoRoot);

% The crime network: a space-delimited edge list, one edge per row.
edgeFile = fullfile(repoRoot, 'Networks', 'Crime_Gcc.txt');
T = readtable(edgeFile, 'FileType', 'text', ...
    'Delimiter', ' ', 'MultipleDelimsAsOne', true, ...
    'ReadVariableNames', false);
source = T{:,1};
target = T{:,2};
G = graph(source, target);
A = adjacency(G);

fprintf('Crime network: %d nodes, %d edges.\n', numnodes(G), numedges(G));

% Reduced grid for a quick demonstration; use 100 for paper-style search.
[sigmaStar, objective, searchInfo] = domirank.optimal_sigma(A, ...
    'IterationNo', 20, ...
    'Sampling', 0, ...
    'Analytical', true, ...
    'UseParallel', false);

% DomiRank at sigma*, its attack order and the curves of that attack.
[converged, scores, centralityInfo] = domirank.domirank(A, ...
    'Sigma', sigmaStar, ...
    'Analytical', true);
assert(converged, centralityInfo.message);

attackOrder = domirank.generate_attack(scores);
[lcc, links, fractionRemoved] = domirank.network_attack_sampled(A, ...
    attackOrder, 'Sampling', 0, 'IncludeFinal', true);

% The spectral bound and the chosen sigma.
fprintf('lambda_min = %.8g\n', searchInfo.lambdaMin);
fprintf('sigma* = %.8g (normalized fraction %.6f)\n', ...
    sigmaStar, searchInfo.sigmaFraction);

% The search objective against sigma times -lambda_min, and the attack curves.
figure('Name', 'DomiRank optimal sigma');
plot(searchInfo.sigmaGrid .* (-searchInfo.lambdaMin), objective, '-o');
xlabel('\sigma(-\lambda_{min})');
ylabel('Sampled LCC objective');
grid on;

figure('Name', 'DomiRank attack');
plot(fractionRemoved, lcc, 'LineWidth', 1.5);
hold on;
plot(fractionRemoved, links, '--', 'LineWidth', 1.2);
xlabel('Fraction of nodes removed');
ylabel('Relative quantity');
legend('Largest connected component', 'Adjacency mass', 'Location', 'best');
grid on;
