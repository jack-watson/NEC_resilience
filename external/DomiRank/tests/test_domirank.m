function tests = test_domirank
%TEST_DOMIRANK  Unit tests of the DomiRank package (+domirank).
%
%   TESTS = TEST_DOMIRANK returns the 16 function-based tests of this file
%   (functiontests). Run them with runtests("tests") from the DomiRank
%   folder, or with runtests and the full path of this file. They check:
%     - analytical scores on a five-node path against the Python values in
%       tests/python_reference.csv (sigma 0.1, 0.2 and 0.4);
%     - agreement of the iterative and analytical calculations;
%     - the spectral bound and its legacy form, on a path and on K4;
%     - the attack order and its ties, the corrected and legacy attack
%       curves, the active-mask utilities, node removal from a matrix and
%       the largest component of a graph;
%     - graph and matrix inputs, Theta rescaling, weighted and directed
%       inputs, rejection of a directed network by the sigma search and
%       the output sizes of domirank.optimal_sigma.
%   The tests build small graphs and read only tests/python_reference.csv.
%   setupOnce adds the DomiRank folder to the MATLAB path and leaves it
%   there.
%
%   See also domirank.domirank, domirank.find_eigenvalue,
%   domirank.optimal_sigma, domirank.network_attack_sampled.
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
%SETUPONCE  Put the DomiRank folder on the path and record it in TestData.
%   The folder, the parent of tests/, is stored in
%   testCase.TestData.repoRoot. The path is not restored after the tests.
thisFile = mfilename('fullpath');
repoRoot = fileparts(fileparts(thisFile));
addpath(repoRoot);
testCase.TestData.repoRoot = repoRoot;
end

function testPythonReferencePath5(testCase)
%TESTPYTHONREFERENCEPATH5  Five-node path: the scores of the Python code.
%   At each sigma of tests/python_reference.csv the analytical solve
%   converges and matches the stored scores within 1e-12.
A = adjacency(path_graph(5));
referenceFile = fullfile(testCase.TestData.repoRoot, ...
    'tests', 'python_reference.csv');
reference = readtable(referenceFile);
sigmaValues = unique(reference.sigma, 'stable');
for sigma = sigmaValues.'
    rows = reference.sigma == sigma;
    expectedRows = sortrows(reference(rows,:), 'node');
    [converged, scores, info] = domirank.domirank(A, ...
        'Sigma', sigma, 'Analytical', true);
    verifyTrue(testCase, converged, info.message);
    verifyEqual(testCase, scores, expectedRows.score, 'AbsTol', 1e-12);
end
end

function testAnalyticalIterativeAgreement(testCase)
%TESTANALYTICALITERATIVEAGREEMENT  The Euler recursion reaches the solve.
%   Seven-node path, sigma 0.2: the recursion (Dt 0.02, Epsilon 1e-9)
%   converges and agrees with the analytical scores within 2e-7.
A = adjacency(path_graph(7));
sigma = 0.2;
[~, analytical] = domirank.domirank(A, ...
    'Sigma', sigma, 'Analytical', true);
[converged, iterative, info] = domirank.domirank(A, ...
    'Sigma', sigma, 'Analytical', false, ...
    'Dt', 0.02, 'Epsilon', 1e-9, 'MaxIter', 20000, 'CheckStep', 10);
verifyTrue(testCase, converged, info.message);
verifyEqual(testCase, iterative, analytical, 'AbsTol', 2e-7);
end

function testSpectralBoundaryPath5(testCase)
%TESTSPECTRALBOUNDARYPATH5  Bipartite path: lambdaMin equals -lambdaMax.
%   Both modes of find_eigenvalue give -sqrt(3) on the five-node path.
A = adjacency(path_graph(5));
lambdaMin = domirank.find_eigenvalue(A);
verifyEqual(testCase, lambdaMin, -sqrt(3), 'AbsTol', 1e-12);
legacy = domirank.find_eigenvalue(A, 'LegacyPythonMode', true);
verifyEqual(testCase, legacy, -sqrt(3), 'AbsTol', 1e-12);
end

function testSpectralCorrectionNonBipartite(testCase)
%TESTSPECTRALCORRECTIONNONBIPARTITE  K4: lambdaMin -1, legacy -lambdaMax -3.
A = adjacency(complete_graph(4));
lambdaMin = domirank.find_eigenvalue(A);
legacy = domirank.find_eigenvalue(A, 'LegacyPythonMode', true);
verifyEqual(testCase, lambdaMin, -1, 'AbsTol', 1e-12);
verifyEqual(testCase, legacy, -3, 'AbsTol', 1e-12);
end

function testAttackTieBreak(testCase)
%TESTATTACKTIEBREAK  Descending scores; ties by ascending node index.
attack = domirank.generate_attack([2; 5; 5; 1]);
verifyEqual(testCase, attack, [2; 3; 1; 4]);
end

function testCorrectedAttackCurve(testCase)
%TESTCORRECTEDATTACKCURVE  Corrected attack on a four-node path.
%   Order [2 3 1 4], one removal per stage: stages after 0 to 4 removals
%   and the relative largest component [1 0.5 0.25 0.25 0].
A = adjacency(path_graph(4));
attack = [2; 3; 1; 4];
[lcc, ~, fraction, info] = domirank.network_attack_sampled(A, attack, ...
    'Sampling', 1, 'IncludeFinal', true);
verifyEqual(testCase, fraction, (0:4)'/4, 'AbsTol', 0);
verifyEqual(testCase, info.sampleCounts, (0:4)');
verifyEqual(testCase, lcc, [1; 0.5; 0.25; 0.25; 0], 'AbsTol', 1e-12);
end

function testGraphAndMatrixInputsAgree(testCase)
%TESTGRAPHANDMATRIXINPUTSAGREE  A graph and its adjacency give equal scores.
%   Six-node cycle, sigma 0.2, within 1e-12.
G = cycle_graph(6);
A = adjacency(G);
[~, xGraph] = domirank.domirank(G, 'Sigma', 0.2);
[~, xMatrix] = domirank.domirank(A, 'Sigma', 0.2);
verifyEqual(testCase, xGraph, xMatrix, 'AbsTol', 1e-12);
end


function testThetaRescaling(testCase)
%TESTTHETARESCALING  Scores scale linearly with Theta (five-node path).
A = adjacency(path_graph(5));
[~, x1] = domirank.domirank(A, 'Sigma', 0.2, 'Theta', 1);
[~, x3] = domirank.domirank(A, 'Sigma', 0.2, 'Theta', 3);
verifyEqual(testCase, x3, 3*x1, 'AbsTol', 1e-12);
end

function testWeightedGraph(testCase)
%TESTWEIGHTEDGRAPH  Weighted matrix: scores solve the stationary equation.
A = sparse([0 2 0; 2 0 1; 0 1 0]);
sigma = 0.1;
expected = (speye(3) + sigma*A) \ (sigma*(A*ones(3,1)));
[converged, scores] = domirank.domirank(A, 'Sigma', sigma);
verifyTrue(testCase, converged);
verifyEqual(testCase, scores, expected, 'AbsTol', 1e-12);
end

function testDirectedSuppliedSigma(testCase)
%TESTDIRECTEDSUPPLIEDSIGMA  Directed 3-cycle, sigma given: the exact solve.
A = sparse([0 1 0; 0 0 1; 1 0 0]);
sigma = 0.2;
expected = (speye(3) + sigma*A) \ (sigma*(A*ones(3,1)));
[converged, scores] = domirank.domirank(A, ...
    'Sigma', sigma, 'Directed', true);
verifyTrue(testCase, converged);
verifyEqual(testCase, scores, expected, 'AbsTol', 1e-12);
end

function testLegacyPythonAttackCurve(testCase)
%TESTLEGACYPYTHONATTACKCURVE  Legacy mode: Python schedule, zero padding.
%   Four-node path, order [2 3 1 4]: three of five entries are evaluated
%   and FRACTION is linspace(0,1,5).
A = adjacency(path_graph(4));
attack = [2; 3; 1; 4];
[lcc, links, fraction, info] = domirank.network_attack_sampled(A, attack, ...
    'Sampling', 1, 'LegacyPythonMode', true);
verifyEqual(testCase, lcc, [1; 0.5; 0.25; 0; 0], 'AbsTol', 1e-12);
verifyEqual(testCase, links, [1; 1/3; 0; 0; 0], 'AbsTol', 1e-12);
verifyEqual(testCase, fraction, linspace(0,1,5).');
verifyEqual(testCase, info.filledEntries, 3);
end

function testActiveMaskUtilities(testCase)
%TESTACTIVEMASKUTILITIES  Component size and link mass of a masked path.
A = adjacency(path_graph(4));
active = [true; false; true; true];
componentSize = domirank.get_component_size(A, 'ActiveMask', active);
linkMass = domirank.get_link_size(A, 'ActiveMask', active);
verifyEqual(testCase, componentSize, 2);
verifyEqual(testCase, linkMass, 2); % one undirected surviving edge, counted twice
end

function testRemoveNodeMatrix(testCase)
%TESTREMOVENODEMATRIX  Matrix input: removed rows and columns are zero.
A = adjacency(path_graph(4));
B = domirank.remove_node(A, [2 4]);
verifyEqual(testCase, full(B(2,:)), zeros(1,4));
verifyEqual(testCase, full(B(:,2)), zeros(4,1));
verifyEqual(testCase, full(B(4,:)), zeros(1,4));
verifyEqual(testCase, full(B(:,4)), zeros(4,1));
end

function testLargestComponent(testCase)
%TESTLARGESTCOMPONENT  Largest of three components of a six-node graph.
G = graph([1 2 4], [2 3 5], [], 6);
[H, nodes] = domirank.get_largest_component(G);
verifyEqual(testCase, sort(nodes), [1; 2; 3]);
verifyEqual(testCase, numnodes(H), 3);
end

function testDirectedAutomaticSigmaRejected(testCase)
%TESTDIRECTEDAUTOMATICSIGMAREJECTED  The sigma search rejects directed input.
%   A directed 3-cycle raises domirank:DirectedOptimalSigma.
A = sparse([0 1 0; 0 0 1; 1 0 0]);
verifyError(testCase, @() domirank.optimal_sigma(A), ...
    'domirank:DirectedOptimalSigma');
end

function testOptimalSigmaOutputShape(testCase)
%TESTOPTIMALSIGMAOUTPUTSHAPE  Output sizes and range of the sigma search.
%   Seven-node path, IterationNo 5: six grid values, and SIGMASTAR between
%   the first sigma and the top of the grid.
A = adjacency(path_graph(7));
[sigmaStar, objective, info] = domirank.optimal_sigma(A, ...
    'IterationNo', 5, 'Sampling', 1, 'UseParallel', false);
verifySize(testCase, objective, [6 1]);
verifySize(testCase, info.sigmaGrid, [6 1]);
verifyGreaterThanOrEqual(testCase, sigmaStar, info.sigmaGrid(1));
verifyLessThanOrEqual(testCase, sigmaStar, info.sigmaUpper);
end

function G = path_graph(n)
%PATH_GRAPH  Path graph on N nodes (for N <= 1, N nodes and no edges).
if n <= 1
    G = graph([], [], [], n);
else
    G = graph(1:n-1, 2:n);
end
end

function G = cycle_graph(n)
%CYCLE_GRAPH  Cycle graph on N nodes.
G = graph(1:n, [2:n 1]);
end

function G = complete_graph(n)
%COMPLETE_GRAPH  Complete graph on N nodes.
[i,j] = find(triu(ones(n),1));
G = graph(i,j);
end
