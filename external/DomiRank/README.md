# DomiRank Centrality for MATLAB

A MATLAB implementation of DomiRank Centrality based on the reference Python repository accompanying:

> Engsig, M., Tejedor, A., Moreno, Y., Foufoula-Georgiou, E., & Kasmi, C. (2024). DomiRank Centrality reveals structural fragility of complex networks via node dominance. *Nature Communications, 15*, 56. https://doi.org/10.1038/s41467-023-44257-0

The implementation accepts MATLAB `graph`, `digraph`, dense adjacency matrices, and sparse adjacency matrices. Sparse matrices are retained throughout the centrality calculations.

## Installation

Add the repository root to the MATLAB path:

```matlab
addpath("path/to/DomiRank-MATLAB");
```

The functions are in the `domirank` package and are called with the `domirank.` prefix.

## Package contents

- `+domirank/`: centrality, spectral search, attack simulation, and graph utilities
- `examples/demo_domirank.m`: end-to-end example using the bundled crime network
- `tests/test_domirank.m`: MATLAB unit tests
- `tests/python_reference.csv`: fixed-sigma outputs from the uploaded Python code
- `TRANSLATION_NOTES.md`: algorithm mapping and deliberate implementation differences
- `VALIDATION.md` and `validation_results.json`: numerical cross-checks and exact values

## Basic use

```matlab
G = graph([1 1 2 3 4], [2 3 3 4 5]);
A = adjacency(G);

% Choose sigma directly.
[converged, scores, info] = domirank.domirank(A, ...
    "Sigma", 0.2, ...
    "Analytical", true);

% Rank nodes from highest to lowest DomiRank.
attackOrder = domirank.generate_attack(scores);
```

For the paper's normalized competition parameter, define

```matlab
lambdaMin = domirank.find_eigenvalue(A);
sigmaMax = 1 / (-lambdaMin);
eta = 0.75;                     % normalized competition in (0,1)
sigma = eta * sigmaMax;
[~, scores] = domirank.domirank(A, "Sigma", sigma);
```

## Automatic search for optimal sigma

```matlab
[sigmaStar, objective, searchInfo] = domirank.optimal_sigma(A, ...
    "IterationNo", 100, ...
    "Sampling", 0, ...          % automatic: every node for N<100, ~1% otherwise
    "UseParallel", false);

[~, scores] = domirank.domirank(A, "Sigma", sigmaStar);
```

`searchInfo.sigmaGrid` contains the searched values. `objective` contains the attack-curve objective at each value. The final tied minimum is selected, matching the Python repository's tie convention. MATLAB uses `linspace` to construct exactly `IterationNo + 1` candidates; this avoids the occasional floating-point endpoint/length variation of NumPy `arange`. The default `"Objective", "sum"` reproduces the Python code's sampled-curve sum; `"Objective", "auc"` uses trapezoidal integration against the actual fraction removed.

## Analytical and iterative methods

The analytical method solves the sparse linear system

\[
(I + \sigma A)\Gamma = \sigma\theta A\mathbf{1},
\]

using MATLAB's sparse backslash operator. It does **not** form a matrix inverse.

The iterative method applies the explicit Euler recursion

\[
\Gamma(t+\Delta t)=\Gamma(t)+\left[\sigma A(\theta\mathbf{1}-\Gamma(t))-\Gamma(t)\right]\Delta t.
\]

Example:

```matlab
[converged, scores, info] = domirank.domirank(A, ...
    "Sigma", sigma, ...
    "Analytical", false, ...
    "Dt", 0.05, ...
    "Epsilon", 1e-7, ...
    "MaxIter", 10000);
```

For large or high-degree networks, reduce `Dt` if the explicit iteration oscillates or diverges. The analytical method is generally preferable when the sparse linear solve is feasible.

## Network attacks

```matlab
attackOrder = domirank.generate_attack(scores);
[lcc, links, fractionRemoved, attackInfo] = ...
    domirank.network_attack_sampled(A, attackOrder, ...
        "Sampling", 1, ...
        "IncludeFinal", true);

plot(fractionRemoved, lcc, "LineWidth", 1.5);
xlabel("Fraction of nodes removed");
ylabel("Relative largest connected component");
```

The corrected attack routine tracks an explicit active-node mask. This avoids treating removed, zeroed rows as surviving isolated nodes. Set `"LegacyPythonMode", true` to reproduce the reference repository's sampling and zero-padding behavior as closely as practical.

## Function map

| Python repository | MATLAB package |
|---|---|
| `domirank()` | `domirank.domirank()` |
| `find_eigenvalue()` | `domirank.find_eigenvalue()` |
| `optimal_sigma()` | `domirank.optimal_sigma()` |
| `generate_attack()` | `domirank.generate_attack()` |
| `network_attack_sampled()` | `domirank.network_attack_sampled()` |
| `get_component_size()` | `domirank.get_component_size()` |
| `get_largest_component()` | `domirank.get_largest_component()` |
| `get_link_size()` | `domirank.get_link_size()` |
| `remove_node()` | `domirank.remove_node()` |
| `relabel_nodes()` | `domirank.relabel_nodes()` |

## Important differences from the Python repository

1. **Correct spectral bound by default.** The paper defines the convergence interval using the minimum (most negative) adjacency eigenvalue, `lambdaMin`. The uploaded Python code instead computes the largest-real eigenvalue and negates it. These coincide for bipartite undirected graphs but not generally. `domirank.find_eigenvalue` therefore computes `lambdaMin` by default. Set `"LegacyPythonMode", true` to reproduce the Python behavior.

2. **Corrected attack sampling.** The Python routine preallocates more entries than it fills, leaves terminal zeros, and represents removed nodes by zeroing rows/columns while retaining them as isolated vertices. The default MATLAB implementation uses an active-node mask, returns only evaluated states, and can include the fully removed state.

3. **One-based indexing.** MATLAB attack orders contain node indices `1:N`; Python uses `0:(N-1)` after relabeling.

4. **Parallel search is optional.** `optimal_sigma(..., "UseParallel", true)` uses `parfor` only when Parallel Computing Toolbox is available. Serial execution requires no optional toolbox.

5. **Directed graphs.** The paper's simple convergence bound assumes a real symmetric adjacency matrix. Centrality can still be evaluated algebraically for a supplied `sigma` on a directed graph, but automatic spectral-bound and optimal-`sigma` search are disabled unless the adjacency matrix is symmetric. Weak connectivity is the default for directed attack curves.

6. **Weighted graphs.** Nonnegative weighted adjacency matrices are supported directly. The paper and reference examples primarily use unweighted networks. Negative weights are rejected by default because the dominance interpretation and convergence interval no longer follow directly.

7. **Exposed `theta` parameter.** The uploaded Python functions implicitly fix the domination threshold at `theta = 1`. The MATLAB implementation exposes it as the `"Theta"` name-value option; scores scale linearly with `theta` for fixed `sigma`.

8. **Stricter convergence reporting.** The Python iterative routine returns success after exhausting `maxIter` unless its signed-update heuristic detects divergence. MATLAB returns `converged = false` when the iteration limit is reached, checks non-finite/oversized iterates, and reports the final linear-system residual in `info`. Analytical solves are also residual-checked.

## Tests

Run:

```matlab
results = runtests("tests");
table(results)
```

The tests include fixed values generated from the uploaded Python repository for a five-node path, analytical-versus-iterative agreement, spectral-bound checks, attack ordering, and corrected attack-curve behavior. See [`VALIDATION.md`](VALIDATION.md) for the numerical cross-checks performed during translation and `validation_results.json` for the corresponding machine-readable values.

## Demonstration

Run:

```matlab
run("examples/demo_domirank.m")
```

The demonstration reads the included `Crime_Gcc.txt` edge list, searches a reduced sigma grid for speed, computes DomiRank, and plots the sigma objective and attack curve.

## Dependencies and compatibility

- MATLAB R2020b or later is recommended.
- Core centrality calculations use base MATLAB sparse linear algebra.
- `graph`, `digraph`, `conncomp`, and `subgraph` are base MATLAB graph functions.
- Parallel Computing Toolbox is optional.

No MATLAB or GNU Octave runtime was available in the translation environment. The implementation was therefore validated by formula-level numerical comparison against the uploaded Python repository and by static review, but the included MATLAB test suite should be run in the target MATLAB release.

## Source and licensing note

The uploaded Python archive contains no explicit `LICENSE` file. This MATLAB translation cites and attributes the reference implementation and paper, but it cannot grant rights that were not granted by the upstream repository. Confirm licensing or obtain permission from the upstream author before public redistribution.
