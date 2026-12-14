# Translation notes

## Scope

The uploaded archive was treated as the reference snapshot. Its SHA-256 digest is:

```text
ea2f9b1b8c37d2edbe9bcdd14bcf807d73463787aff0a0981e16d1001d31c4d3  DomiRank-main.zip
```

The translated Python modules were primarily:

```text
87a6dacef15655d893196e9017c33d0a0db32b3394c04a41ed28218f28d7f198  src/domirank.py
088de9b0b7af27939866ff9964548de13ba475618a80cda210e46918961d8e05  src/utils/NetworkUtils.py
```

The MATLAB package covers the full functional scope of those modules: analytical and recursive DomiRank calculation, spectral-bound estimation, optimal-competition search, attack-order generation, sampled component/link deterioration, node removal, largest-component extraction, and node relabeling support.

## Public-implementation search

A web search conducted on 15 July 2026 found the official Python repository, its open NetworkX pull request, and papers that used MATLAB for unrelated network methods. It did not identify a public MATLAB implementation of DomiRank Centrality on GitHub, MATLAB Central, or the paper/repository pages. This is a best-effort search result, not proof that no unpublished or poorly indexed implementation exists.

## Algorithm mapping

The paper defines DomiRank as the stationary solution of

\[
\frac{d\Gamma}{dt}=\alpha A(\theta\mathbf{1}-\Gamma)-\beta\Gamma,
\qquad \sigma=\alpha/\beta.
\]

At stationarity,

\[
(I+\sigma A)\Gamma=\sigma\theta A\mathbf{1}.
\]

The MATLAB analytical implementation uses sparse backslash:

```matlab
Gamma = (speye(N) + sigma*A) \ (sigma*theta*(A*ones(N,1)));
```

This is algebraically equivalent to SciPy's `spsolve` call and avoids forming an explicit inverse.

The recursive implementation uses the same explicit Euler update as the paper and Python code. Its convergence condition is expressed directly as the paper's mean L1 update criterion:

```matlab
norm(delta, 1) / N < dt * epsilon
```

## Deliberate corrections and compatibility options

### 1. Spectral boundary

For a symmetric adjacency matrix, the paper states that the convergence boundary is

\[
0<\sigma<\frac{1}{-\lambda_{\min}(A)},
\]

where `lambda_min` is the most negative adjacency eigenvalue.

The uploaded Python helper executes the equivalent of:

```python
lambda_max = eigs(A, which="LR")
return -lambda_max
```

This is equal to `lambda_min` for bipartite undirected graphs, whose spectra are symmetric about zero, but not for a general undirected graph. For example, `K4` has eigenvalues `{3,-1,-1,-1}`: the paper's boundary uses `-1`, whereas the Python helper returns `-3`.

The MATLAB implementation computes the true minimum eigenvalue by default. `LegacyPythonMode=true` reproduces the Python helper.

### 2. Attack-curve bookkeeping

The Python routine:

- preallocates `floor(N/sampling)+1` positions;
- may fill fewer positions, leaving zero padding;
- never evaluates the completely removed network;
- zeroes matrix rows and columns but leaves removed vertices in the matrix.

The corrected MATLAB mode tracks an explicit active-node mask, evaluates only real sample states, and optionally includes the fully removed state. `LegacyPythonMode=true` preserves the Python schedule and padded output for reproduction work.

### 3. Indexing

Python attack indices are zero-based after relabeling. MATLAB indices are one-based. All MATLAB public functions therefore use `1:N` indices.

### 4. Domination threshold (`theta`)

The paper includes the threshold/rescaling parameter `theta`, while the uploaded Python implementation fixes it implicitly at one. MATLAB exposes it through the `Theta` option. For fixed `sigma`, changing `theta` scales the DomiRank vector linearly and does not change the ranking unless numerical ties are involved.

### 5. Directed networks

The linear system can be evaluated for a directed adjacency matrix when the user supplies `sigma`. However, the scalar spectral interval used in the paper assumes a real symmetric matrix. Automatic sigma search therefore rejects directed/non-symmetric matrices rather than silently applying an unjustified bound.

### 6. Sigma-grid construction

The Python implementation uses `numpy.arange` with a floating-point step. Depending on rounding, this can produce a variable endpoint or candidate count. MATLAB uses `linspace` to generate exactly `IterationNo + 1` candidates over the same interval.

### 7. Parallelism

Python creates one process per sigma value. That can oversubscribe systems for the default 101 candidates. The MATLAB implementation uses serial execution by default and optional `parfor`, which delegates scheduling to MATLAB's parallel pool.

### 8. Convergence status and diagnostics

The uploaded iterative function returns `True` after reaching `maxIter` unless its three-check signed-update heuristic has already returned `False`. MATLAB instead treats exhaustion of `MaxIter` as non-convergence, detects non-finite or extremely large iterates, uses update norms for the divergence diagnostic, and reports the stationary-equation residual. The analytical solve is likewise checked rather than unconditionally marked successful.

## Validation performed

The following checks were performed outside MATLAB:

1. Fixed-sigma analytical values were generated directly with the uploaded Python code and stored in `tests/python_reference.csv`.
2. The path-graph test at `sigma=0.2` has the reference vector

   ```text
   [0.1363636363636364,
    0.3181818181818182,
    0.2727272727272727,
    0.3181818181818182,
    0.1363636363636364]
   ```

3. The MATLAB formula was independently reproduced with NumPy/SciPy and agrees to floating-point precision.
4. The corrected spectral behavior was checked on bipartite and non-bipartite graphs.
5. Attack-order tie behavior and active-mask component curves were checked independently.
6. MATLAB unit tests implementing these checks are included in `tests/test_domirank.m`.

A MATLAB or GNU Octave executable was not available in the construction environment. Consequently, the package has not been parsed or executed by a MATLAB runtime here. The included test suite should be run before research use, especially if using a MATLAB release older than R2020b.

## Remaining limitations

- The default optimal-sigma search is computationally expensive because each candidate requires a centrality computation and an attack simulation.
- The attack simulation rebuilds a graph at sampled stages. It is faithful and clear, but specialized decremental-connectivity algorithms could be faster for very large networks.
- Explicit Euler convergence depends on `Dt`; high-degree networks may require a smaller step.
- Negative edge weights are disabled because the paper's dominance interpretation and convergence bound do not transfer directly.
- The upstream archive has no explicit license, creating uncertainty for public redistribution of derivative code.
