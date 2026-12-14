# Validation report

This report records checks performed while translating the uploaded Python repository. These are **cross-language formula and reference-code checks**, not execution of the MATLAB files: no MATLAB or GNU Octave runtime was available in the construction environment.

## Fixed-sigma analytical calculation

For a five-node path, the uploaded Python `domirank(..., analytical=True)` output was compared with an independent SciPy sparse solve of

```text
(I + sigma A) Gamma = sigma A 1.
```

The maximum absolute difference was zero at `sigma = 0.1`, `0.2`, and `0.4` in the validation run. The resulting values are stored in `tests/python_reference.csv` and exercised by the MATLAB test suite.

## Iterative calculation

On a seven-node path at `sigma = 0.2`, `dt = 0.02`, and `epsilon = 1e-9`, the uploaded Python Euler calculation reported convergence. Its maximum absolute difference from the analytical solution was `2.151e-09`.

## Spectral-bound correction

For `K4`, the adjacency spectrum is `{3, -1, -1, -1}`. The paper's convergence interval therefore uses `lambda_min = -1`; the uploaded Python helper returns `-lambda_max = -3`. Both modes are available in MATLAB, with the paper-consistent minimum eigenvalue as the default.

For the bundled crime network:

- nodes: `754`
- undirected edges: `2127`
- minimum eigenvalue: `-5.41792279855`
- uploaded-helper value, `-lambda_max`: `-18.0658069417`
- absolute ratio between those bounds: `3.334453`

This confirms that the two spectral quantities are not interchangeable on the repository's own example network.

## Linear-system residual

At a test value equal to half of the paper-consistent convergence limit on the crime network, the mean L1 residual of the sparse linear solve was `7.419e-17`.

## Attack bookkeeping

For a four-node path attacked in order `[2, 3, 1, 4]` in MATLAB indexing, the corrected relative largest-component curve is:

```text
[1, 0.5, 0.25, 0.25, 0]
```

The uploaded Python routine instead returns a longer preallocated vector with unevaluated zero padding. MATLAB provides corrected and legacy-compatible modes.

## Static review

All MATLAB source, example, and test files were checked for balanced function/control blocks. Examples were also reviewed for MATLAB-specific graph-adjacency behavior. The included `tests/test_domirank.m` remains the authoritative runtime test and should be run in the target MATLAB release before research use.
