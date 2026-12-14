# NEC_resilience

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25207656.svg)](https://doi.org/10.5281/zenodo.25207656)

MATLAB code and processed data for the analysis of rail resilience in the
US Northeast Corridor megaregion. Fifteen rail systems (one intercity, eight
commuter and six urban) are joined into one network of networks of 1,641
stations. Each system's stations are ranked by six metrics (degree,
closeness, betweenness, ridership-weighted betweenness, efficiency loss and
DomiRank) through two lenses: an isolated lens, which sees the system alone,
and a connected lens, which sees the whole corridor. Stress tests then
remove a system's stations one by one in rank order and restore them, and
score how corridor and local performance fall and recover.

This is the code of the second revision (Rev2) of the article "Megaregional
rail transit planning reveals resilience tradeoffs between local and
corridor-wide priorities" by J. R. Watson, A. Mishra, S. Chatterjee and A.
Ganguly, in revision at *Nature Communications*. `CITATION.cff` says how to
cite the code and the article. Each release of this repository is archived
on Zenodo. Version 2.0.0, the release of the second revision, is
https://doi.org/10.5281/zenodo.25207656;
https://doi.org/10.5281/zenodo.25207655 resolves to the latest version.

## Requirements

- MATLAB R2024b or later; the analysis was run in R2025a on Windows and
  R2024b on Linux.
- The MATLAB products listed in `DEPENDENCIES.md`, computed from the code.
  The Parallel Computing Toolbox runs the stress tests on a pool of workers
  (`cfg.parallel`); without it they run serially.

## Quick start

```matlab
cd path/to/NEC_resilience   % the folder of this file
NEC_main                 % one run of the Rev2 analysis, with its tables and figures
NEC_runTests             % the unit tests (a few minutes)
```

`NEC_main.m` runs the steps of the analysis in order, one section each,
and saves the run to `results/`. With the Rev2 settings and 100 random
tie-breaking permutations it takes about 6 hours on a 12-core workstation;
the Rev1 settings take 30 to 40 minutes.

## What runs what

| Entry point | Does |
| --- | --- |
| `NEC_main.m` | One configuration through every step, then its tables and figures |
| `NEC_runExperiments.m` | The configurations of `config/experiments.csv`, one after another, resumably: `NEC_runExperiments(Set="rev2")` runs the 35 configurations of the analysis |
| `NEC_runTests.m` | The test suites: `"unit"` (default), `"regression"` (against the Rev1 reference outputs and saved runs, which are not part of the release) or `"all"` |
| `NEC_release.m` | Builds this release from a commit, with its checks (for the maintainers) |

Every step is a function of the configuration and of the run state `R`:
`loadNetwork` → `buildRepresentation` → `tripDemand` → `stationMetrics` →
`rankStations` → `runStressTests` → `resilienceScores` → `compareLenses`,
called in this order by `runPipeline` and saved by `saveRun`. Tables and
figures are drawn from saved runs only (`makeOutputs`;
`makeConfigurationOutputs` for a set of runs from `runSet`; and
`makeDisplayItems` for the figures and tables of the Rev2 manuscript and
Supplement, the figures at Nature's print sizes).

## From the code to the article's numbers

Every number, figure and table of the article is computed from saved runs,
in four steps:

1. **Runs.** `NEC_runExperiments(Set="rev2")` runs the 35 configurations of
   the analysis (`config/experiments.csv`) and saves each to
   `results/rev2/<id>/` with its configuration and a manifest. A
   whole-station configuration takes about 6 hours on a 12-core
   workstation; the article's runs were made as cluster jobs.
2. **Figures and tables.** `makeDisplayItems("results/rev2",
   Folder="results/rev2_display")` draws the display items of the main text
   and the Supplement from those runs and lists them in `items.csv`
   (number, title, drawing function, runs and files).
3. **Numbers in the text.** `config/registry.csv` lists every number that
   the main text, the Supplement and the response to the reviewers quote:
   where it is quoted, the expression that computes it from the runs, and
   its printed format. `writeRegistry("rev2", registrySourcesRev2(),
   Folder="results/registry")` evaluates them. The values of the article
   are in `registry/registry_rev2.csv`, at full precision, and
   `registry/registry_rev2.tex`, as the LaTeX macros the manuscript reads.
   They were frozen on 10 November 2026; `config/registryAmendments.csv`
   logs each quantity added or changed since. The values of the first
   revision that the registry sets beside those of the second need a run
   saved with the `rev1` preset (`registrySourcesRev2(Rev1=<folder>)`).
4. **Supplementary Data.** `supplementaryData()` writes Supplementary Data
   1 to 3 (the graph corrections, the ridership harmonization record and
   the system-level results) as workbooks.

The header of `registry/registry_rev2.tex` and the manifests of saved runs
name git commits. These are commits of the authors' development
repository, of which this repository holds the release as a single commit.
The article's runs were computed at that repository's tag `rev2-freeze`;
since then the files of `network/`, `demand/`, `metrics/` and `stress/`
have changed in comments only.

## Configurations

`necConfig` returns every setting of a run. Two presets fix them all:

- `necConfig("rev1")` reproduces the analysis of the first revision on its
  graph (21 June 2026) bit for bit.
- `necConfig("rev2")` is the revised analysis: the graph of 4 November 2026,
  stations represented by a platform-expanded graph with a transfer penalty
  τ, segment-length weights, ties broken at random over 100 seeded
  permutations, DomiRank on binary adjacency, and three performance
  measures (network efficiency, giant component and demand-weighted
  accessibility) in every run.

Any setting can be overridden by name, e.g. `necConfig("rev2", "tau", 2)`.
`config/experiments.csv` lists the configurations of the analysis: the τ
sweep, the complete-overlap ridership bound, layer-only removal, weighted
DomiRank and the 22 gravity models.

## Folders

| Folder | Holds |
| --- | --- |
| (root) | Entry points and `necPaths.m`, which puts the code folders on the path |
| `config/` | Settings (`necConfig`), labels (`necNames`), the experiment table, the numbers registry, the release rules |
| `pipeline/` | The sequence of steps, run storage and run sets |
| `network/` | The station graph, its 15 layers, ridership and the platform-expanded graph |
| `demand/` | Trip demand (doubly constrained gravity model) |
| `metrics/` | The six station metrics and the station orders |
| `stress/` | Removal-and-restoration sequences and performance measures |
| `scores/` | Resilience scores and the comparison of the two lenses |
| `outputs/` | Tables, figures, workbooks and the numbers registry, from saved runs; `outputs/inspection/` holds figures that inspect the Rev2 analysis |
| `plotting/` | Drawing helpers |
| `provenance/` | The scripts that built the graph versions in `data/` (not on the analysis path) |
| `external/DomiRank/` | A MATLAB translation of the DomiRank package (see Third-party code) |
| `tests/` | The test suites run by `NEC_runTests.m`; `tests/fixtures/` holds the first revision's gravity sweep, against which the gravity model is tested |
| `data/` | Processed data (see `data/LICENSE.md`) |
| `registry/` | The frozen numbers of the article: values and LaTeX macros |
| `docs/` | `DECISIONS.md`: the design decisions (D1 ...) and work items ("tracker row N") that code comments cite |
| `results/` | Written by the runs; empty in the release |

## Data

`data/` holds the station graphs (`BosWash_graph_*.mat`; the Rev2 analysis
uses that of 4 November 2026, the first revision that of 21 June 2026), the
platform-expanded graph at τ = 0, the edge tables of the 15 systems, the
station ridership harmonization tables and the first revision's
gravity-sweep tables. The sources and the processing are described in the
article's Supplementary Information.

## Reproducibility

Random tie-breaking draws every permutation from its own substream of a
seeded generator, and each saved run keeps its configuration, the git
commit, the MATLAB release and the SHA-256 of its inputs and outputs in
`manifest.json`. The tests compare the code with the first revision's
outputs bit for bit under the Rev1 settings. Results computed on another
platform or MATLAB release agree with these up to floating-point round-off:
in the checks made, the station orders were identical and the relative
differences below 10⁻¹¹.

## Third-party code

| Component | Files | Terms |
| --- | --- | --- |
| DomiRank, MATLAB translation of the Python package by M. Engsig (Engsig et al. 2024, *Nature Communications* 15:56) | `external/DomiRank/` | CC BY 4.0, the licence of the authors' archived code; see `external/DomiRank/NOTICE.md` |
| Alluvial flow diagram, A. Carmeli, The MathWorks (File Exchange 66746), modified | `plotting/alluvialflow.m` | `plotting/alluvialflow_LICENSE.txt` |
| Fan chart, A. Deoras, The MathWorks (File Exchange 48006), modified | `plotting/fanChart.m` | `plotting/fanChart_LICENSE.txt` |

## Licence

The code is licensed under the GNU General Public License, version 3 only
(GPL-3.0-only; `LICENSE`); the processed data in `data/` under the Creative
Commons Attribution 4.0 International licence (`data/LICENSE.md`). The
third-party files keep their own terms, listed above.
