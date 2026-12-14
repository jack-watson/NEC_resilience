# Decisions and work items cited in the code

Comments in the code cite the design decisions of the article's second revision (Rev2) as D1 to D90 and its work items as "tracker row N"; Rev1 denotes the first revision. This file gives the meaning of each citation as the revision's records state it; all dates are in 2026. Decisions that were later amended or superseded say so in their entries.

## Decisions

The Rows column lists the work items (next section) that built or used each decision.

| ID | Date | Decision | Rows |
| --- | --- | --- | --- |
| D1 | 15 Oct | A platform-expanded L-space graph (PEG) represents transfers: one node per (station, system), each system's edges on its own nodes, and transfer edges of cost τ joining a station's nodes; merging them returns the station graph G. | 2, 4 |
| D2 | 24 Oct | The 13 G edges that join separate station nodes of different systems (e.g. WTC PATH to Chambers St) cost their G weight plus τ and attach to every platform at both ends. | 2, 4 |
| D3 | 24 Oct | The PEG copies the Rev1 layers exactly, including three within-system edges excluded from the layer subgraph S^k and seven cross-product SEPTA Regional memberships; these anomalies are flagged, and switches can drop them. | 2, 4 |
| D4 | 15 Oct (set 24 Oct) | Transfer penalties are τ ∈ {0, 1, 2, 4, 8} in hop-equivalents, the units of the edge costs w = 1 + ℓ/116.8 km, in which one hop costs 1.01 (NYC Subway) to 1.26 (Amtrak); τ = 0 reproduces Rev1. | 4, 46, 47 |
| D5 | 24 Oct | Betweenness and RWBC (ridership-weighted betweenness) count shortest paths as distinct station sequences, each costed at its cheapest realization, G costs plus τ times its minimum number of transfers, on a state graph (`pegStateGraph.m`). | 4 |
| D6 | 24 Oct | The gravity-model OD matrix for RWBC is recomputed at each τ from the transfer-penalized station distances, with Rev1's exponent (1.5) and balancing; a fixed OD remains an option (`OD=` in `pegStationCentrality`). | 4 |
| D7 | 24 Oct | Degree and DomiRank are computed on the merged station graph (each station's platforms merged), which intact is G, so both are the same at every τ (amended 4 Nov: binary adjacency is DomiRank's Rev2 default, D22). | 4, 31 |
| D8 | 24 Oct | Tie rules follow the Rev1 functions: betweenness counts unordered pairs and ties only exactly equal costs; RWBC counts ordered pairs weighted by trips and ties costs within 1e-12 × max(1, max cost) × max(1, N) ≈ 3.3 × 10⁻⁹. | 4 |
| D9 | 24 Oct | Single-node efficiency loss removes every platform of a station, as in Rev1, with the denominator N₀ fixed (1,659 on the Rev1 graph); `EfficiencyMode="platform"` also gives the loss from closing each system at each station. | 4 |
| D10 | 24 Oct | The station-level metric functions and removal tests come first; the stress test follows, built on 6 Nov as a separate PEG engine (`stress/stressTestPEG.m`) rather than a mode of Rev1's `seqFailRecovNEC`, with whole-station or layer-only removal. | 4, 24–25 |
| D11 | 27 Oct | `plotting/plotPEG.m` draws the PEG in a flat or stacked view, with stations on a Lambert conformal conic projection (standard parallels 38.2° and 42.8° N) and, in the flat view, each layer offset by a ring radius of 9–40 screen pixels. | 8 |
| D12 | 27 Oct | Each passenger is counted once per operator boarded: in each of 20 allocation groups a 2019 control total is distributed to stations in proportion to repaired station counts. | 10 |
| D13 | 27 Oct | Grand Central Madison's 17.1 M trips (2023) are halved with the LIRR column and carved out of Penn Station's 2019 rides, keeping the LIRR's 2019 total: GCM 8.55 M, LIRR at Penn Station 27.28 M. | 10 |
| D14 | 27 Oct | Secaucus Junction's share basis is the whole station's 29,308 FY2019 weekday boardings × 365 = 10.70 M, which NJ Transit's control total scales to 8.47 M. | 10 |
| D15 | 27 Oct | PATCO's NTD total (11.11 M) is allocated by 2019 average weekday boardings, from the NJ Transit Friendly Data Application for the nine New Jersey stations; the four Philadelphia stations split the remaining weekday boardings by DVRPC's 2005 boardings. | 10 |
| D16 | 27 Oct | Other repairs: NHSL stations use both platform rows, APC stops the mean of ons and offs, Herndon an estimate of 237,959, Harpers Ferry and Martinsburg Amtrak's FY2019 counts, and the River LINE its NTD total of 2.65 M. | 10 |
| D17 | 2 Nov | The connected lens sums ridership at multi-system stations; a sensitivity run (`cfg.ridership.connected = "largest"`) keeps only each one's largest system value, the complete-overlap bound (6.67% fewer boardings on the 4 Nov graph); the isolated lens is unchanged. | 27, 48 |
| D18 | 4 Nov | The connected-lens efficiency loss uses the segment-length weights of every other metric instead of Rev1's haversine weights: `cfg.efficiencyWeights` is "segment" under rev2 and "haversine" under rev1; the response discloses the change. | 23, 71 |
| D19 | 4 Nov | Tied scores are ordered by random tie-breaking over seeded permutations instead of Rev1's node-index order; ρ_r and D_f are means over the permutations, and top-k results use tie-aware statistics (amended 6 Nov: 100 permutations instead of 1,000, D35). | 21, 23, 31, 35 |
| D20 | 4 Nov | Every metric's scores are rounded to 12 significant digits before ranking, so floating-point near-ties become exact ties that D19 orders (`cfg.ranking.significantDigits`: 12 under rev2, Inf under rev1). | 23 |
| D21 | 4 Nov | A trip counts as cross-system only when its two stations share no system (the shared-system rule); `scores/crossSystemShare.m` also computes Rev1's rule, and `cfg.crossSystemShare` names the one reported. | 23, 54, 71 |
| D22 | 4 Nov | DomiRank uses binary adjacency in both computation paths (G and the PEG), σ from the automatic grid search, and reports σ, λ_min and convergence; Rev1's weighted adjacency remains for the Rev1 regression and one sensitivity run. | 31, 50 |
| D23 | 4 Nov | The seven links still joining separate station nodes of different systems (WTC PATH to Chambers St, Fulton St and WTC Cortlandt; North Philadelphia; 11th St–Jefferson; Suburban–15th St; Clifton-Aldan) stay as links, not merged. | 62, 65 |
| D24 | 4 Nov | The Hartford Line's 2019 total (731,239) is split by CTDOT's rider-survey shares (New Haven Union 41.0%, Hartford 25.5%, Springfield 10.1%) and the other 23.4% by Amtrak FY2019 boardings plus alightings, in the 4 Nov graph. | 15, 64 |
| D25 | 4 Nov | Adopted: Fall 2024 counts for the six Green Line Extension stations; not adopted: MBTA gated entries, skip-stop removal, fixed DomiRank σ, scale-specific τ (amended 4 Nov, evening: counts added on top of the MBTA subway's 2019 NTD total). | 15; 26, 32, 33, 51 dropped |
| D26 | 4 Nov | Top-k lists use fixed sizes k ∈ {5, 10, 20} where k < N, proportional sizes k = max(3, ⌈pN⌉) with p ∈ {5, 10, 20}%, and rank-biased overlap at persistence 0.9 and 0.98; ties follow D19. | 21 |
| D27 | 4 Nov | Relative changes are reported after the absolute difference and both baselines, with the ratio of means as the headline, the median and range of per-system changes beside it, and the mean of ratios only for continuity. | 30 |
| D28 | 4 Nov; amended 9 Nov | The indifference band ε, below which a corridor or local difference counts as no change, is twice the largest change against the baseline among the 22 gravity-model runs, computed on the corrected (4 Nov) graph in row 45. Amended in row 45 (9 Nov) to sign robustness: a difference counts as a gain or a loss only if its sign is the same in the baseline and in all 21 other gravity runs, and otherwise as no change; the station orders of the metrics other than RWBC do not depend on the demand model, so their signs stand as computed, and no ε is set (`signRobustQuadrants.m`). The configuration and the manifests of the saved runs still carry the setting `cfg.epsilon` of the rule before the amendment; no output reads it. Since 11 Dec the test covers the accessibility signs of all six metrics (D78). | 29, 45, 54 |
| D29 | 4 Nov | The code is versioned with local git, no remote for now, tracking code and small data files (graph files, harmonization CSVs) but not results, large files or non-code documents (amended 4 Nov: `tripLenTbl.csv` tracked; the 41.7 MB `data/GCC_workspace_24July2026.mat` kept untracked). | 14 |
| D30 | 4 Nov | Every Rev2 run uses the PEG, at τ = 0 by default and at τ = 1, 2, 4 and 8 in the transfer-penalty runs; G remains for the rev1 preset and for cross-checking the PEG at τ = 0. | 17, 23–25, 46, 47 |
| D31 | 4 Nov | The code sits in folders by role (`config/`, `pipeline/`, `network/`, `demand/`, `metrics/`, `stress/`, `scores/`, `outputs/`, `plotting/`, `external/DomiRank/`, `provenance/`, `tests/`); `NEC_main.m` runs one configuration step by step, `NEC_runExperiments.m` the configuration table. | 18–22, 35, 37–42 |
| D32 | 4 Nov | Rev1 reproduction is tiered: tier 1 (restructuring) is bit for bit; tier 2 (changed arithmetic) needs identical counts and sets, abs(a − b) ≤ 10⁻¹² × max(abs(a), abs(b), s) for floats, s the array's largest magnitude, and swaps only between such near-ties. | 18–31, 35, 43 |
| D33 | 5 Nov | Giant-component curves of every layer, in both scopes, are divided by the size of the intact graph's largest component, as the Rev1 code does (`cfg.gccDenominator = "intact"`); the Methods and Supplement are rewritten to match. | 23, 58, 63 |
| D34 | 6 Nov | Under rev2 DomiRank is the sparse solve of its steady state, not Rev1's Euler recursion, and σ is searched over 101 values from 10⁻⁶ to 0.9999/abs(λ_min), the paper's bound; the DomiRank authors' code uses 1/λ_max. | 31, 50, 58 |
| D35 | 6 Nov | D19's random tie-breaking uses 100 seeded permutations per metric, layer and lens instead of 1,000, fewer if a run still takes too long; `NEC_main.m` runs the rev2 preset with this count. | 31, 35 |
| D36 | 6 Nov | The DomiRank port, a MATLAB translation of the authors' Python package, is the MATLAB package `+domirank`, called as `domirank.<name>`; its internal calls and NEC's callers take the prefix. | 31, 41 |
| D37 | 6 Nov | Under rev2 (`cfg.domirank.search = "rounded"`) the σ search orders each attack by scores rounded to 12 significant digits and compares the objective in whole stations; the grid, solves, sampling and largest-tied-σ rule follow the port. | 31, 58 |
| D38 | 6 Nov | τ is converted to minutes per system: minutes per cost unit are the median over its links of (segment length / speed) / cost, at 17.9 mph (urban), 30.0 mph (regional) or 75 mph (Amtrak); speeds are an input (`necNames().speeds`). | 34, 46, 57 |
| D39 | 6 Nov | Output functions also cover comment 6's quadrant count table and comment 5's weighted aggregates of the resilience scores and top-k statistics (unweighted, node- and ridership-weighted, with median and range); their placement is decided in row 53. | 34, 53 |
| D40 | 6 Nov | Figures that inspect the comment 3–6 analysis components are tracked functions in `outputs/inspection/`, drawn by `makeOutputs(…, Inspection=true)` for one run and `makeConfigurationOutputs(…, Inspection=true)` for a set of runs. | 34, 40, 44–50, 52 |
| D41 | 6 Nov | Seven check configurations of the rev2 preset with 3 permutations feed the row 34 figures until the analysis runs replace them: τ = 1, 2, 4 and 8; the complete-overlap rule at τ = 0; layer-only removal at τ = 0 and 2. | 34, 44–50 |
| D42 | 7 Nov | Row 35's timing run and the analysis runs of rows 44–50 use 100 seeded permutations for D19's tie-breaking, as D35 set, with seed 1 in every configuration so a tied block draws the same permutations. | 35, 44–50 |
| D43 | 7 Nov | The 21 gravity runs besides the baseline (power-law and exponential deterrence, θ from 0.5 to 3.0 in steps of 0.25) rerun the stress tests for RWBC alone, with all three performance measures; ε comes from RWBC's changes. Superseded for the set rev2 on 10 Dec (D78). | 35, 45 |
| D44 | 7 Nov | The runner's tier 2 regression reproduces Rev1's gravity run D as run: the first stage on haversine weights, the downstream steps on segment weights; the segment-distance first stage is checked against the printed Supplementary Table 3. | 35 |
| D45 | 7 Nov | Within a session the runner takes one configuration at a time and resumes where it stopped; rows 43–50 run as Slurm jobs on the Explorer cluster in MATLAB R2024b (amended 7 Nov, evening: previously a 12-core workstation alone). | 35, 43–50 |
| D46 | 8 Nov | The numbers registry starts with the 97 analysis numbers of the Rev1 main text, each with its expression on saved runs, printed precision and printed value, checked by `writeRegistry.m` with known misprints flagged. | 36, 52, 56 |
| D47 | 8 Nov | Every registry macro is `\nec` followed by a CamelCase name of letters only, such as `\necRwbcCorrRecIso`, since LaTeX macro names allow no digits. | 36, 57–71 |
| D48 | 8 Nov | Files that nothing calls are retired with `git rm`: `dispExample.m`, `dispPlots3p.m`, `sensitivity/gravityMdlSensitivity_newBroken.m`, a stale dependency list and six files in `simulation/` and `utilities/`; `gcc_size` moves into `tests/testStressTests.m`; the Rev1 gravity-sensitivity scripts stay until output functions draw their figures and tables (row 54). Amended 10 Nov: with those output functions written, `bosWashSensitivity.m` and the scripts of `sensitivity/` are retired, except the sweep `gravityMdlSensitivity.m`, which moves to `tests/fixtures/` for the gravity-model tests. | 37, 39, 54 |
| D49 | 8 Nov | The code review changes headers, comments, dead code and Code Analyzer messages but no result: the Rev1 regression holds bit for bit and a stored rev2 check run repeats identically; result-changing fixes are decided separately. | 37–39 |
| D50 | 8 Nov | The experiment runner skips a saved run only when its metric subset also matches, and its continue-on-error option also covers its folder steps; `runSet.m`'s baseline must also have the preset's DomiRank adjacency and every metric of the set. Extended the same day: a run's tables and figures go to the folder it was read from, and the configuration items and the multi-run inspection figures use only the runs comparable with the baseline. The attribution lines keep their years. | 40, 43 |
| D51 | 8 Nov | The DomiRank port, a MATLAB translation of the Python package mengsig/DomiRank, which has no licence, enters the release once its author grants permission; the release script refuses a public build until the permission is recorded. Replaced on 12 Dec by D83. | 41, 42, 73 |
| D52 | 8 Nov | The code is released under GPL-3.0 and the processed data under CC BY 4.0; third-party files keep their own notices. | 42, 73 |
| D53 | 8 Nov | The release contains the code, the tracked input data, the frozen result tables (added when the numbers are frozen, row 56) and this summary; full saved runs and the Rev1 reference outputs are not included. | 42, 56, 73 |
| D54 | 8 Nov | Runs made on another platform or MATLAB release are compared under tier 2 of D32 for every value, with these exceptions: residuals are judged by the checks they serve in each run (the same convergence flag and iteration count, each within its tolerance); DomiRank scores, their ratios and the other DomiRank diagnostics agree within 10⁻¹⁰; the σ search chooses the same grid point; station orders and tie draws are identical. | 43 |
| D55 | 9 Nov | The article's title is "Megaregional rail transit planning reveals resilience tradeoffs between local and corridor-wide priorities" (confirmed by D62). | 53, 67 |
| D56 | 9 Nov | D_f is named the criticality-screening score: it is a property of the removal order. | 53, 58 |
| D57 | 9 Nov | Notation: K (list size), g_st (number of shortest paths between s and t), r_s (Spearman correlation), τ_K (Kendall correlation), θ_DR (DomiRank's threshold) and deg(i) (degree); Supplementary Table 1 is the single source, and `config/necNames.m` holds the labels. | 53, 54, 63 |
| D58 | 9 Nov | Display items: the count table (Table 2), the accessibility decomposition (Fig. 5) and the transfer and removal figure (Fig. 7) are in the main text, which has ten items; the weighted aggregates are Supplementary Tables 7 and 8. | 53–55 |
| D59 | 9 Nov | The result of layer-only removal is reported in the Results and the Discussion. | 52, 59, 62 |
| D60 | 9 Nov | The synthesis of the results leads with network efficiency. | 52 |
| D61 | 9 Nov; amended 9 Nov | Registry group rev2 holds every number that the main text, the response letter and the Supplement's prose may quote, each computed from the analysis runs. Amended at the freeze (row 56): every row of the group is frozen, with the quantities the drafts quote, and a later addition or change is made by a logged amendment (`config/registryAmendments.csv`). | 52, 56 |
| D62 | 9 Nov | D55–D58 are confirmed: the title, D_f's name, the notation and the numbering of the display items. | 53 |
| D63 | 9 Nov | Comparisons between configurations keep tied stations in node order in both runs. | 53, 54 |
| D64 | 9 Nov | Composite figures are assembled in code where possible: Fig. 4 and Supplementary Fig. 9 in MATLAB (`compositeFigure.m`); the artwork of Fig. 3 is laid out by the authors from panels that the code draws. | 54, 55 |
| D65 | 10 Nov | Print style of the display items (`config/necStyle.m`): words in Arial and symbols in LaTeX math; Nature's print sizes (89 or 183 mm wide, at most 170 mm tall), 7-pt text, 8-pt bold panel letters and lines of 0.5 to 1 pt; the colours kept so that the plots match the artwork of Figs. 1, 2 and 8. | 55 |
| D66 | 17 Nov | Fig. 3a is drawn at the size at which the first revision printed it. | 55 |
| D67–D75, D77, D81, D82, D84, D85, D87, D89 | 8–13 Dec | Rulings of the authors on open questions of the revision (its text, display items and response letter); none is cited in the code. | — |
| D76 | 8 Dec | The author-contribution comment lines are removed from the MATLAB files other than the main entry scripts; no result changes (D49). | — |
| D78 | 10 Dec | The 22 gravity runs of the set rev2 compute all six metrics, on the analysis code of the freeze and under their run ids; D43 is superseded for that set. | 45 |
| D79 | 11 Dec | Registry group rev2 is regenerated from those runs (761 quantities: 14 added and 9 changed, each by a logged amendment). | 56 |
| D80 | 11 Dec | The article quotes the sign-robust accessibility counts of the six-metric runs; Table 2 keeps the exact counts in parentheses. | 59, 60 |
| D83 | 12 Dec | The DomiRank port is distributed under CC BY 4.0, the licence of the code that DomiRank's authors archived on Zenodo (doi:10.5281/zenodo.8369910 and doi:10.5281/zenodo.10261657), with attribution; no separate permission is requested. Replaces D51. | 73 |
| D86 | 12 Dec | The three trip groups of the accessibility decomposition are named W_k, X_k and Y_k. | — |
| D88 | 13 Dec | Figs. 5 and 7 are drawn in the visual language of the other figures: Fig. 5 as grouped bars, Fig. 7 with wide translucent lines and the markers of Fig. 6; the values drawn are unchanged. | 55 |
| D90 | 14 Dec | Release terms: the code is published at github.com/jack-watson/NEC_resilience as one release commit on top of the first revision's code and archived on Zenodo through GitHub; the software's author is J. R. Watson; the licence is GPL-3.0-only; the two File Exchange files keep their BSD-style licences. Version 2.0.0 was released on 14 Dec and is archived as doi:10.5281/zenodo.25207656. | 68, 73 |

## Work items (tracker rows)

Status as of 14 December 2026, the date of the release. Rows 57 to 72 and 74 are work on the manuscript, the response letter and the submission; the code does not cite them, and their status is not given here.

| Row | Work item | Status |
| --- | --- | --- |
| 1 | Assess the seven reviewer comments and write the revision plan. | Done |
| 2 | Build the platform-expanded graph (`buildPEG.m`) and validate it on the Rev1 graph. | Done |
| 3 | Write the top-k diagnostics (`topkDiagnostics.m`, `aggregateBySystem.m`) and their tests (`testTopkDiagnostics.m`). | Done |
| 4 | Station-level metrics on the PEG (state graph, Brandes accumulation, distances, efficiency, gravity OD); toy and NEC tests; τ-grid run on the Rev1 graph; decisions D1–D10. | Done |
| 5 | Audit and correct the station graph G (`BosWash_graph_24Oct2026.mat`); build the layer subgraphs from stored lists (`splitByLayers.m`). | Done |
| 6 | Audit station ridership against 2019 system totals. | Done |
| 7 | Freeze a read-only snapshot of the codebase as a reference copy. | Done |
| 8 | Interactive PEG inspection plot (`plotPEG.m`, `testPlotPEG.m`). | Done |
| 9 | Interim fix: filter the snapshot out of `genpath` in six scripts. | Done |
| 10 | Harmonize station ridership, counting each passenger once per operator boarded (`BosWash_graph_27Oct2026.mat`). | Done |
| 11 | Review progress; write the work-item table and backfill the change log of the revision's records. | Done |
| 12 | Duplicate ridership at interchanges under variant L (D12): literature review and data-free options in place of the planned δ evidence and δ grid (led to D17). | Done |
| 13 | Decision round 1: settle the round-1 choices (D17–D29); drop rows 26, 32, 33 and 51. | Done |
| 14 | Put the code under local git (D29), commit 1 the Rev1 state and commit 2 the Rev2 work; move the snapshot off the MATLAB path. | Done |
| 15 | New graph version (4 Nov) from the 27 Oct graph: Hartford Line rider-survey shares (D24) and Green Line Extension counts (D25). | Done |
| 16 | Rev1 reference: rerun the Rev1 commit on the Rev1 graph from a clean path (runs A, B, C and D) and compare with the archived outputs. | Done |
| 17 | Design the restructured code: Rev1 and Rev2 program structure with one metric layer for G and the PEG, regression targets and the tiered exactness rule (D30–D32). | Done |
| 18 | Restructure, part 1: rename `bosWashMain.m` to `NEC_main.m`; one configuration with rev1 and rev2 presets; loading and rankings (Sections 1–6) as functions. | Done |
| 19 | Point the other eight callers at the configured graph and `splitByLayers`. | Done |
| 20 | Restructure, part 2: stress tests and resilience scores (Sections 7–9) as functions; drop the benefit-cost ratios. | Done |
| 21 | Finish the top-k integration: replace the rank-shift block and the Fig. 3a arithmetic, write the tables to the workbook, report tie-aware statistics (D19, D26). | Done |
| 22 | Restructure, part 3: tables, figures and paper numbers (Section 10 onward) as output functions, with labels from a names configuration. | Done |
| 23 | Analysis fixes in one metric layer for G and the PEG, behind switches that restore Rev1: D18–D21 and the giant-component denominator check (D33). | Done |
| 24 | Stress-test engine on the PEG with whole-station removal: station-level efficiency and giant component, with τ as an input. | Done |
| 25 | Layer-only removal mode in the stress test. | Done |
| 26 | Skip-stop variant of layer-only removal (dropped under D25). | Dropped |
| 27 | Duplicate-ridership bound (D17): connected-lens ridership option "sum" (baseline) or "largest" for both gravity paths; isolated lens unchanged. | Done |
| 28 | Common-unit outcome: demand-weighted accessibility for own, cross and other trips at every corridor step, from raw trips; secondary check on S^k. | Done |
| 29 | Quadrant counts with the indifference band ε (D28) and the system-level comparison table. | Done |
| 30 | Reporting statistics (D27) and unweighted, node-weighted and ridership-weighted means of ρ_r, D_f and their differences. | Done |
| 31 | DomiRank in the shared metric layer, one setting for G and the PEG (D22), with its diagnostics table, tests and a check against the Python package. | Done |
| 32 | Fixed-σ option for DomiRank at 0.25, 0.5, 0.75 and 0.95 of the bound (dropped under D25). | Dropped |
| 33 | Scale-specific τ matrix in `pegStateGraph.m` and `pegBrandes.m` (dropped under D25). | Dropped |
| 34 | Output functions for the new display items: comment 3–4 figure, τ table in minutes, overlap against k/N, decomposition figure, system-level and DomiRank settings tables. | Done |
| 35 | Experiment runner: a configuration table run as a resumable queue, one configuration at a time (D45), each saved with its configuration and git commit. | Done |
| 36 | Numbers-registry code: registered quantities written to a CSV and a LaTeX macro file from saved results, with logged amendments. | Done |
| 37 | Code review and clean-up, part 1: entry points and set-up (root, `config/`, `pipeline/`, `sensitivity/`), with unused files retired (D48). | Done |
| 38 | Code review and clean-up, part 2: `network/`, `demand/` and `provenance/`. | Done |
| 39 | Code review and clean-up, part 3: `metrics/`, `stress/` and `scores/`; the six uncalled files of `simulation/` and `utilities/` retired. | Done |
| 40 | Code review and clean-up, part 4: `plotting/`, `outputs/`, `outputs/inspection/` and `tests/`, with the tests gathered into one suite run by one command. | Done |
| 41 | Code review, part 5: the DomiRank port in `external/DomiRank/`. | Done |
| 42 | Release preparation: README, licences, dependency list and a release script that exports a checked file list; the reserved DOI is deferred to an open decision. | Done |
| 43 | Full regression from a clean path, Rev1 and Rev2 in separate MATLAB sessions, with every test suite; tag the code freeze. | Done |
| 44 | Rev2 baseline on the corrected graph (τ = 0, summed ridership, whole-station removal); changes attributed across the 21 Jun, 24 Oct, 27 Oct and 4 Nov graphs. | Done |
| 45 | Gravity-model sensitivity rerun (22 runs) with top-k, quadrant and common-unit outputs; ε set by the rule of D28. | Done |
| 46 | PEG station metrics rerun on the corrected graph at τ ∈ {0, 1, 2, 4, 8}, with τ also in minutes. | Done |
| 47 | τ sweep: stress tests at τ ∈ {1, 2, 4, 8} with summed ridership and all outputs. | Done |
| 48 | Complete-overlap run at τ = 0 (D17), with an optional joint case at τ = 8. | Done |
| 49 | Layer-only removal runs at τ = 0 and τ = 2. | Done |
| 50 | DomiRank sensitivity run with the Rev1 weighted adjacency; binary is the Rev2 specification (D22). | Done |
| 51 | Runs of the scale-specific τ, skip-stop and fixed-σ variants (dropped under D25). | Dropped |
| 52 | Results synthesis: what changed from Rev1 and why, which claims hold under τ, the complete-overlap bound and layer-only failure, and the quantities to quote. | Done |
| 53 | Decision round 2: the title, a name for D_f, notation renames and the placement of new display items. | Done |
| 54 | Generate the new display items from saved results with the round-2 names and placement. | Done |
| 55 | Regenerate every main and supplementary figure and table from the Rev2 results, including Fig. 3a and Table 1. | Done |
| 56 | Run the numbers registry on the row 52 list, freeze the numbers and tag the results. | Done |
| 57 | Methods, part 1: the PEG; ridership counting, harmonization and the complete-overlap bound; whole-station and layer-only removal; τ in minutes. | — |
| 58 | Methods, part 2: D_f; corridor–local comparison and the common-unit measure; top-k statistics and weighted means; tie and rounding rules; Eq. 7 and DomiRank settings; ρ_f, ρ_r, g(t). | — |
| 59 | Results, part 1: Sections 2.1–2.2 with the count table, network counts, the D_f and corridor–local passages, top-k with κ, and the comment 4 scope statement. | — |
| 60 | Results, part 2: the retitled sensitivity subsection (gravity, τ, the complete-overlap bound, layer-only removal, DomiRank) and audit items 1–8. | — |
| 61 | Introduction and main-text captions: Introduction ¶3 and the captions of Figs. 1, 2, 3a and 5 and Table 1. | — |
| 62 | Discussion and Limitations: operator-specific outages, cost sharing, revised transfer and ridership caveats, and residual data issues. | — |
| 63 | Supplement, part 1: notation table, recounts and captions, the corridor total, convergence sentences, Table 4, and new top-k, system-level and DomiRank tables. | — |
| 64 | Supplement, part 2: S5 and Table S5 with the Hartford Line survey shares (D24) and Green Line Extension counts (D25); a new S6 on the PEG. | — |
| 65 | Supplement, part 3: the network corrections of 24 Oct with their change log, the consolidated stations and the seven out-of-station transfer links (D23). | — |
| 66 | Bibliography: add and verify every new reference and merge the 39 ridership references. | — |
| 67 | Title and abstract (at most 150 words, final numbers); Supplement title. | — |
| 68 | Code and data availability statements: the reserved DOI, the tagged release and the new outputs. | In progress |
| 69 | Consistency audit, part 1, scripted: numbers and macros against the registry, flagged words, references, display-item count and drafting notes. | — |
| 70 | Consistency audit, part 2, by reading: the 30 audit items and later findings; notation, equations, grammar, labels and indexing. | — |
| 71 | Response letter to all seven comments, with an errata paragraph for the Rev1 statements now corrected. | — |
| 72 | Independent review of the revised files against the registry, a co-author's read, and fixes. | — |
| 73 | Public release from the release script's file list; check the git history for review documents; publish the DOI. | This release |
| 74 | Resubmission package: point-by-point response, changes marked in the manuscript, clean files, cover letter and forms. | — |

## Reviewer comments

Decisions and work items cite the seven comments of the second review round by number:

- comment 1: title and abstract
- comment 2: failure-phase terminology and absolute differences
- comment 3: transfer penalties and interchange ridership
- comment 4: layer-specific interchange failure
- comment 5: candidate-list size and weighting
- comment 6: comparing corridor and local outcomes
- comment 7: DomiRank settings, Eq. 7 and consistency
