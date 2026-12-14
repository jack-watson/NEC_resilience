
%% Main (top-level) script: megaregional RTN analysis
% Title: "Megaregional rail transit planning reveals resilience tradeoffs
% between local and corridor-wide priorities"
% Jack R. Watson, Aayushi Mishra, Samrat Chatterjee, and Auroop R. Ganguly, 2026
%
% NEC_main runs the analysis of the paper for one configuration, a preset
% of necConfig.m set in Section 0 (rev2 here), and draws its tables and
% figures; the Structure section below lists its sections. It reads the
% graph file cfg.graphFile in data/. It writes the run (run.mat and
% manifest.json, saveRun.m) to results/<run id>/, and the tables (.csv,
% .tex, .xlsx) and figures (.fig and 300-dpi .png) to the run's tables/
% and figures/ folders (results/unsaved/ when saveRunTF is false).
%
% Run it from the repository root (NEC_main), or from any folder with
% run(fullfile(<repository>, "NEC_main.m")): necPaths puts the code
% folders on the path. The configurations of the experiment table
% (config/experiments.csv) run with NEC_runExperiments.m instead.

% Jack R. Watson, 2025 (NEC Rev1). Reviewed in tracker row 37 (NEC Rev2)
% with Claude (Anthropic).

% All code produced and owned by Jack R. Watson
% Contact: watson.jac@northeastern.edu / jwatson294@gmail.com
% GitHub: https://github.com/jack-watson
% GPL-3.0 License

% With the rev2 preset the code runs in about 6 hours on the P620 below, as
% measured by the experiment runner (tracker row 35, 8 Nov 2026: 362 minutes
% of stress tests for 1,062,590 graph states, 20.5 ms each on 12 workers),
% nearly all of it in the stress tests of 100 permuted station orders per
% metric, layer and lens (D19, D35, D42) on a parallel pool. The rev1 preset
% runs in 30-40 minutes on the Rev1 graph (27-37 minutes in rows 23-35):
% station metrics (RWBC, the efficiency loss, DomiRank), the gravity model,
% and the stress tests of both performance measures, which take most of it.
% Developed on Lenovo ThinkStation P620 running Windows 11/MATLAB R2025a.
% Hardware specs:
%       CPU: AMD Ryzen Threadripper PRO 5945WX 12-Cores (4.10 GHz)
%       RAM: 128GB DDR4
%       GPU: NVIDIA RTX A2000 12GB


%% Structure (tracker rows 18-31; Rev2 Code Blueprint, decision D31) ====
% Sections 1-8 run the steps of the NEC pipeline (pipeline/runPipeline.m),
% one section each, and keep their results in the run state R; Section 9
% saves it. Sections 10-13 draw the tables and figures from R with the
% output functions in outputs/, which makeOutputs.m also runs on any saved
% run. bosWashMain.m was renamed NEC_main.m in row 18; rows 20-22 moved its
% analysis into the pipeline steps and its tables and figures into the
% output functions, so this script only sequences calls.

%% 0. CONFIGURATION ========================================================
root = necPaths(); % put the code folders on the MATLAB path (replaces addpath(genpath(cd)))

% Analysis settings: a preset of config/necConfig.m, with overrides by name.
% The rev2 preset (tracker rows 23-31): the graph of 4 November 2026 on the
% platform-expanded graph at tau = 0 (D30); the efficiency loss on segment
% weights, rounding to 12 significant digits before ranking and random
% tie-breaking over 100 seeded permutations (D18-D21, D35); DomiRank on the
% binary adjacency, solved analytically, with sigma searched up to the
% paper's bound on rounded scores and whole-station counts (D22, D34, D37);
% whole-station removal (cfg.removal; "layer" in the runs of comment 4) and
% summed station ridership (cfg.ridership.connected; "largest" in the runs
% of D17); network efficiency, the giant component and demand-weighted
% accessibility in one pass; and the comparison tables of D27-D28
% (cfg.reporting = "absoluteFirst"; the band cfg.epsilonValue is set in
% tracker row 45).
% necConfig("rev1", "performance", ["efficiency" "gcc"]) reproduces Rev1
% on the graph of 21 June 2026 (runs A and B of the Rev1 reference in one
% run, bit for bit). The stress tests always remove every station, and the
% rank shifts are kept for every position, so one run draws both the
% full-list figures and the top-10 ones (Rev1's tK and tKallTF, retired in
% tracker row 21).
cfg = necConfig("rev2");

% Output switches; they change no result.
diagnosticsTF = false; % TRUE: Rev1's descriptive and diagnostic figures (maps, lambda_r, distributions, curves of each layer)
alluvTF = false; % TRUE, with diagnosticsTF: the 90 alluvial diagrams of the top-10 lists (Rev1's Figure 4)
saveRunTF = true; % TRUE: save R in results/<run id>/ (saveRun); tables and figures go to its tables/ and figures/

%% 1. Network: graph, layers and ridership (Rev1 Sections 1-2) ============
tRun = tic;
R = struct("cfg", cfg, "timings", struct());
R.net = loadNetwork(cfg);

%% 2. Representation: station distances (G, or the PEG at tau, D30) ======
R.rep = buildRepresentation(R.net, cfg);

%% 3. Trip demand: gravity model for the corridor and each layer =========
% Expect several minutes. On the Rev1 graph the corridor model runs to its
% 30,000-iteration cap.
R.od = tripDemand(R.net, R.rep, cfg);

%% 4. Station metrics, connected and isolated lenses (Rev1 Sections 3-4, 6)
% Computationally intensive: RWBC, the efficiency loss and DomiRank.
R.metrics = stationMetrics(R, cfg);

%% 5. Station orders by metric, layer and lens =============================
R.orders = rankStations(R.metrics, cfg);

%% 6. Stress tests: failure and recovery of every layer (Rev1 Section 7) ===
% Every station of each layer is removed and restored, in the connected and
% the isolated order of each metric, on the corridor and on the layer, and
% every performance measure is evaluated on each state. Expect about 25
% minutes on the Rev1 graph with the rev1 preset (efficiency at every
% state), run serially so that it reproduces Rev1 bit for bit, and most of
% the run time of the rev2 preset. With random tie-breaking (D19) every
% permutation's order is run (only its states inside tied blocks are new),
% on the workers of a parallel pool when cfg.parallel is true; byOrder
% holds the curves of every distinct order. On the PEG
% (cfg.representation = "PEG") the corridor is the platform-expanded graph
% at cfg.tau, and cfg.removal chooses whole-station or layer-only removal
% (stressTestPEG.m).
[R.curves, byOrder] = runStressTests(R, cfg);

%% 7. Resilience scores: rho_r, D_f and lambda_r (Rev1 Section 8) ==========
R.scores = resilienceScores(R.curves, cfg, byOrder);   % D19: mean and spread over the permutations

%% 8. Lens comparisons and top-k tables (Rev1 Sections 7 and 9-13) ======
R.compare = compareLenses(R, cfg);

%% 9. Save the run ==========================================================
% The run time, the run saved with its manifest, and the output folders and
% the performance measure of the figures below
R.timings.total = toc(tRun);
if saveRunTF
    R.manifest = saveRun(R);
end
tablesDir = outputFolder(R, "tables");    % results/<run id>/tables
figuresDir = outputFolder(R, "figures");  % results/<run id>/figures (.fig and 300-dpi .png)
measure = string(cfg.performance(1));     % performance measure of the main-text figures

%% 10. Tables: Table 1, Supplementary Table 2 and the results workbooks ======
T1 = table1(R, Folder=tablesDir);                 % Table 1
TS2 = supplementaryTable2(R, Folder=tablesDir);   % Supplementary Table 2
workbooks = writeWorkbook(R, tablesDir);          % scores by measure; top-k tables

%% 11. Main-text figures: Figs. 3a, 4a, 4b and 5 =============================
% Figs. 1, 2 and 3b are drawn outside MATLAB (ArcGIS Pro and PowerPoint);
% each function draws one panel of a composite.
F3a = figure3a(R, Folder=figuresDir);                       % rank shifts, top 10
F4a = figure4a(R, Measure=measure, Folder=figuresDir);      % curve differences by scale
F4b = figure4b(R, Measure=measure, Folder=figuresDir);      % curves of each layer
F5 = figure5(R, Measure=measure, Folder=figuresDir);        % local against corridor scores

%% 12. Supplementary figures: Figs. 1, 2, 3, 8 and 9 =========================
% Supplementary Fig. 4 and the interchange figure are drawn outside MATLAB;
% the gravity-model items (Supplementary Tables 3-4, Figs. 5-7) come from
% the experiment runner (tracker row 35).
FS1 = supplementaryFigure1(R, Folder=figuresDir);           % rank shifts by layer
if any(cfg.performance == "efficiency")
    FS2 = displacementAllMetrics(R, Measure="efficiency", Folder=figuresDir);
end
if any(cfg.performance == "gcc")
    FS3 = displacementAllMetrics(R, Measure="gcc", Folder=figuresDir);
end
FS8 = supplementaryFigure8(R, Folder=figuresDir);           % stations by scale and system
FS9 = supplementaryFigure9(R, Folder=figuresDir);           % ridership distributions

%% 13. Diagnostics: Rev1's other figures ======================================
% diagnosticsTF is a switch of Section 0, so Code Analyzer's message that
% the branch cannot be reached (UNRCH) is suppressed
if diagnosticsTF
    D = diagnosticFigures(R, Measure=measure, Alluvial=alluvTF, Folder=fullfile(figuresDir, "diagnostics")); %#ok<UNRCH>
end