# MATLAB products the NEC code needs

Computed by `NEC_release.m` with `matlab.codetools.requiredFilesAndProducts`, folder by folder, from the working tree of commit d53f1ad with the first revision's sensitivity scripts retired (10 November 2026), in MATLAB R2025a. The version column is the release the analysis was checked in; the code runs in MATLAB R2024b (the Explorer cluster) and R2025a (the workstation of the analysis).

A product marked "no" under Certain is named only because a variable or function of the code shares its name with a function of that product; such a product is not needed.

| Product | Version checked | Certain | Folders whose files name it |
| --- | --- | --- | --- |
| MATLAB | 25.1 | yes | (root); config; pipeline; network; demand; metrics; stress; scores; outputs; outputs/inspection; plotting; provenance; tests; tests/fixtures; external/DomiRank |
| Statistics and Machine Learning Toolbox | 25.1 | yes | (root); scores; outputs; outputs/inspection; plotting; tests |
| Parallel Computing Toolbox | 25.1 | yes | (root); pipeline; metrics; stress; tests; external/DomiRank |
| Antenna Toolbox | 25.1 | no | outputs/inspection |
| RF PCB Toolbox | 25.1 | no | outputs/inspection |
| Simulink Design Optimization | 25.1 | no | outputs/inspection |
| Computer Vision Toolbox | 25.1 | no | outputs/inspection |

The four products marked "no" are named only for `outputs/inspection/inspectGatewayRanks.m`: its variables share names with functions of those products, among them `slot`, a function of the Antenna Toolbox. The Parallel Computing Toolbox is optional: without it the stress tests run serially (`cfg.parallel`).
