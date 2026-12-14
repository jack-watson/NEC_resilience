function figs = inspectionFigures(input, opts)
%INSPECTIONFIGURES  Figures that inspect the Rev2 analysis components of comments 3-6.
%
%   figs = INSPECTIONFIGURES(R) draws the single-run inspection figures of
%   run R (a run state, or a run folder or id as loadRun.m takes it):
%     Insp5a  inspectTopkListSizes        kappa by system, list and metric
%     Insp5b  inspectTopkAgreement        Spearman, RBO, ties and the
%                                         permutations' spread of the scores
%     Insp5c  inspectWeighting            weights, weighted means and the
%                                         reporting rule's statistics
%     Insp6a  inspectAccessibilityCurves  corridor accessibility by user group
%     Insp6b  inspectDecomposition        net changes for every metric; the
%                                         local check
%     Insp6c  inspectQuadrants            corridor against local change per
%                                         case
%   5a-5c are drawn for every run; 6a when the stress tests measured
%   accessibility by user group (R.curves.accessibilityGroups), 6b when the
%   comparison step holds its decomposition (R.compare.decomposition), 6c
%   when it holds the quadrant table (R.compare.quadrants). 5b reads the
%   spread of the scores over the permutations (random tie-breaking, D19)
%   and 5c the Rev2 tables R.compare.reporting and R.compare.quadrants
%   (cfg.reporting = "absoluteFirst"), so R must be a run of the rev2
%   preset.
%
%   figs = INSPECTIONFIGURES(runs) takes a run set and draws the multi-run
%   figures of comments 3 and 4,
%     Insp3a  inspectTauRankings          connected rankings against the
%                                         baseline
%     Insp3b  inspectTauDemand            trip demand, the intact network and
%                                         the spread of corridor gains
%     Insp3c  inspectGatewayRanks         ranks of the promoted gateways
%     Insp3d  inspectRidershipBound       the complete-overlap bound (when a
%                                         run of the set has ridership
%                                         "largest")
%     Insp4a  inspectLayerRemovalCurves   curves under both removal modes,
%                                         at the smallest tau of a
%                                         layer-only run
%     Insp4b  inspectLayerRemovalScores   score changes by system (4a and 4b
%                                         when the set has a layer-only run)
%   followed by the single-run figures of the set's baseline. runs is
%   runSet.m's struct array (R, id, tau, ridership, removal, gravity,
%   domirank, metrics, permutations, label, isBaseline), or a cell array of
%   runs or a string array of two or more run folders or ids, which go to
%   runSet.m with its defaults; a struct array of run states without
%   isBaseline is taken as one run. The multi-run figures compare tau,
%   ridership rule and removal mode: only the runs comparable with the
%   baseline (runSet.m) enter them, and the others, such as the
%   weighted-DomiRank run and the RWBC-only gravity runs of the rev2 set,
%   are left out with the warning inspectionFigures:runsLeftOut (tracker
%   row 40); a Comparison given is cut to the same runs.
%
%   figs = INSPECTIONFIGURES(___, Name=Value) sets
%     Folder      [""] where to save the figures (.fig and 300-dpi .png,
%                 saveFigureFiles.m); "" saves none
%     Close       [true] close each figure once saved
%     Scope       ["all"] with a run set, "multi" draws only the multi-run
%                 figures and "single" only the baseline's; ignored for one
%                 run
%     Comparison  [[]] compareConfigurations.m's result for the set, if
%                 already computed; computed here otherwise
%
% OUTPUT
%   figs  struct array, one element per figure drawn, in the order above:
%           name     the drawing function, e.g. "inspectTauRankings"
%           comment  the comment of the review, "3" to "6"
%           title    the summary of the function's H1 help line
%           rows     the tracker rows of the component, e.g. "27"
%           data     the function's out.data
%           files    the saved files (an empty string array without Folder)
%           figure   the figure when Close is false, else empty
%
%   These figures are for inspecting results, not display items (D40);
%   tracker row 34 built them, and makeOutputs.m and
%   makeConfigurationOutputs.m call this function when their option
%   Inspection is true. The inspection figures of the analysis set's other
%   rows (Insp3e, Insp5d, Insp6d, Insp7a and Insp7b), and Insp6c with
%   decision D28's sign test, are drawn by makeAnalysisOutputs.m.
%
% See also MAKEOUTPUTS, MAKECONFIGURATIONOUTPUTS, MAKEANALYSISOUTPUTS,
%          RUNSET, COMPARECONFIGURATIONS.

arguments
    input
    opts.Folder (1,1) string = ""
    opts.Close (1,1) logical = true
    opts.Scope (1,1) string {mustBeMember(opts.Scope, ["all", "multi", "single"])} = "all"
    opts.Comparison = []
end

% An empty record of figures; the input is a run set when it is runSet.m's
% struct array, a cell array or a string array of two or more runs
figs = struct("name", {}, "comment", {}, "title", {}, "rows", {}, "data", {}, "files", {}, "figure", {});
isSet = (isstruct(input) && isfield(input, "isBaseline")) || iscell(input) || ...
    ((isstring(input) || ischar(input)) && numel(string(input)) > 1);
if isSet
    % The set, through runSet.m unless it is already its output
    runs = input;
    if ~isstruct(runs) || ~isfield(runs, "isBaseline")
        runs = runSet(runs);
    end
    % Only the runs comparable with the baseline (runSet.m, tracker row
    % 40), as makeConfigurationOutputs.m passes them; a comparison given is
    % cut to the same runs
    if isfield(runs, "comparable") && ~all([runs.comparable])
        warning("inspectionFigures:runsLeftOut", ...
            "Left out, as they differ from the baseline in more than tau, ridership and removal: %s.", ...
            strjoin([runs(~[runs.comparable]).id], ", "));
        runs = runs([runs.comparable]);
        if ~isempty(opts.Comparison)
            for t = ["runs", "rankings", "scores"]
                keep = ismember(opts.Comparison.(t).id, [runs.id]);
                opts.Comparison.(t) = opts.Comparison.(t)(keep, :);
            end
        end
    end
    if opts.Scope ~= "single"
        % Comments 3 and 4, from the comparison of every run with the baseline
        C = opts.Comparison;
        if isempty(C)
            C = compareConfigurations(runs);
        end
        % The baseline's run state, for the interchange counts of Insp4b
        B = runs([runs.isBaseline]).R;
        % Comment 3: rankings, demand and gateways across the configurations
        figs = local_add(figs, opts, "3", "2, 4, 19, 23, 24", @() inspectTauRankings(C, Folder=opts.Folder), "inspectTauRankings");
        figs = local_add(figs, opts, "3", "4, 21, 23, 24", @() inspectTauDemand(C, Folder=opts.Folder), "inspectTauDemand");
        figs = local_add(figs, opts, "3", "4, 23", @() inspectGatewayRanks(runs, Folder=opts.Folder), "inspectGatewayRanks");
        % The complete-overlap bound (D17), when a run of the set uses it
        if any([runs.ridership] == "largest")
            figs = local_add(figs, opts, "3", "27", @() inspectRidershipBound(runs, C, Folder=opts.Folder), "inspectRidershipBound");
        end
        % Comment 4: layer-only removal (tracker row 25), at the smallest tau of
        % a layer-only run
        if any([runs.removal] == "layer")
            tl = min([runs([runs.removal] == "layer").tau]);
            figs = local_add(figs, opts, "4", "25", @() inspectLayerRemovalCurves(runs, Tau=tl, Folder=opts.Folder), "inspectLayerRemovalCurves");
            figs = local_add(figs, opts, "4", "25", @() inspectLayerRemovalScores(C, B, Folder=opts.Folder), "inspectLayerRemovalScores");
        end
    end
    % Scope "multi" ends here; otherwise the baseline's single-run figures
    if opts.Scope == "multi"
        return
    end
    R = runs([runs.isBaseline]).R;
else
    % One run: a run state, or read from its folder (loadRun.m)
    R = input;
    if ~isstruct(R)
        [R, m] = loadRun(string(R));
        R.manifest = m;
    end
end
% Comment 5: top-k agreement, ties and weighting (tracker rows 21, 23, 30)
figs = local_add(figs, opts, "5", "3, 21, 23", @() inspectTopkListSizes(R, Folder=opts.Folder), "inspectTopkListSizes");
figs = local_add(figs, opts, "5", "3, 21, 23, 30", @() inspectTopkAgreement(R, Folder=opts.Folder), "inspectTopkAgreement");
figs = local_add(figs, opts, "5", "30", @() inspectWeighting(R, Folder=opts.Folder), "inspectWeighting");
% Comment 6, as far as the run holds its parts (tracker rows 28 and 29)
if isfield(R.curves, "accessibilityGroups")
    figs = local_add(figs, opts, "6", "28", @() inspectAccessibilityCurves(R, Folder=opts.Folder), "inspectAccessibilityCurves");
end
if isfield(R.compare, "decomposition")
    figs = local_add(figs, opts, "6", "28", @() inspectDecomposition(R, Folder=opts.Folder), "inspectDecomposition");
end
if isfield(R.compare, "quadrants")
    figs = local_add(figs, opts, "6", "29", @() inspectQuadrants(R, Folder=opts.Folder), "inspectQuadrants");
end
end


function figs = local_add(figs, opts, comment, rows, fun, name)
%LOCAL_ADD  Draw one figure and record it.
%   figs = LOCAL_ADD(figs, opts, comment, rows, fun, name) calls fun, a
%   drawing function with its arguments bound that returns a struct with
%   figure, data and files, and appends to figs one element: the function
%   name, the comment, the tracker rows, the title (the summary of the H1
%   help line of name), out's data and files, and the figure, which is
%   closed instead when opts.Close is true.
out = fun();
% The title: the function's H1 help line without the function's name
h = help(name);
first = strtrim(extractBefore(string(h) + newline, newline));
first = strtrim(regexprep(first, "^\S+\s+", ""));
% The record; the figure is closed, or kept in it
f = struct("name", string(name), "comment", string(comment), "title", first, "rows", string(rows), ...
    "data", out.data, "files", out.files, "figure", gobjects(0));
if opts.Close
    close(out.figure);
else
    f.figure = out.figure;
end
figs(end + 1) = f;
end
