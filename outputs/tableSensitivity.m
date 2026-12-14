function out = tableSensitivity(C, R, opts)
%TABLESENSITIVITY  Supplementary Table 4's layout for a set of configurations.
%
%   out = TABLESENSITIVITY(C, R) summarizes the comparison of
%   compareConfigurations.m for the display items of comments 3-4, one row
%   per configuration in the order of C.runs (runSet.m's order), each value
%   the mean over the 15 systems, in the columns of Supplementary Table 4
%   (Rev1 Supplement S4):
%     Configuration      label of the run (runSet.m), e.g. "tau 2, layer
%                        only"; ", weighted DomiRank" or ", RWBC only" ends
%                        the label of a run whose DomiRank adjacency is not
%                        the preset's or that has fewer metrics than the
%                        set (D50)
%     tau                transfer penalty in cost units (ledger D4: one hop
%                        costs 1.01-1.26, so roughly hops)
%     ridership, removal connected ridership rule and removal mode
%     tau<Scale>Min, tau<Scale>Max   tau in minutes, the range over the
%                        systems of each scale (Urban, Regional, Intercity;
%                        below)
%     rhoC0, rhoI0       Spearman correlation of the connected and isolated
%                        rankings with the baseline's
%     OC0, OI0           top-K overlap with the baseline's lists (K = C.K,
%                        10 by default; percent)
%     rhoIC, OIC         agreement of the run's isolated and connected
%                        rankings: Spearman and top-K overlap (percent)
%     RC, RI             corridor recovery score rho_r under the connected
%                        and isolated orders
%     DC, DI             corridor failure-phase criticality D_f
%     RClocal, RIlocal   local recovery score rho_r of the focal system S^k
%                        under the connected and isolated orders
%     DClocal, DIlocal   local failure-phase criticality D_f of S^k (the
%                        local columns of Supplementary Table 6, audit A8;
%                        the isolated ones are the same in every
%                        configuration of comments 3-4, since neither the
%                        isolated rankings nor S^k depend on tau, the
%                        ridership rule or the removal mode)
%     crossShare         share of the corridor's modeled trips between
%                        systems (percent; the reported rule, D21)
%   for one metric (default "RWBC", as Supplementary Table 4) and one
%   performance measure (default "efficiency"). The statistics follow
%   compareConfigurations.m (tie-aware Spearman and within-run statistics
%   under D19; overlaps with the baseline with tied stations in node order
%   in both runs, the rule of D63). A run
%   that lacks the metric (a run of some metrics only, D43) has NaN in the
%   columns rhoC0 to DIlocal.
%
%   Minutes. tau is converted from cost units with each system's minutes
%   per cost unit, the median over its links of (segment_km / speed) /
%   cost, where cost is the link's weight, rescale(segment_km, 1, 2) on the
%   corridor, and speed the average operating speed of the system's scale
%   in necNames().speeds (ledger D4: heavy rail 17.9 mph, commuter rail
%   30.0 mph, Amtrak NEC 75 mph; the author's choice of 6 Nov 2026). R is a
%   run of the set, whose layers S{k} carry the links; out.minutes holds
%   each system's speed and minutes per cost unit, so the conversion can
%   be checked, and the Speeds option sets the speed of each scale.
%
%   out = TABLESENSITIVITY(C, R, Name=Value) sets
%     Metric, Measure   as above: a label of necNames().metrics.abbrev and
%                       a name of necNames().measures
%     Speeds            table like necNames().speeds (scaleLabel, mph), one
%                       row per scale (default necNames().speeds)
%     DropConstant      [true] leave out of the printed table the columns
%                       from rho_C0 on that are the same in every row (the
%                       isolated rankings' stability, 1 and 100%, in the
%                       comment 3-4 configurations), when it has more than
%                       one row; out.table keeps them, and out.dropped and
%                       the files' comment line list them
%     Folder, Name      write <Folder>/<Name>.csv, _display.csv and .tex
%                       (writeTableFiles.m; default name "TableSensitivity")
%
%   Errors: tableSensitivity:speed (no speed for a system's scale) and
%   tableSensitivity:measure (no scores of the measure and metric in C).
%
% INPUT
%   C   compareConfigurations of a run set: runs, rankings, scores and
%       baseline
%   R   a run of the set (makeConfigurationOutputs.m passes the baseline),
%       for its layers R.net.layers and R.net.S
%
% OUTPUT  out, a struct:
%   table    the columns above at full precision; its Description names
%            the metric, the measure and the baseline
%   display  the printed table: tau ranges in minutes to one decimal (one
%            value where a scale's range is narrower than 0.05, "0" at tau
%            0), correlations to three decimals, overlaps and the
%            cross-system share to one, scores to four
%   minutes  one row per system: system, scale, mph, minutesPerUnit
%   dropped  the columns left out, as "<column> = <value>"
%   files    the three paths written (empty without Folder)
%
% See also COMPARECONFIGURATIONS, RUNSET, MAKECONFIGURATIONOUTPUTS,
%          FIGURETRANSFERREMOVAL, NECNAMES.

arguments
    C (1,1) struct
    R (1,1) struct
    opts.Metric (1,1) string = "RWBC"
    opts.Measure (1,1) string = "efficiency"
    opts.Speeds table = necNames().speeds
    opts.DropConstant (1,1) logical = true
    opts.Folder (1,1) string = ""
    opts.Name (1,1) string = "TableSensitivity"
end

% Names, and the layers of the run R
nm = necNames();
L = R.net.layers;
K = height(L);

% Minutes per cost unit, by system (ledger D4): the median over the
% layer's links of the minutes a link takes at its scale's speed, per
% unit of its cost (Weight)
mpu = nan(K, 1);
mph = nan(K, 1);
for k = 1:K
    v = opts.Speeds.mph(opts.Speeds.scaleLabel == L.scaleLabel(k));
    if isempty(v)
        error("tableSensitivity:speed", "No speed for scale %s.", L.scaleLabel(k));
    end
    e = R.net.S{k}.Edges;
    kmPerMin = v * 1.609344 / 60;
    mpu(k) = median((e.segment_km ./ kmPerMin) ./ e.Weight, "omitnan");
    mph(k) = v;
end
minutes = table(L.name, L.scaleLabel, mph, mpu, VariableNames=["system", "scale", "mph", "minutesPerUnit"]);

% The set's runs, its rankings of the metric and its scores of the
% metric and measure
runs = C.runs;
n = height(runs);
rk = C.rankings(C.rankings.metric == opts.Metric, :);
sc = C.scores(C.scores.metric == opts.Metric & C.scores.measure == opts.Measure, :);
if isempty(sc)
    error("tableSensitivity:measure", "No %s scores for %s in the comparison.", opts.Measure, opts.Metric);
end
% Configuration columns, and tau in minutes: its range over the systems
% of each scale
T = table(runs.label, runs.tau, runs.ridership, runs.removal, VariableNames=["Configuration", "tau", "ridership", "removal"]);
scl = ["Urban", "Regional", "Intercity"];
for s = 1:3
    m = mpu(L.scaleLabel == scl(s));
    T.("tau" + scl(s) + "Min") = runs.tau * min(m);
    T.("tau" + scl(s) + "Max") = runs.tau * max(m);
end
% Means over the systems of each run: rankings against the baseline's,
% the run's own lens agreement, and the corridor and local scores of each
% phase
f = ["rhoC0", "rhoI0", "OC0", "OI0", "rhoIC", "OIC", "RC", "RI", "DC", "DI", ...
    "RClocal", "RIlocal", "DClocal", "DIlocal"];
V = nan(n, numel(f));
for i = 1:n
    r = rk(rk.id == runs.id(i), :);
    rec = sc(sc.id == runs.id(i) & sc.phase == "recovery", :);
    fail = sc(sc.id == runs.id(i) & sc.phase == "failure", :);
    V(i, :) = [mean(r.spearmanC0), mean(r.spearmanI0), 100 * mean(r.overlapC0), 100 * mean(r.overlapI0), ...
        mean(r.spearmanIC), 100 * mean(r.overlapIC), mean(rec.G_C), mean(rec.G_I), ...
        mean(fail.G_C), mean(fail.G_I), mean(rec.S_C), mean(rec.S_I), mean(fail.S_C), mean(fail.S_I)];
end
for j = 1:numel(f)
    T.(f(j)) = V(:, j);
end
% The reported cross-system share (D21), in percent
T.crossShare = 100 * runs.crossShare;
T.Properties.Description = sprintf("%s, %s; means over %d systems; baseline %s", ...
    opts.Metric, opts.Measure, K, C.baseline);

% As printed
rng = @(lo, hi) local_range(lo, hi);
D = table(T.Configuration, compose("%g", T.tau), rng(T.tauUrbanMin, T.tauUrbanMax), ...
    rng(T.tauRegionalMin, T.tauRegionalMax), rng(T.tauIntercityMin, T.tauIntercityMax), ...
    compose("%.3f", T.rhoC0), compose("%.3f", T.rhoI0), compose("%.1f", T.OC0), compose("%.1f", T.OI0), ...
    compose("%.3f", T.rhoIC), compose("%.1f", T.OIC), compose("%.4f", T.RC), compose("%.4f", T.RI), ...
    compose("%.4f", T.DC), compose("%.4f", T.DI), compose("%.4f", T.RClocal), compose("%.4f", T.RIlocal), ...
    compose("%.4f", T.DClocal), compose("%.4f", T.DIlocal), compose("%.1f", T.crossShare), ...
    VariableNames=["Configuration", "tau", "tau min urban", "tau min regional", "tau min intercity", ...
    "r_s C0", "r_s I0", "O C0", "O I0", "r_s IC", "O IC", "rho_r C", "rho_r I", "D_f C", "D_f I", ...
    "rho_r C local", "rho_r I local", "D_f C local", "D_f I local", "Cross-system (%)"]);
% Columns from r_s C0 on that are the same in every row leave the
% printed table (DropConstant)
dropped = strings(1, 0);
if opts.DropConstant && n > 1
    for v = string(D.Properties.VariableNames(6:end))
        if isscalar(unique(D.(v)))
            dropped(end + 1) = v + " = " + D.(v)(1); %#ok<AGROW>
            D.(v) = [];
        end
    end
end
% The comment line of the files, with the columns left out
note = sprintf("Configurations (tableSensitivity.m): %s, %s, means over %d systems; baseline %s", ...
    opts.Metric, nm.measures.label(nm.measures.name == opts.Measure), K, C.baseline);
if ~isempty(dropped)
    note = note + "; same in every row: " + strjoin(dropped, ", ");
end
out = struct("table", T, "display", D, "minutes", minutes, "dropped", dropped, ...
    "files", writeTableFiles(T, D, opts.Folder, opts.Name, note));
end


function s = local_range(lo, hi)
%LOCAL_RANGE  tau in minutes over a scale's systems, as printed.
%   lo and hi hold the smallest and largest value of each row; s is a
%   string array of their size: "0" where hi is 0, one value to one
%   decimal where the range is narrower than 0.05, else "lo-hi" with
%   an en dash.
s = strings(size(lo));
for i = 1:numel(lo)
    if hi(i) == 0
        s(i) = "0";
    elseif abs(hi(i) - lo(i)) < 0.05
        s(i) = sprintf("%.1f", lo(i));
    else
        s(i) = sprintf("%.1f%s%.1f", lo(i), char(8211), hi(i));
    end
end
end
