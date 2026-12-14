function orders = rankStations(metrics, cfg)
%RANKSTATIONS  Station orders by metric, layer and lens.
%
%   orders = RANKSTATIONS(metrics, cfg) is the fifth pipeline step
%   (NEC_main.m Section 5). For every metric name and every layer k it
%   orders the stations of S{k}, highest value first:
%     orders.(name).connected{k}  by the connected-lens value
%                                 (metrics.connectedInLayer(k).(name))
%     orders.(name).isolated{k}   by the isolated-lens value
%                                 (metrics.isolated(k).(name))
%   as indices into the stations of S{k}. These are the prioritization
%   orders of the stress tests (bosWashMain.m Section 7: G_C and S_C follow
%   the connected order, G_I and S_I the isolated one).
%
%   The settings cfg.ranking decide how ties are treated:
%     significantDigits  the values are rounded to this many significant
%                   digits before ranking (D20: 12), so that values that
%                   differ only by floating-point error are tied; Inf
%                   ranks the values as computed (Rev1). The metric values
%                   in R.metrics are not changed.
%     ties          "index": tied stations keep their node order, as
%                   MATLAB's stable sort leaves them (Rev1). "random": each
%                   permutation orders the stations of every tied block
%                   uniformly at random (D19).
%     permutations  number P of random orders under "random" (D19; 100 in
%                   the rev2 preset, D35)
%     seed          seed of the random orders (D19), recorded with the run
%
%   Under "index" every order is one column, [~, idx] = sort(v, "descend"),
%   which with significantDigits = Inf reproduces Rev1 bit for bit (tier 1).
%   The same single order, ties in node order, results under "random" with
%   P = 1: nothing is drawn.
%   Under "random" the P orders of a layer, metric and lens are drawn from
%   RandStream("threefry4x64_20", Seed=seed) on a substream of their own
%   (orders.info.draws.substream), so each draw can be repeated alone and
%   the draws of different lenses, layers and metrics are independent. The
%   substream follows the metric's place in necNames().metrics, not in
%   metrics.names, so a run of some metrics only (the experiment runner's
%   RWBC-only gravity runs, D43) draws the same orders as a run of all six
%   (tracker row 35). Permutation p is column p of rand(stream, n, P), so a
%   run with P permutations draws the first P orders of any run with more.
%   A metric outside necNames().metrics (tests) takes the substream of its
%   place in metrics.names.
%   Identical orders are kept once, and three fields describe the draws:
%     orders.(name).connected{k}        n-by-u distinct orders (u = 1 under
%                                       "index" or if the lens has no ties
%                                       in layer k); uint16 when drawn at
%                                       random (n <= 65,535), else double
%     orders.(name).connectedDraw{k}    P-by-1: the column each of the P
%                                       permutations drew (ones under "index")
%     orders.(name).connectedBlocks{k}  1-by-b sizes of the tied blocks
%                                       along the order (1 for a station
%                                       tied with no other); they sum to n
%   with the same fields for the isolated lens. Every column runs through
%   the same blocks in the same order, so two permutations differ only
%   inside tied blocks, and runStressTests.m evaluates only those states
%   anew. A NaN value ranks first, as in sort(v, "descend"), and NaN values
%   are tied with each other.
%
%   orders.info holds the settings, the generator, and the table draws:
%   one row per metric, layer and lens with its substream, stations, tied
%   stations, largest tied block and number of distinct orders.
%
%   Errors: rankStations:digits (significantDigits neither Inf nor a
%   positive integer), rankStations:ties (an unknown rule) and
%   rankStations:permutations (P not a positive integer under "random").
%
% INPUT
%   metrics  the station metrics R.metrics (stationMetrics.m): names, and
%            for every layer k the vectors isolated(k).(name) and
%            connectedInLayer(k).(name) over the stations of S{k}
%   cfg      configuration (necConfig): ranking (significantDigits, ties,
%            permutations, seed)
%
% See also STATIONMETRICS, RUNSTRESSTESTS, NECCONFIG.

% The tie settings, checked, and the number P of orders per lens.
rk = cfg.ranking;
digits = rk.significantDigits;
canon = necNames().metrics.name.';      % substreams follow this order
if ~(isinf(digits) && digits > 0) && ~(digits >= 1 && digits == round(digits))
    error("rankStations:digits", ...
        "ranking.significantDigits must be Inf or a positive integer, not %g.", digits);
end
switch rk.ties
    case "index"
        P = 1;
    case "random"
        P = rk.permutations;
        if ~(P >= 1 && P == round(P))
            error("rankStations:permutations", ...
                "Random tie-breaking (D19) needs ranking.permutations >= 1, not %g.", P);
        end
    otherwise
        error("rankStations:ties", "Unknown tie rule ""%s""; use ""index"" or ""random"".", rk.ties);
end
generator = "threefry4x64_20";          % of the random orders (D19)

% One row of orders.info.draws per metric, layer and lens.
names = metrics.names;
K = numel(metrics.isolated);
lenses = ["connected", "isolated"];
nRows = numel(names) * K * 2;
dMetric = strings(nRows, 1);
[dLayer, dSub, dN, dTied, dLargest, dOrders] = deal(zeros(nRows, 1));
dLens = strings(nRows, 1);
row = 0;

orders = struct();
% For every metric: its substream index jc (its place in necNames), then
% each lens (c = 1 connected, 2 isolated) and layer k.
for j = 1:numel(names)
    name = names(j);
    jc = find(canon == name, 1);
    if isempty(jc)
        jc = j;                          % a name outside necNames (tests)
    end
    o = struct();
    for c = 1:2
        [col, drawn, blocks] = deal(cell(K, 1));
        for k = 1:K
            % The lens's values over the stations of S{k}, rounded to
            % significantDigits (D20) and ranked highest first.
            if c == 1
                v = metrics.connectedInLayer(k).(name);
            else
                v = metrics.isolated(k).(name);
            end
            v = v(:);
            if ~isinf(digits)
                v = round(v, digits, "significant");
            end
            [vs, base] = sort(v, "descend");      % stable: ties in node order (Rev1)
            n = numel(v);
            % Tied blocks: runs of equal values (NaN tied with NaN) along
            % the order; bsz holds their sizes.
            same = [false; vs(2:end) == vs(1:end-1) | (isnan(vs(2:end)) & isnan(vs(1:end-1)))];
            blockId = cumsum(~same);
            bsz = accumarray(blockId, 1, [max([blockId; 0]), 1]).';
            sub = (jc - 1) * 2 * K + (k - 1) * 2 + c;  % substream of this metric, layer and lens
            % No tie to break, or a single order (P = 1): the sort's order.
            if P == 1 || all(bsz == 1)
                col{k} = base;
                drawn{k} = ones(P, 1);
            else
                % P random orders on this substream (D19): within each tied
                % block the stations follow column p of the draws; distinct
                % orders are kept once.
                s = RandStream(generator, "Seed", rk.seed);
                s.Substream = sub;
                U = rand(s, n, P);
                O = zeros(n, P);
                for p = 1:P
                    [~, q] = sortrows([blockId, U(:, p)]);   % blocks stay in place
                    O(:, p) = base(q);
                end
                [~, first, drawn{k}] = unique(O.', "rows", "stable");
                col{k} = O(:, first);
                if n <= intmax("uint16")
                    col{k} = uint16(col{k});          % a fourth of the memory
                end
            end
            blocks{k} = bsz;
            % This layer's row of the draws table.
            row = row + 1;
            dMetric(row) = name;
            dLayer(row) = k;
            dLens(row) = lenses(c);
            dSub(row) = sub;
            dN(row) = n;
            dTied(row) = sum(bsz(bsz > 1));
            dLargest(row) = max([bsz, 0]);
            dOrders(row) = size(col{k}, 2);
        end
        % The lens's orders, draws and blocks over all layers.
        o.(lenses(c)) = col;
        o.(lenses(c) + "Draw") = drawn;
        o.(lenses(c) + "Blocks") = blocks;
    end
    orders.(name) = o;
end

if P == 1
    dSub(:) = NaN;      % no random draws when P = 1
end
% The draws table, and the settings with the generator.
draws = table(dMetric, dLayer, dLens, dSub, dN, dTied, dLargest, dOrders, ...
    VariableNames=["metric", "layer", "lens", "substream", "nStations", "nTied", ...
    "largestBlock", "nOrders"]);
orders.info = struct("significantDigits", digits, "ties", rk.ties, "permutations", P, ...
    "seed", rk.seed, "generator", generator, "draws", draws);
end
