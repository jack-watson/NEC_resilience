function [componentEvolution, linksEvolution, fractionRemoved, info] = network_attack_sampled(G, attackStrategy, varargin)
%NETWORK_ATTACK_SAMPLED  Evaluate a node-removal attack at sampled stages.
%
%   [LCC, LINKS, FRACTION, INFO] =
%       domirank.network_attack_sampled(G, ATTACK)
%   removes the nodes of G in the order ATTACK and, at sampled stages,
%   evaluates the largest connected component of the surviving nodes
%   (domirank.get_component_size) and their adjacency mass
%   (domirank.get_link_size), each relative to its value before the
%   attack. G is a graph, digraph, or square adjacency matrix with N nodes
%   (domirank.to_adjacency). ATTACK holds at least N integers in 1:N, the
%   first N a permutation of 1:N (domirank.generate_attack); later entries
%   are not used.
%
%   Corrected mode (default) tracks surviving nodes with an active mask.
%   It evaluates the network after 0, S, 2S, ... removals, S the sampling
%   step, and after all N removals unless IncludeFinal is false.
%
%   LegacyPythonMode reproduces the uploaded Python routine's schedule and
%   zero-padded output as closely as practical: of floor(N/S)+1 entries,
%   those after 0, S, 2S, ... removals up to N-2 are evaluated and the
%   rest stay zero; FRACTION holds floor(N/S)+1 equally spaced values from
%   0 to 1, not the fraction removed, and IncludeFinal is ignored.
%
%   Name-value options:
%     Sampling         - number of removals between evaluations (default
%                        0). Zero uses 1 for N<100 and floor(N/100)
%                        otherwise.
%     Directed         - [] to infer (default), otherwise logical scalar;
%                        see domirank.to_adjacency.
%     Strong           - strong connectivity for directed graphs (default
%                        false).
%     IncludeFinal     - include the all-nodes-removed state (default true).
%     LegacyPythonMode - reproduce source behavior (default false).
%
%   Outputs, one entry per stage:
%     LCC      - column vector, largest-component size relative to the
%                intact network (0 for 0/0, NaN for a nonzero size over 0)
%     LINKS    - column vector, adjacency mass relative to the intact
%                network (likewise)
%     FRACTION - column vector, fraction of the N nodes removed
%     INFO     - struct with fields sampling (S), directed, strong,
%                legacyPythonMode, sampleCounts (nodes removed at each
%                stage; in legacy mode the nominal counts round(FRACTION*N))
%                and filledEntries (stages evaluated; not set when N is 0)
%   For a G without nodes, the three curves are empty.
%
%   Errors: domirank:InvalidAttack when ATTACK has fewer than N entries,
%   an entry that is not an integer in 1:N, or a repeated node among its
%   first N entries.
%
%   See also domirank.generate_attack, domirank.get_component_size,
%   domirank.get_link_size, domirank.optimal_sigma.

p = inputParser;
p.FunctionName = 'domirank.network_attack_sampled';
addParameter(p, 'Sampling', 0, @(x) isnumeric(x) && isscalar(x) && x >= 0 && x == floor(x));
addParameter(p, 'Directed', [], @(x) isempty(x) || (islogical(x) && isscalar(x)) || (isnumeric(x) && isscalar(x) && isfinite(x) && ismember(x, [0 1])));
addParameter(p, 'Strong', false, @(x) islogical(x) && isscalar(x));
addParameter(p, 'IncludeFinal', true, @(x) islogical(x) && isscalar(x));
addParameter(p, 'LegacyPythonMode', false, @(x) islogical(x) && isscalar(x));
parse(p, varargin{:});
opts = p.Results;

[A, meta] = domirank.to_adjacency(G, 'Directed', opts.Directed);
N = size(A,1);
attack = attackStrategy(:);
if numel(attack) < N || any(attack < 1 | attack > N | attack ~= floor(attack))
    error('domirank:InvalidAttack', 'AttackStrategy must contain at least N valid one-based node indices.');
end
attack = attack(1:N);
if numel(unique(attack)) ~= N
    error('domirank:InvalidAttack', 'The first N attack indices must be a permutation of 1:N.');
end

% Sampling step S: for 0, every removal below 100 nodes and every
% floor(N/100) removals otherwise.
sampling = opts.Sampling;
if sampling == 0
    if N < 100
        sampling = 1;
    else
        sampling = floor(N/100);
    end
end
sampling = max(sampling, 1);

info = struct('sampling', sampling, 'directed', meta.directed, ...
    'strong', opts.Strong, 'legacyPythonMode', opts.LegacyPythonMode, ...
    'sampleCounts', zeros(0,1));

if N == 0
    componentEvolution = zeros(0,1);
    linksEvolution = zeros(0,1);
    fractionRemoved = zeros(0,1);
    return;
end

% The intact network's largest component and adjacency mass, the
% denominators of the curves.
initialComponent = domirank.get_component_size(A, ...
    'Directed', meta.directed, 'Strong', opts.Strong);
initialLinks = domirank.get_link_size(A);

% Legacy mode: the Python schedule. The network after 0, S, 2S, ...
% removals up to N-2 fills floor(N/S)+1 preallocated entries; the rest
% stay zero.
if opts.LegacyPythonMode
    nOut = floor(N / sampling) + 1;
    componentEvolution = zeros(nOut,1);
    linksEvolution = zeros(nOut,1);
    active = true(N,1);
    j = 1;
    for i0 = 0:(N-2)
        if mod(i0, sampling) == 0
            if i0 == 0
                componentEvolution(j) = safe_ratio(domirank.get_component_size(A, ...
                    'Directed', meta.directed, 'Strong', opts.Strong, 'ActiveMask', active), initialComponent);
                linksEvolution(j) = safe_ratio(domirank.get_link_size(A, 'ActiveMask', active), initialLinks);
            else
                lower = i0 - sampling + 1;
                upper = i0;
                active(attack(lower:upper)) = false;
                componentEvolution(j) = safe_ratio(domirank.get_component_size(A, ...
                    'Directed', meta.directed, 'Strong', opts.Strong, 'ActiveMask', active), initialComponent);
                linksEvolution(j) = safe_ratio(domirank.get_link_size(A, 'ActiveMask', active), initialLinks);
            end
            j = j + 1;
        end
    end
    fractionRemoved = linspace(0, 1, nOut).';
    info.sampleCounts = round(fractionRemoved .* N);
    info.filledEntries = j - 1;
    return;
end

% Corrected mode: stages after 0, S, 2S, ... removals and after all N,
% the last left out when IncludeFinal is false.
sampleCounts = (0:sampling:N).';
if sampleCounts(end) ~= N
    sampleCounts(end+1,1) = N;
end
if ~opts.IncludeFinal && sampleCounts(end) == N
    sampleCounts(end) = [];
end

componentEvolution = zeros(numel(sampleCounts),1);
linksEvolution = zeros(numel(sampleCounts),1);
active = true(N,1);
previousCount = 0;
for k = 1:numel(sampleCounts)
    count = sampleCounts(k);
    if count > previousCount
        active(attack(previousCount+1:count)) = false;
    end
    componentEvolution(k) = safe_ratio(domirank.get_component_size(A, ...
        'Directed', meta.directed, 'Strong', opts.Strong, 'ActiveMask', active), initialComponent);
    linksEvolution(k) = safe_ratio(domirank.get_link_size(A, 'ActiveMask', active), initialLinks);
    previousCount = count;
end
fractionRemoved = sampleCounts ./ N;
info.sampleCounts = sampleCounts;
info.filledEntries = numel(sampleCounts);
end

function y = safe_ratio(x, denominator)
%SAFE_RATIO  X/DENOMINATOR; 0 for 0/0 and NaN for X/0 with X nonzero.
%   Y = SAFE_RATIO(X, DENOMINATOR) divides two numeric scalars.
if denominator == 0
    if x == 0
        y = 0;
    else
        y = NaN;
    end
else
    y = x / denominator;
end
end
