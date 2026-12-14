function [fig, difRatio, dA2B, dB2A] = alluvTopk(lNames, rNames, k, opts)
%ALLUVTOPK  Rank shifts and alluvial diagram between the top k of two orders.
%
%   [fig, difRatio, dA2B, dB2A] = ALLUVTOPK(lNames, rNames, k, opts) takes
%   two orders of the same stations, lNames (left) and rNames (right), best
%   first, and the union U of their top-k lists (u stations, k <= u <= 2k).
%   It returns the rank shift of every station of U,
%     dA2B  left rank minus right rank, U in the left order
%     dB2A  right rank minus left rank, U in the right order
%   (positive: the station ranks higher in the other order), and
%   difRatio = mean(dB2A(1:k)) / mean(dA2B(1:k)), the mean shift of the
%   right top k over that of the left top k. If opts.outputFigs is true, it
%   also draws the alluvial diagram of U in the current figure
%   (alluvialflow.m): each side lists U in its order, its top k first and
%   then the other stations of U by rank, each marked with its rank, and a
%   band joins each station's two positions. The labels drop the suffix
%   "_ <digits>" that tells apart stations of the same name
%   ("Wellington_ 3").
%
%   Rev1 (bosWashMain.m Section 7) and diagnosticFigures.m pass the
%   isolated order on the left and the connected order on the right, so
%   dA2B is the shift from isolated to connected (I->C) and dB2A that from
%   connected to isolated (C->I). rankShiftArrays.m computes the same
%   shifts for the pipeline, and testTopkDiagnostics.m checks the two
%   against each other. The RWBC diagrams are the panels of Fig. 3b, which
%   is assembled outside MATLAB (makeOutputs.m).
%
%   [...] = ALLUVTOPK(lNames, rNames, k) sets opts.outputFigs = true and
%   no other option, and alluvialflow.m then stops on the missing field
%   textLabels: every caller passes opts.
%
% INPUT
%   lNames, rNames  n-by-1 cell arrays of character vectors (or string
%                   arrays): the same n station names in two orders
%   k               number of top positions compared, k <= n
%   opts            struct: outputFigs (true to draw the diagram) and the
%                   options of alluvialflow.m (textLabels, rankFontSize,
%                   patchColors, pltTitle)
%
% OUTPUT
%   fig         figure of the diagram (alluvialflow.m), or [] if
%               opts.outputFigs is false
%   difRatio    mean(dB2A(1:k)) / mean(dA2B(1:k))
%   dA2B, dB2A  u-by-1 rank shifts, as above
%
% See also ALLUVIALFLOW, RANKSHIFTARRAYS, TOPKDIAGNOSTICS, DIAGNOSTICFIGURES.

% A is the left order, B the right order
A = lNames;
B = rNames;

% Find indices bi so that A(bi) = B: bi(j) is the left rank of the station
% at right rank j
[~, bi] = ismember(B, A);

% Find indices ai so that B(ai) = A: ai(i) is the right rank of the station
% at left rank i
[~, ai] = ismember(A, B);

% The union U of the two top-k lists, left top k first, and the u-by-u
% matrix of flows from left to right positions
uqlNames = unique([lNames(1:k); rNames(1:k)], "stable");
uqN = numel(uqlNames);
data = zeros(uqN);

% Ranks of U on the other side: AinBidx(c) is the left rank of the c-th
% station of U in the right order, BinAidx(r) the right rank of the r-th
% station of U in the left order. The labels list U in the left and in the
% right order, without the "_ <digits>" suffix.
AinBidx = bi(ismember(B, uqlNames));
BinAidx = ai(ismember(A, uqlNames));
lNamesk = regexprep(B(BinAidx), '_ \d+', '');
rNamesk = regexprep(A(AinBidx), '_ \d+', '');

% A station of U outside the top k of one side sits below that side's
% top k, at positions k+1, k+2, ... in its rank order there; as many
% stations overflow on each side
lOverIdx = find(BinAidx > k);
rOverIdx = find(AinBidx > k);
adjPos = (1:numel(rOverIdx)) + k;

[~,lSortIdx] = sort(BinAidx(lOverIdx), "ascend");
[~,rSortIdx] = sort(AinBidx(rOverIdx), "ascend");

% Positions in the diagram: AinBpos(c) is the left position of the c-th
% station of U in the right order. BinApos serves only as the loop count
% below; the line that sets its overflow entries assigns the sort
% permutation rather than positions, which affects nothing.
AinBpos = AinBidx;
BinApos = BinAidx;

BinApos(lOverIdx) = adjPos(lSortIdx);
AinBpos(rOverIdx(rSortIdx)) = adjPos;

% One unit of flow from each station's left position to its right position
for i = 1:numel(BinApos)
    data(AinBpos(i), i) = 1;
end

% Without opts: draw the diagram (alluvialflow.m then lacks textLabels)
if nargin < 4 || ~isstruct(opts)
    opts = struct; 
    opts.outputFigs = true;
end

% The diagram, each side marked with its ranks
if opts.outputFigs
    fig = alluvialflow(data, lNamesk, rNamesk, sort(AinBidx), sort(BinAidx), opts);
else
    fig = [];
end 

% Rank shifts of U in each order, and the ratio of their top-k means
dA2B = sort(AinBidx) - BinAidx; % change isolated to connected
dB2A = sort(BinAidx) - AinBidx; % change connected to isolated
difRatio = mean(dB2A(1:k))/mean(dA2B(1:k));

end