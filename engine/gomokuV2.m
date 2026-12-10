function [x, y] = gomokuV2(A, pl, lineLength)
if nargin < 3 || isempty(lineLength), lineLength = 5; end
[R, C] = size(A);
e = find(A == 0, 1);
if isempty(e), x = -1; y = -1; return; end
[y, x] = ind2sub([R C], e);
if ~any(A(:)), x = ceil(C/2); y = ceil(R/2); return; end

P = params(lineLength, R, C);
P.t0 = tic;

N = analyze(A, pl, P, false);
if any(N.myWin(:)), [y, x] = firstCell(N.myWin); return; end

opWins = find(N.opWin);
if isscalar(opWins), [y, x] = ind2sub([R C], opWins); return; end

if isempty(opWins)
    [found, m] = vcf(A, pl, P.vcfDepth, P);
    if found, [y, x] = ind2sub([R C], m); return; end
    moves = topMoves(A, N, P.rootK);
else
    moves = opWins;
end
if isempty(moves), return; end
[y, x] = ind2sub([R C], moves(1));
if isscalar(moves), return; end

ranked = moves;
for depth = 1:P.maxDepth
    if toc(P.t0) > P.softTime, break; end
    [scores, aborted] = searchRoot(A, pl, ranked, depth, P);
    if aborted, break; end
    [~, order] = sort(scores, 'descend');
    ranked = ranked(order);
    if scores(order(1)) >= P.WIN - 100, break; end
end

op = 3 - pl;
for i = 1:numel(ranked)
    if toc(P.t0) > P.hardTime, break; end
    B = A; B(ranked(i)) = pl;
    if ~vcf(B, op, P.vcfDepth, P)
        [y, x] = ind2sub([R C], ranked(i)); return;
    end
end
[y, x] = ind2sub([R C], ranked(1));
end

function P = params(L, R, C)
P.L = L;
P.dirs = {};
if C >= L, P.dirs{end+1} = ones(1, L); end
if R >= L, P.dirs{end+1} = ones(L, 1); end
if R >= L && C >= L
    P.dirs{end+1} = eye(L);
    P.dirs{end+1} = fliplr(eye(L));
end
if L == 5
    P.orderMine = [1 12 150 2500 1e6 1e7];
    P.orderTheirs = [1 10 120 2000 5e5 1e7];
    P.evalMine = [0 1 12 200 1e4 1e6];
    P.evalTheirs = [0 1 10 80 1e3 1e6];
else
    P.orderMine = 12 .^ (0:L);
    P.orderTheirs = 10 .^ (0:L);
    P.evalMine = [0 12 .^ (0:L-1)];
    P.evalTheirs = [0 10 .^ (0:L-1)];
end
P.WIN = 1e8;
P.rootK = 14;
P.innerK = 8;
P.maxDepth = 8;
P.maxPly = 20;
P.vcfDepth = 10;
P.vcfWidth = 10;
P.softTime = 0.12;
P.hardTime = 0.22;
end

function N = analyze(A, p, P, withFours)
mine = double(A == p);
theirs = double(A == 3 - p);
empty = A == 0;
L = P.L;
winHit = zeros(size(A));
lossHit = zeros(size(A));
fourHit = zeros(size(A));
cellScore = zeros(size(A));
ev = 0;
for d = 1:numel(P.dirs)
    K = P.dirs{d};
    cm = conv2(mine, K, 'valid');
    co = conv2(theirs, K, 'valid');
    onlyMine = co == 0;
    onlyTheirs = cm == 0;
    w = reshape(P.orderMine(cm + 1), size(cm)) .* onlyMine + reshape(P.orderTheirs(co + 1), size(co)) .* onlyTheirs;
    cellScore = cellScore + conv2(w, K, 'full');
    ev = ev + sum(P.evalMine(cm(onlyMine) + 1)) - sum(P.evalTheirs(co(onlyTheirs) + 1));
    winHit = winHit + conv2(double(onlyMine & cm == L - 1), K, 'full');
    lossHit = lossHit + conv2(double(onlyTheirs & co == L - 1), K, 'full');
    if withFours
        fourHit = fourHit + conv2(double(onlyMine & cm == L - 2), K, 'full');
    end
end
N.myWin = winHit > 0 & empty;
N.opWin = lossHit > 0 & empty;
N.myFour = fourHit > 0 & empty;
N.cellScore = cellScore;
N.ev = ev;
end

function moves = topMoves(A, N, K)
near = conv2(double(A ~= 0), ones(5), 'same') > 0 & A == 0;
idx = find(near);
[~, order] = sort(N.cellScore(idx), 'descend');
moves = idx(order(1:min(K, numel(order))));
end

function [scores, aborted] = searchRoot(A, p, moves, depth, P)
scores = -inf(numel(moves), 1);
aborted = false;
alpha = -inf;
for i = 1:numel(moves)
    B = A; B(moves(i)) = p;
    [v, aborted] = negamax(B, 3 - p, depth - 1, -inf, -alpha, 1, P);
    if aborted, return; end
    scores(i) = -v;
    alpha = max(alpha, scores(i));
end
end

function [best, aborted] = negamax(A, p, depth, alpha, beta, ply, P)
best = -inf;
aborted = toc(P.t0) > P.hardTime;
if aborted, return; end
N = analyze(A, p, P, false);
if any(N.myWin(:)), best = P.WIN - ply; return; end
opWins = find(N.opWin);
if numel(opWins) >= 2, best = -(P.WIN - ply - 1); return; end
if isscalar(opWins)
    if ply >= P.maxPly, best = N.ev; return; end
    moves = opWins;
    nextDepth = depth;
else
    if depth <= 0, best = N.ev; return; end
    moves = topMoves(A, N, P.innerK);
    nextDepth = depth - 1;
    if isempty(moves), best = 0; return; end
end
for i = 1:numel(moves)
    B = A; B(moves(i)) = p;
    [v, aborted] = negamax(B, 3 - p, nextDepth, -beta, -alpha, ply + 1, P);
    if aborted, return; end
    v = -v;
    if v > best, best = v; end
    if v > alpha, alpha = v; end
    if alpha >= beta, return; end
end
end

function [found, move] = vcf(A, p, depth, P)
found = false;
move = 0;
if depth <= 0 || toc(P.t0) > P.hardTime, return; end
N = analyze(A, p, P, true);
if any(N.myWin(:)), found = true; move = find(N.myWin, 1); return; end
if any(N.opWin(:)), return; end
cells = find(N.myFour);
[~, order] = sort(N.cellScore(cells), 'descend');
cells = cells(order(1:min(P.vcfWidth, numel(order))));
for i = 1:numel(cells)
    B = A; B(cells(i)) = p;
    W = analyze(B, p, P, false);
    replies = find(W.myWin);
    if numel(replies) >= 2
        found = true; move = cells(i); return;
    end
    if isscalar(replies)
        B(replies) = 3 - p;
        if vcf(B, p, depth - 1, P)
            found = true; move = cells(i); return;
        end
    end
end
end

function [r, c] = firstCell(mask)
[r, c] = find(mask, 1);
end
