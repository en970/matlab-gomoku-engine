function [x, y, info] = gomokuV4(A, pl, lineLength, opts)
if nargin < 3 || isempty(lineLength), lineLength = 5; end
if nargin < 4, opts = struct(); end
[R, C] = size(A);
info = struct('stage', '', 'depth', 0, 'nodes', 0, 'vcfNodes', 0, 'threat', 0, ...
    'safety', '', 'error', '', 'tSearch', 0, 'tTotal', 0);
e = find(A == 0, 1);
if isempty(e), x = -1; y = -1; return; end
[y, x] = ind2sub([R C], e);
if ~any(A(:)), x = ceil(C/2); y = ceil(R/2); info.stage = 'centre'; return; end

P = params(lineLength, R, C, opts);
t0 = tic;
op = 3 - pl;
nodes = 0;
vcfNodes = 0;
best = sub2ind([R C], y, x);
try
    decide();
catch err
    info.error = err.message;
end
[y, x] = ind2sub([R C], best);
info.nodes = nodes;
info.vcfNodes = vcfNodes;
info.tTotal = toc(t0);

    function decide()
        N = analyze(A, pl, P, true);
        if ~isempty(N.win), best = N.win(1); info.stage = 'win'; return; end
        opWins = N.loss;
        if isscalar(opWins), best = opWins; info.stage = 'block'; return; end
        if numel(opWins) > 1
            best = opWins(1); info.stage = 'lost';
            moves = opWins;
        else
            [s, m] = vcf(A, pl, P.vcfDepth, P.searchTime / 2);
            if s == 1, best = m; info.stage = 'vcf'; return; end
            moves = unique([N.cand(1:min(P.rootK, end)); N.four], 'stable');
            best = moves(1);
            if P.useThreat
                info.threat = vcf(A, op, P.vcfDepth, P.searchTime / 2);
            end
            if info.threat == 1
                info.stage = 'defend';
                moves = keepSafest(moves, P.searchTime);
                best = moves(1);
            else
                info.stage = 'search';
            end
        end
        if isscalar(moves), return; end

        ranked = moves;
        for depth = 1:P.maxDepth
            if toc(t0) > P.deepenStop, break; end
            [scores, aborted] = searchRoot(ranked, depth);
            if aborted, break; end
            [~, order] = sort(scores, 'descend');
            ranked = ranked(order);
            best = ranked(1);
            info.depth = depth;
            if scores(order(1)) >= P.WIN - 100 || scores(order(1)) <= -P.WIN + 100, break; end
        end
        info.tSearch = toc(t0);

        if P.useSafety && info.threat ~= 1 && ~strcmp(info.stage, 'lost')
            [best, info.safety] = firstSafe(ranked, P.totalTime);
        end
    end

    function moves = keepSafest(moves, deadline)
        status = zeros(numel(moves), 1);
        for i = 1:numel(moves)
            B = A; B(moves(i)) = pl;
            status(i) = vcf(B, op, P.vcfDepth, deadline);
        end
        if any(status == -1)
            moves = moves(status == -1);
        elseif any(status == 0)
            moves = moves(status == 0);
        end
    end

    function [move, verdict] = firstSafe(ranked, deadline)
        move = ranked(1);
        verdict = 'timeout';
        firstUnknown = 0;
        for i = 1:numel(ranked)
            if toc(t0) > deadline, break; end
            B = A; B(ranked(i)) = pl;
            s = vcf(B, op, P.vcfDepth, deadline);
            if s == -1
                move = ranked(i);
                verdict = sprintf('refuted@%d', i);
                return;
            end
            if s == 0 && firstUnknown == 0, firstUnknown = ranked(i); end
        end
        if firstUnknown > 0
            move = firstUnknown;
            verdict = 'unknown';
        elseif toc(t0) <= deadline
            verdict = 'all_lose';
        end
    end

    function [scores, aborted] = searchRoot(moves, depth)
        scores = -inf(numel(moves), 1);
        aborted = false;
        alpha = -inf;
        for i = 1:numel(moves)
            B = A; B(moves(i)) = pl;
            [v, aborted] = negamax(B, op, depth - 1, -inf, -alpha, 1);
            if aborted, return; end
            scores(i) = -v;
            alpha = max(alpha, scores(i));
        end
    end

    function [value, aborted] = negamax(B, p, depth, alpha, beta, ply)
        value = -inf;
        nodes = nodes + 1;
        aborted = nodes > P.maxNodes || toc(t0) > P.searchTime;
        if aborted, return; end
        M = analyze(B, p, P, false);
        if ~isempty(M.win), value = P.WIN - ply; return; end
        threats = M.loss;
        if numel(threats) >= 2, value = -(P.WIN - ply - 1); return; end
        if isscalar(threats)
            if ply >= P.maxPly, value = M.ev; return; end
            children = threats;
            nextDepth = depth;
        else
            if depth <= 0, value = M.ev; return; end
            children = M.cand(1:min(P.innerK, end));
            nextDepth = depth - 1;
            if isempty(children), value = 0; return; end
        end
        for i = 1:numel(children)
            Bc = B; Bc(children(i)) = p;
            [v, aborted] = negamax(Bc, 3 - p, nextDepth, -beta, -alpha, ply + 1);
            if aborted, return; end
            v = -v;
            if v > value, value = v; end
            if v > alpha, alpha = v; end
            if alpha >= beta, return; end
        end
    end

    function [status, move] = vcf(B, p, depth, deadline)
        status = 0;
        move = 0;
        vcfNodes = vcfNodes + 1;
        if toc(t0) > deadline, return; end
        M = analyze(B, p, P, true);
        if ~isempty(M.win), status = 1; move = M.win(1); return; end
        if ~isempty(M.loss), return; end
        cells = M.four;
        if isempty(cells), status = -1; return; end
        if depth <= 0, return; end
        status = -1;
        for i = 1:numel(cells)
            Bc = B; Bc(cells(i)) = p;
            W = analyze(Bc, p, P, false);
            replies = W.win;
            if numel(replies) >= 2
                status = 1; move = cells(i); return;
            end
            if isscalar(replies)
                Bc(replies) = 3 - p;
                s = vcf(Bc, p, depth - 1, deadline);
                if s == 1, status = 1; move = cells(i); return; end
                if s == 0, status = 0; end
            end
        end
    end
end

function P = params(L, R, C, opts)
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
P.vcfDepth = 12;
P.searchTime = 0.2;
P.totalTime = 0.22;
P.maxNodes = inf;
P.margin = 6;
P.useThreat = true;
P.useSafety = true;
P.deepenStop = 0.12;
names = fieldnames(opts);
for i = 1:numel(names), P.(names{i}) = opts.(names{i}); end
end

function N = analyze(A, p, P, withFours)
[R, C] = size(A);
occupied = A ~= 0;
rows = find(any(occupied, 2));
cols = find(any(occupied, 1));
r0 = max(1, rows(1) - P.margin); r1 = min(R, rows(end) + P.margin);
c0 = max(1, cols(1) - P.margin); c1 = min(C, cols(end) + P.margin);
S = A(r0:r1, c0:c1);
mine = double(S == p);
theirs = double(S == 3 - p);
L = P.L;
hits = zeros(size(S));
cellScore = zeros(size(S));
ev = 0;
for d = 1:numel(P.dirs)
    K = P.dirs{d};
    if size(S,1) < size(K,1) || size(S,2) < size(K,2), continue; end
    cm = conv2(mine, K, 'valid');
    co = conv2(theirs, K, 'valid');
    onlyMine = co == 0;
    onlyTheirs = cm == 0;
    w = reshape(P.orderMine(cm + 1), size(cm)) .* onlyMine + reshape(P.orderTheirs(co + 1), size(co)) .* onlyTheirs;
    cellScore = cellScore + conv2(w, K, 'full');
    ev = ev + sum(P.evalMine(cm(onlyMine) + 1)) - sum(P.evalTheirs(co(onlyTheirs) + 1));
    flags = (onlyMine & cm == L - 1) + 64 * (onlyTheirs & co == L - 1);
    if withFours
        flags = flags + 4096 * (onlyMine & cm == L - 2);
    end
    hits = hits + conv2(flags, K, 'full');
end
empty = S == 0;
near = conv2(double(~empty), ones(5), 'same') > 0 & empty;
N.win = toFull(find(mod(hits, 64) > 0 & empty));
N.loss = toFull(find(mod(floor(hits / 64), 64) > 0 & empty));
fourCells = find(hits >= 4096 & empty);
[~, order] = sort(cellScore(fourCells), 'descend');
N.four = toFull(fourCells(order));
nearCells = find(near);
[~, order] = sort(cellScore(nearCells), 'descend');
N.cand = toFull(nearCells(order));
N.ev = ev;

    function idx = toFull(sub)
        [rr, cc] = ind2sub(size(S), sub);
        idx = (cc + c0 - 2) * R + rr + r0 - 1;
    end
end
