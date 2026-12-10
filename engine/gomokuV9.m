function [x, y, info] = gomokuV9(A, pl, lineLength, opts)
if nargin < 3 || isempty(lineLength), lineLength = 5; end
if nargin < 4, opts = struct(); end
[R, C] = size(A);
info = struct('stage', '', 'depth', 0, 'nodes', 0, 'vcfNodes', 0, 'threat', 0, ...
    'safety', '', 'error', '', 'tSearch', 0, 'tTotal', 0);
e = find(A == 0, 1);
if isempty(e), x = -1; y = -1; return; end
[y, x] = ind2sub([R C], e);
if ~any(A(:)), x = ceil(C/2); y = ceil(R/2); info.stage = 'centre'; return; end

P = params(lineLength, opts);
t0 = tic;
op = 3 - pl;
L = lineLength;
nodes = 0;
vcfNodes = 0;
best = e;
board = A(:);
G = geometry(R, C, L);
W = size(G.cells, 1);
count1 = zeros(W, 1);
count2 = zeros(W, 1);
nearCount = zeros(R * C + 1, 1);
score1 = 0;
score2 = 0;

try
    if W > 0
        setup();
        decide();
    else
        best = simpleMove(A, pl, L);
    end
catch err
    info.error = err.message;
    best = simpleMove(A, pl, L);
end
if P.selfCheck && W > 0
    stones = board(G.cells);
    info.drift = max([abs(score1 - sum(windowValue(sum(stones == 1, 2), sum(stones == 2, 2)))), ...
        abs(score2 - sum(windowValue(sum(stones == 2, 2), sum(stones == 1, 2)))), ...
        any(count1 ~= sum(stones == 1, 2)) * inf, any(board ~= A(:)) * inf]);
end
if board(best) ~= 0 || A(best) ~= 0, best = e; end
[y, x] = ind2sub([R C], best);
info.nodes = nodes;
info.vcfNodes = vcfNodes;
info.tTotal = toc(t0);

    function setup()
        stones = board(G.cells);
        count1 = sum(stones == 1, 2);
        count2 = sum(stones == 2, 2);
        score1 = sum(windowValue(count1, count2));
        score2 = sum(windowValue(count2, count1));
        occupied = find(board ~= 0);
        for k = 1:numel(occupied)
            nb = G.neighbours(occupied(k), :);
            nearCount(nb) = nearCount(nb) + 1;
        end
    end

    function v = windowValue(mine, theirs)
        v = P.evalMine(mine + 1) .* (theirs == 0) - P.evalTheirs(theirs + 1) .* (mine == 0);
    end

    function place(cell, p)
        ws = G.cellWindowPad(cell, :);
        ws = ws(ws <= W)';
        a = count1(ws); b = count2(ws);
        before1 = sum(windowValue(a, b)); before2 = sum(windowValue(b, a));
        if p == 1, a = a + 1; count1(ws) = a; else, b = b + 1; count2(ws) = b; end
        score1 = score1 + sum(windowValue(a, b)) - before1;
        score2 = score2 + sum(windowValue(b, a)) - before2;
        board(cell) = p;
        nb = G.neighbours(cell, :);
        nearCount(nb) = nearCount(nb) + 1;
    end

    function remove(cell, p)
        ws = G.cellWindowPad(cell, :);
        ws = ws(ws <= W)';
        a = count1(ws); b = count2(ws);
        before1 = sum(windowValue(a, b)); before2 = sum(windowValue(b, a));
        if p == 1, a = a - 1; count1(ws) = a; else, b = b - 1; count2(ws) = b; end
        score1 = score1 + sum(windowValue(a, b)) - before1;
        score2 = score2 + sum(windowValue(b, a)) - before2;
        board(cell) = 0;
        nb = G.neighbours(cell, :);
        nearCount(nb) = nearCount(nb) - 1;
    end

    function [mine, theirs] = counts(p)
        if p == 1, mine = count1; theirs = count2; else, mine = count2; theirs = count1; end
    end

    function cells = emptyCellsOf(windowMask)
        if ~any(windowMask), cells = zeros(0, 1); return; end
        cells = G.cells(windowMask, :);
        cells = cells(:);
        cells = unique(cells(board(cells) == 0));
    end

    function cells = winningCells(p)
        [mine, theirs] = counts(p);
        cells = emptyCellsOf(mine == L - 1 & theirs == 0);
    end

    function cells = fourCells(p)
        [mine, theirs] = counts(p);
        cells = emptyCellsOf(mine == L - 2 & theirs == 0);
        cells = orderCells(cells, p);
    end

    function cells = candidates(p, k)
        cells = find(nearCount(1:end-1) > 0 & board == 0);
        cells = orderCells(cells, p);
        cells = cells(1:min(k, numel(cells)));
    end

    function cells = orderCells(cells, p)
        if numel(cells) < 2, return; end
        [mine, theirs] = counts(p);
        value = [P.orderMine(mine + 1) .* (theirs == 0) + P.orderTheirs(theirs + 1) .* (mine == 0); 0];
        cellScore = sum(value(G.cellWindowPad(cells, :)), 2);
        [~, order] = sort(cellScore, 'descend');
        cells = cells(order);
    end

    function s = staticScore(p)
        if p == 1, s = score1; else, s = score2; end
    end

    function decide()
        if P.forceError, error('engine:forced', 'forced'); end
        wins = winningCells(pl);
        if ~isempty(wins), best = wins(1); info.stage = 'win'; return; end
        threats = winningCells(op);
        if isscalar(threats), best = threats; info.stage = 'block'; return; end
        if P.useBook && isempty(threats)
            m = bookLookup(reshape(board, R, C), pl);
            if m > 0, best = m; info.stage = 'book'; return; end
        end
        if numel(threats) > 1
            info.stage = 'lost';
            moves = orderCells(threats, pl);
            best = moves(1);
        else
            [s, m] = vcf(pl, P.vcfDepth, P.vcfTime);
            if s == 1, best = m; info.stage = 'vcf'; return; end
            moves = unique([candidates(pl, P.rootK); fourCells(pl)], 'stable');
            if isempty(moves), return; end
            best = moves(1);
            if P.useThreat
                info.threat = vcf(op, P.vcfDepth, 2 * P.vcfTime);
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
            if abs(scores(order(1))) >= P.WIN - 100, break; end
        end
        info.tSearch = toc(t0);

        if P.useSafety && info.threat ~= 1 && ~strcmp(info.stage, 'lost')
            [best, info.safety] = firstSafe(ranked, P.totalTime);
        end
    end

    function moves = keepSafest(moves, deadline)
        status = zeros(numel(moves), 1);
        for i = 1:numel(moves)
            place(moves(i), pl);
            status(i) = vcf(op, P.vcfDepth, deadline);
            remove(moves(i), pl);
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
            place(ranked(i), pl);
            s = vcf(op, P.vcfDepth, deadline);
            remove(ranked(i), pl);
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
            place(moves(i), pl);
            [v, aborted] = negamax(op, depth - 1, -inf, -alpha, 1);
            remove(moves(i), pl);
            if aborted, return; end
            scores(i) = -v;
            alpha = max(alpha, scores(i));
        end
    end

    function [value, aborted] = negamax(p, depth, alpha, beta, ply)
        value = -inf;
        nodes = nodes + 1;
        aborted = nodes > P.maxNodes || toc(t0) > P.searchTime;
        if aborted, return; end
        if ~isempty(winningCells(p)), value = P.WIN - ply; return; end
        threats = winningCells(3 - p);
        if numel(threats) >= 2, value = -(P.WIN - ply - 1); return; end
        if isscalar(threats)
            if ply >= P.maxPly, value = staticScore(p); return; end
            children = threats;
            nextDepth = depth;
        else
            if depth <= 0, value = staticScore(p); return; end
            children = candidates(p, P.innerK);
            nextDepth = depth - 1;
            if isempty(children), value = 0; return; end
        end
        for i = 1:numel(children)
            place(children(i), p);
            [v, aborted] = negamax(3 - p, nextDepth, -beta, -alpha, ply + 1);
            remove(children(i), p);
            if aborted, return; end
            v = -v;
            if v > value, value = v; end
            if v > alpha, alpha = v; end
            if alpha >= beta, return; end
        end
    end

    function [status, move] = vcf(p, depth, deadline)
        status = 0;
        move = 0;
        vcfNodes = vcfNodes + 1;
        if toc(t0) > deadline && vcfNodes > P.vcfMinNodes, return; end
        wins = winningCells(p);
        if ~isempty(wins), status = 1; move = wins(1); return; end
        if ~isempty(winningCells(3 - p)), return; end
        cells = fourCells(p);
        if isempty(cells), status = -1; return; end
        if depth <= 0, return; end
        status = -1;
        for i = 1:numel(cells)
            place(cells(i), p);
            replies = winningCells(p);
            if numel(replies) >= 2
                remove(cells(i), p);
                status = 1; move = cells(i); return;
            end
            s = -1;
            if isscalar(replies)
                place(replies, 3 - p);
                s = vcf(p, depth - 1, deadline);
                remove(replies, 3 - p);
            end
            remove(cells(i), p);
            if s == 1, status = 1; move = cells(i); return; end
            if s == 0, status = 0; end
        end
    end
end

function best = simpleMove(A, pl, L)
[R, C] = size(A);
best = find(A == 0, 1);
steps = [0 1; 1 0; 1 1; -1 1];
bestScore = -inf;
for c = find(A == 0)'
    [r0, c0] = ind2sub([R C], c);
    score = 0;
    for d = 1:4
        for p = [pl 3 - pl]
            run = 1;
            for sgn = [1 -1]
                r = r0 + sgn * steps(d, 1); k = c0 + sgn * steps(d, 2);
                while r >= 1 && r <= R && k >= 1 && k <= C && A(r, k) == p
                    run = run + 1; r = r + sgn * steps(d, 1); k = k + sgn * steps(d, 2);
                end
            end
            if run >= L
                if p == pl, score = score + 1e9; else, score = score + 1e8; end
            else
                score = score + 10 ^ run;
            end
        end
    end
    if score > bestScore, bestScore = score; best = c; end
end
end

function P = params(L, opts)
if L == 5
    P.orderMine = [1 12 150 2500 1e6 1e7]';
    P.orderTheirs = [1 10 120 2000 5e5 1e7]';
    P.evalMine = [0 1 12 200 1e4 1e6]';
    P.evalTheirs = [0 1 10 80 1e3 1e6]';
else
    P.orderMine = (12 .^ (0:L))';
    P.orderTheirs = (10 .^ (0:L))';
    P.evalMine = [0 12 .^ (0:L-1)]';
    P.evalTheirs = [0 10 .^ (0:L-1)]';
end
P.WIN = 1e8;
P.rootK = 14;
P.innerK = 8;
P.maxDepth = 10;
P.maxPly = 24;
P.vcfDepth = 12;
P.vcfTime = 0.05;
P.vcfMinNodes = 150;
P.deepenStop = 0.09;
P.searchTime = 0.16;
P.totalTime = 0.2;
P.maxNodes = inf;
P.useBook = true;
P.useThreat = true;
P.useSafety = true;
P.selfCheck = false;
P.forceError = false;
names = fieldnames(opts);
for i = 1:numel(names), P.(names{i}) = opts.(names{i}); end
end

function G = geometry(R, C, L)
steps = [0 1; 1 0; 1 1; -1 1];
cells = zeros(0, L);
[Y, X] = ndgrid(1:R, 1:C);
for d = 1:4
    dy = steps(d, 1); dx = steps(d, 2);
    k = 0:L-1;
    YY = bsxfun(@plus, Y(:), dy * k);
    XX = bsxfun(@plus, X(:), dx * k);
    ok = all(YY >= 1 & YY <= R & XX >= 1 & XX <= C, 2);
    cells = [cells; (XX(ok, :) - 1) * R + YY(ok, :)];
end
W = size(cells, 1);
G.cells = cells;
G.cellWindowPad = (W + 1) * ones(R * C, 1);
if W > 0
    owner = repmat((1:W)', L, 1);
    [cellIds, order] = sort(cells(:));
    owner = owner(order);
    degree = accumarray(cellIds, 1, [R * C 1]);
    starts = cumsum(degree) - degree;
    slot = (1:numel(cellIds))' - starts(cellIds);
    G.cellWindowPad = (W + 1) * ones(R * C, max(degree));
    G.cellWindowPad(sub2ind(size(G.cellWindowPad), cellIds, slot)) = owner;
end
[dy, dx] = ndgrid(-2:2, -2:2);
NY = bsxfun(@plus, Y(:), dy(:)');
NX = bsxfun(@plus, X(:), dx(:)');
inside = NY >= 1 & NY <= R & NX >= 1 & NX <= C;
G.neighbours = R * C + 1 + zeros(R * C, 25);
G.neighbours(inside) = (NX(inside) - 1) * R + NY(inside);
end

function m = bookLookup(A, pl)
m = 0;
[R, C] = size(A);
[r, c] = find(A);
if isempty(r) || numel(r) > 6 || min(r) < 6 || min(c) < 6 || max(r) > R - 5 || max(c) > C - 5, return; end
T = bookTable();
[key, t, off] = bookKey(A, pl);
i = find(strcmp(T(:, 1), key), 1);
if isempty(i), return; end
[y, x] = bookMove(t, off, T{i, 2}, T{i, 3});
if y >= 1 && y <= R && x >= 1 && x <= C && A(y, x) == 0, m = sub2ind([R C], y, x); end
end

function [key, t, off] = bookKey(A, pl)
[r, c] = find(A);
v = A(sub2ind(size(A), r, c));
v = 1 + (v ~= pl) + (v > 2);
key = '';
t = 0;
off = [0 0];
for k = 1:8
    [a, b] = bookTransform(r, c, k);
    o = [min(a) min(b)];
    rows = sortrows([a - o(1), b - o(2), v]);
    s = sprintf('%d,', rows');
    if isempty(key) || bookLess(s, key)
        key = s; t = k; off = o;
    end
end
end

function [a, b] = bookTransform(r, c, k)
switch k
    case 1, a = r; b = c;
    case 2, a = r; b = -c;
    case 3, a = -r; b = c;
    case 4, a = -r; b = -c;
    case 5, a = c; b = r;
    case 6, a = c; b = -r;
    case 7, a = -c; b = r;
    otherwise, a = -c; b = -r;
end
end

function tf = bookLess(s1, s2)
n = min(numel(s1), numel(s2));
d = find(s1(1:n) ~= s2(1:n), 1);
if isempty(d), tf = numel(s1) < numel(s2); else, tf = s1(d) < s2(d); end
end

function [r, c] = bookMove(t, off, ma, mb)
a = ma + off(1);
b = mb + off(2);
switch t
    case 1, r = a; c = b;
    case 2, r = a; c = -b;
    case 3, r = -a; c = b;
    case 4, r = -a; c = -b;
    case 5, r = b; c = a;
    case 6, r = -b; c = a;
    case 7, r = b; c = -a;
    otherwise, r = -b; c = -a;
end
end

function T = bookTable()
T = {
    '0,0,1,2,2,2,', 0, 2
    '0,0,1,1,2,2,', -1, 1
    '0,0,1,0,2,2,', -2, 0
    '0,0,1,1,1,2,', 0, 2
    '0,0,1,0,1,2,', -1, 1
    '0,0,2,', 2, 0
    '0,0,1,0,2,1,2,2,2,4,4,2,', -1, 1
    '0,0,1,0,2,1,2,2,2,3,4,2,', -1, 1
    '0,0,1,0,2,1,2,2,2,2,4,2,', -1, 1
    '0,0,1,0,2,1,1,4,2,2,2,2,', 0, 1
    '0,0,1,0,2,1,0,4,2,2,2,2,', 3, 1
    '0,0,2,1,2,1,1,4,1,3,2,2,', 0, 3
    '0,0,2,2,2,1,2,4,1,4,2,2,', 0, 4
    '0,0,1,0,2,1,2,2,2,4,3,2,', 0, 3
    '0,0,1,0,2,1,2,2,2,3,3,2,', 1, 1
    '0,0,1,0,2,1,2,2,2,2,3,2,', 2, 0
    '0,0,1,0,2,1,1,3,2,2,2,2,', 0, 1
    '0,0,1,0,2,1,0,3,2,2,2,2,', -1, 1
    '0,0,2,1,1,1,1,3,1,3,1,2,', -1, 1
    '0,0,2,1,2,1,1,4,2,3,2,1,', 2, 1
    '0,0,1,0,2,1,2,0,2,4,0,2,', 0, 1
    '0,0,1,0,2,1,2,0,2,3,0,2,', -1, 1
    '0,0,1,0,1,2,0,2,2,2,0,1,', 1, -1
    '0,0,2,0,1,1,0,3,2,2,1,1,', 1, 1
    '0,0,2,0,2,1,0,4,2,2,2,1,', 1, 2
    '0,0,1,0,2,1,2,0,2,4,1,2,', -1, 1
    '0,0,1,0,2,1,2,0,2,3,1,2,', 1, -1
    '0,0,1,0,2,1,2,0,2,2,1,2,', -1, 1
    '0,0,1,0,2,1,1,1,2,2,0,2,', 1, 2
    '0,0,1,0,1,2,0,2,1,2,0,2,', -1, 1
    '0,0,2,0,2,1,1,3,2,2,2,1,', 1, 2
    '0,0,2,0,2,1,1,4,2,2,2,1,', 2, 3
    '0,0,1,0,2,1,2,0,2,4,2,2,', -1, 1
    '0,0,1,0,2,1,2,0,2,3,2,2,', -1, 1
    '0,0,1,0,2,1,2,0,2,2,2,2,', -1, 1
    '0,0,1,0,1,2,2,0,1,2,2,2,', 1, -1
    '0,0,2,0,1,1,2,1,1,2,3,2,', 1, 1
    '0,0,2,0,2,1,2,2,1,2,4,2,', 1, 2
    '0,0,1,0,2,1,2,0,2,2,3,2,', -1, 1
    '0,0,1,0,2,1,1,3,2,2,0,2,', -1, 1
    '0,0,1,0,2,1,0,3,2,2,0,2,', -1, 1
    '0,0,2,0,2,1,2,2,1,3,3,2,', 2, 4
    '0,0,2,0,2,1,2,2,1,3,4,2,', 1, 3
    '0,0,1,0,2,1,2,0,2,2,4,2,', -1, 1
    '0,0,1,0,2,1,1,4,2,2,0,2,', -1, 1
    '0,0,1,0,2,1,0,4,2,2,0,2,', -1, 1
    '0,0,2,0,2,1,2,2,1,4,3,2,', 1, 3
    '0,0,2,0,2,1,2,2,1,4,4,2,', 1, 3
    '0,0,2,2,2,2,3,4,1,4,3,1,', 3, 3
    '0,0,2,1,2,2,2,4,1,3,3,1,', 3, 2
    '0,0,2,0,2,2,1,4,1,2,3,1,', 2, 2
    '0,1,1,1,0,1,1,4,2,2,2,2,', 0, 0
    '0,0,2,0,3,1,1,4,1,2,2,2,', 0, 4
    '0,0,2,1,1,2,2,3,1,3,2,1,', 3, 3
    '0,0,2,0,1,2,1,3,1,2,2,1,', 0, 3
    '0,1,1,1,0,1,1,3,2,2,2,2,', 0, 2
    '0,0,2,0,2,1,1,3,1,2,1,2,', 0, 4
    '0,0,2,1,2,1,2,3,1,3,1,2,', 1, 3
    '0,0,2,1,4,2,2,2,1,3,3,1,', 4, 2
    '0,0,2,0,1,2,1,2,1,2,1,1,', 0, 2
    '0,0,2,0,1,1,1,2,1,2,0,2,', 3, 0
    '0,0,2,0,3,2,1,1,1,2,2,1,', 2, 1
    '0,0,2,0,4,2,1,2,1,2,1,1,', 1, 1
    '0,0,2,1,1,2,1,2,1,2,1,1,', 2, 2
    '0,0,2,1,2,1,1,3,2,2,1,1,', 3, 1
    '0,0,2,1,2,1,1,4,2,2,1,1,', 3, 2
    '0,0,2,0,1,1,1,0,1,2,2,2,', 1, 1
    '0,0,2,0,2,1,1,1,1,2,3,2,', 2, 1
    '0,0,2,0,3,1,1,2,1,2,4,2,', 2, 2
    '0,0,2,1,2,1,2,1,1,3,3,2,', 1, 1
    '0,0,2,1,2,1,2,1,1,3,4,2,', 2, 0
    '0,0,1,0,2,1,1,1,2,2,4,2,', 0, 1
    '0,0,1,0,2,1,1,1,2,1,4,2,', -1, 2
    '0,0,1,0,2,1,0,4,2,1,1,2,', -2, 2
    '0,0,2,1,2,1,1,4,1,2,3,2,', -1, 4
    '0,0,2,2,2,1,2,4,1,3,3,2,', 2, 3
    '0,0,1,0,2,1,1,1,2,3,3,2,', -1, 1
    '0,0,1,0,2,1,1,1,2,2,3,2,', -2, 2
    '0,0,1,0,2,1,1,1,2,1,3,2,', -1, 1
    '0,0,1,0,2,1,0,3,2,1,1,2,', 1, 0
    '0,0,2,1,1,1,1,3,1,2,2,2,', -1, 1
    '0,0,2,1,2,1,2,3,2,3,2,1,', 2, 1
    '0,0,1,0,2,1,1,1,2,3,0,2,', -2, 0
    '0,0,1,0,1,2,1,1,2,2,0,1,', 2, 1
    '0,0,2,0,1,1,1,2,2,2,1,1,', 1, 0
    '0,0,1,0,2,1,1,1,2,3,1,2,', 0, 1
    '0,0,1,0,2,1,1,1,2,2,1,2,', -1, 1
    '0,0,1,0,1,2,0,2,1,1,1,2,', -1, 1
    '0,1,1,1,0,2,1,2,2,2,1,1,', 1, 1
    '0,1,1,1,0,2,1,3,2,2,1,1,', 2, 2
    '0,0,1,0,1,2,1,1,1,3,3,2,', 1, -1
    '0,0,1,0,1,2,1,1,1,3,2,2,', 1, 0
    '0,0,1,0,1,2,1,1,1,3,1,2,', 1, 0
    '0,0,1,0,1,2,1,1,1,3,0,2,', -1, -1
    '0,0,2,0,1,1,1,0,1,2,3,2,', 2, -1
    '0,0,1,0,1,2,1,1,1,2,3,2,', 2, 0
    '0,0,1,0,1,2,1,1,1,2,2,2,', 2, 0
    '0,0,1,0,1,2,1,1,1,2,1,2,', 2, 2
    '0,0,1,0,1,2,1,1,1,2,0,2,', 2, 2
    '0,0,1,0,1,2,1,1,1,1,3,2,', 1, -1
    '0,0,1,0,1,2,1,1,1,1,2,2,', -1, 0
    '0,0,1,0,1,2,1,0,2,1,1,1,', 2, -1
    '0,0,1,0,1,2,0,3,2,1,1,1,', -1, -1
    '0,0,1,0,1,2,0,2,2,1,1,1,', 2, 2
    '0,0,2,1,2,2,1,3,1,2,2,1,', 2, 4
    '0,0,2,2,2,2,2,3,1,3,2,1,', 3, 3
    '0,0,1,0,2,2,2,4,2,', -1, 1
    '0,0,1,0,2,2,2,3,2,', -1, 1
    '0,0,1,0,2,2,2,2,2,', 1, 0
    '0,0,1,0,2,2,2,1,2,', -1, 1
    '0,0,1,0,2,2,2,0,2,', -1, 3
    '0,0,2,0,2,1,2,3,2,', 1, 3
    '0,0,2,0,2,1,2,4,2,', -1, 1
    '0,0,1,0,2,2,1,4,2,', 1, 0
    '0,0,1,0,2,2,1,3,2,', -1, 1
    '0,0,1,0,2,2,1,2,2,', -1, 1
    '0,0,1,0,2,2,1,1,2,', -1, 1
    '0,0,1,0,1,2,2,0,2,', -1, -1
    '0,0,2,0,2,1,1,3,2,', 0, 4
    '0,0,2,0,2,1,1,4,2,', 1, 1
    '0,0,1,0,2,2,0,4,2,', -2, 0
    '0,0,1,0,2,2,0,3,2,', -2, 0
    '0,0,1,0,1,2,0,2,2,', -1, 0
    '0,0,2,0,1,1,0,3,2,', -1, 2
    '0,0,2,0,2,1,0,4,2,', 1, 1
    };
end
