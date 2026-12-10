function [x, y, info] = gomokuV6(A, pl, lineLength, opts)
if nargin < 3 || isempty(lineLength), lineLength = 5; end
if nargin < 4, opts = struct(); end
[R, C] = size(A);
info = struct('stage', '', 'depth', 0, 'nodes', 0, 'vcfNodes', 0, 'vctNodes', 0, 'threat', 0, ...
    'ownVct', 0, 'oppVct', 0, 'safety', '', 'error', '', 'tPre', 0, 'tSearch', 0, 'tTotal', 0);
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
vctNodes = 0;
vctLimit = inf;
vctOn = P.useVct && L >= 5;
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
        any(count1 ~= sum(stones == 1, 2)) * inf, any(count2 ~= sum(stones == 2, 2)) * inf, ...
        any(board ~= A(:)) * inf]);
end
if board(best) ~= 0 || A(best) ~= 0, best = e; end
[y, x] = ind2sub([R C], best);
info.nodes = nodes;
info.vcfNodes = vcfNodes;
info.vctNodes = vctNodes;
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

    function placeLite(cell, p)
        ws = G.cellWindowPad(cell, :);
        ws = ws(ws <= W)';
        if p == 1, count1(ws) = count1(ws) + 1; else, count2(ws) = count2(ws) + 1; end
        board(cell) = p;
    end

    function removeLite(cell, p)
        ws = G.cellWindowPad(cell, :);
        ws = ws(ws <= W)';
        if p == 1, count1(ws) = count1(ws) - 1; else, count2(ws) = count2(ws) - 1; end
        board(cell) = 0;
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
        if numel(threats) > 1
            info.stage = 'lost';
            moves = orderCells(threats, pl);
            best = moves(1);
        else
            [s, m] = vcf(pl, P.vcfDepth, P.vcfTime);
            if s == 1, best = m; info.stage = 'vcf'; return; end
            if vctOn
                [info.ownVct, m] = vctSearch(pl, toc(t0) + P.vctTime);
                if info.ownVct == 1, best = m; info.stage = 'vct'; return; end
            end
            moves = unique([candidates(pl, P.rootK); fourCells(pl)], 'stable');
            if isempty(moves), return; end
            best = moves(1);
            if P.useThreat
                info.threat = vcf(op, P.vcfDepth, 2 * P.vcfTime);
            end
            if info.threat == 1
                info.stage = 'defend';
                moves = keepSafest(moves, P.searchTime, P.defendVctStop);
                best = moves(1);
            elseif vctOn
                [info.oppVct, m] = vctSearch(op, toc(t0) + P.vctTime);
                if info.oppVct == 1
                    info.stage = 'defendVct';
                    moves = unique([moves; m; refutationCells(op, m)], 'stable');
                    moves = keepSafest(moves, P.searchTime, P.searchVctStop);
                    best = moves(1);
                else
                    info.stage = 'search';
                end
            else
                info.stage = 'search';
            end
        end
        if isscalar(moves), return; end

        ranked = moves;
        info.tPre = toc(t0);
        for depth = 1:P.maxDepth
            if depth > P.minDepth && toc(t0) > P.deepenStop, break; end
            [scores, aborted] = searchRoot(ranked, depth);
            if aborted, break; end
            [~, order] = sort(scores, 'descend');
            ranked = ranked(order);
            best = ranked(1);
            info.depth = depth;
            if abs(scores(order(1))) >= P.WIN - 100, break; end
        end
        info.tSearch = toc(t0);

        if P.useSafety && info.threat ~= 1 && info.oppVct ~= 1 && ~strcmp(info.stage, 'lost')
            [best, info.safety] = firstSafe(ranked, P.totalTime);
        end
    end

    function cells = refutationCells(p, move)
        cells = zeros(0, 1);
        if move == 0 || board(move) ~= 0, return; end
        placeLite(move, p);
        [mine, theirs] = counts(p);
        [~, cells] = threatInfo(p, emptyCellsOf(mine == L - 2 & theirs == 0), false);
        cells = [winningCells(p); cells];
        removeLite(move, p);
    end

    function moves = keepSafest(moves, deadline, vctStop)
        rank = zeros(numel(moves), 1);
        for i = 1:numel(moves)
            place(moves(i), pl);
            rank(i) = vcf(op, P.vcfDepth, deadline);
            remove(moves(i), pl);
        end
        if vctOn
            safe = find(rank == -1);
            for j = 1:numel(safe)
                i = safe(j);
                share = toc(t0) + max(0, vctStop - toc(t0)) / (numel(safe) - j + 1);
                place(moves(i), pl);
                s = vctSearch(op, share);
                remove(moves(i), pl);
                if s == 1, rank(i) = 1; elseif s == -1, rank(i) = -2; end
            end
        end
        for level = [-2 -1 0]
            if any(rank == level)
                moves = moves(rank == level);
                return;
            end
        end
    end

    function [move, verdict] = firstSafe(ranked, deadline)
        move = ranked(1);
        verdict = 'timeout';
        firstUnknown = 0;
        useVct = vctOn && info.oppVct ~= -1;
        for i = 1:numel(ranked)
            if toc(t0) > deadline
                if firstUnknown == 0, move = ranked(i); end
                break;
            end
            place(ranked(i), pl);
            s = vcf(op, P.vcfDepth, deadline);
            if s == -1 && useVct
                if vctSearch(op, min(deadline, toc(t0) + P.safeVctTime)) == 1, s = 1; end
            end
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
            move = ranked(1);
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
            placeLite(cells(i), p);
            replies = winningCells(p);
            if numel(replies) >= 2
                removeLite(cells(i), p);
                status = 1; move = cells(i); return;
            end
            s = -1;
            if isscalar(replies)
                placeLite(replies, 3 - p);
                s = vcf(p, depth - 1, deadline);
                removeLite(replies, 3 - p);
            end
            removeLite(cells(i), p);
            if s == 1, status = 1; move = cells(i); return; end
            if s == 0, status = 0; end
        end
    end

    function [status, move] = vctSearch(p, deadline)
        status = 0;
        move = 0;
        if ~vctOn, return; end
        vctLimit = vctNodes + P.vctMaxNodes;
        for depth = 1:P.vctDepth
            [s, m] = vctOr(p, depth, deadline);
            if s ~= 0, status = s; move = m; return; end
            if toc(t0) > deadline || vctNodes > vctLimit, return; end
        end
    end

    function [status, move] = vctOr(p, depth, deadline)
        status = 0;
        move = 0;
        vctNodes = vctNodes + 1;
        if vctNodes > vctLimit || toc(t0) > deadline, return; end
        wins = winningCells(p);
        if ~isempty(wins), status = 1; move = wins(1); return; end
        threats = winningCells(3 - p);
        if numel(threats) >= 2, status = -1; return; end
        if isscalar(threats)
            placeLite(threats, p);
            status = vctAnd(p, depth, deadline);
            removeLite(threats, p);
            move = threats;
            return;
        end
        [s, m] = vcf(p, P.vcfDepth, deadline);
        if s == 1, status = 1; move = m; return; end
        if depth <= 0, return; end
        fours = fourCells(p);
        [threes, complete] = threeMoves(p, fours);
        moves = [fours; threes];
        if s == -1 && complete, status = -1; end
        for i = 1:numel(moves)
            placeLite(moves(i), p);
            r = vctAnd(p, depth, deadline);
            removeLite(moves(i), p);
            if r == 1, status = 1; move = moves(i); return; end
            if r == 0, status = 0; end
        end
    end

    function status = vctAnd(p, depth, deadline)
        q = 3 - p;
        vctNodes = vctNodes + 1;
        if ~isempty(winningCells(q)), status = -1; return; end
        wins = winningCells(p);
        if numel(wins) >= 2, status = 1; return; end
        if isscalar(wins)
            placeLite(wins, q);
            status = vctOr(p, depth - 1, deadline);
            removeLite(wins, q);
            return;
        end
        [mine, theirs] = counts(p);
        [threatSet, defence] = threatInfo(p, emptyCellsOf(mine == L - 2 & theirs == 0), false);
        if isempty(threatSet), status = -1; return; end
        defence = orderCells(unique([defence; fourCells(q)]), q);
        status = 1;
        for i = 1:numel(defence)
            placeLite(defence(i), q);
            s = vctOr(p, depth - 1, deadline);
            removeLite(defence(i), q);
            if s ~= 1, status = s; return; end
        end
    end

    function [threatSet, defence] = threatInfo(p, cand, firstOnly)
        threatSet = zeros(0, 1);
        defence = zeros(0, 1);
        [mine, theirs] = counts(p);
        for i = 1:numel(cand)
            t = cand(i);
            ws = G.cellWindowPad(t, :);
            ws = ws(ws <= W)';
            ws = ws(mine(ws) == L - 2 & theirs(ws) == 0);
            if isempty(ws), continue; end
            cells = G.cells(ws, :);
            cells = cells(:);
            cells = unique(cells(board(cells) == 0 & cells ~= t));
            if numel(cells) >= 2
                threatSet(end + 1, 1) = t;
                if firstOnly, return; end
                defence = [defence; t; cells];
            end
        end
        defence = unique(defence);
    end

    function [moves, complete] = threeMoves(p, fours)
        [mine, theirs] = counts(p);
        cells = emptyCellsOf(mine == L - 3 & theirs == 0);
        cells = cells(~ismember(cells, fours));
        cells = orderCells(cells, p);
        complete = numel(cells) <= P.vctScanK;
        cells = cells(1:min(numel(cells), P.vctScanK));
        keep = false(numel(cells), 1);
        for i = 1:numel(cells)
            c = cells(i);
            placeLite(c, p);
            [mine, theirs] = counts(p);
            ws = G.cellWindowPad(c, :);
            ws = ws(ws <= W)';
            ws = ws(mine(ws) == L - 2 & theirs(ws) == 0);
            if ~isempty(ws)
                tc = G.cells(ws, :);
                tc = tc(:);
                tc = unique(tc(board(tc) == 0));
                keep(i) = ~isempty(threatInfo(p, tc, true));
            end
            removeLite(c, p);
        end
        moves = cells(keep);
        if numel(moves) > P.vctThreeK
            moves = moves(1:P.vctThreeK);
            complete = false;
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
P.totalTime = 0.18;
P.maxNodes = inf;
P.useThreat = true;
P.useSafety = true;
P.useVct = true;
P.vctDepth = 5;
P.vctTime = 0.025;
P.vctMaxNodes = 3000;
P.vctScanK = 24;
P.vctThreeK = 10;
P.safeVctTime = 0.01;
P.defendVctStop = 0.07;
P.searchVctStop = 0.12;
P.minDepth = 2;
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
