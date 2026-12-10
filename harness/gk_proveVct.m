function [ok, line, stats] = gk_proveVct(A, p, k, firstXY, samples)
if nargin < 4, firstXY = []; end
if nargin < 5, samples = 20; end
stats = struct('orNodes', 0, 'andNodes', 0, 'farChecked', 0, 'shortcut', 0);
line = zeros(0, 3);
q = 3 - p;
if ischar(firstXY)
    line = zeros(0, 2);
    ok = false;
    if any(any(winMask(A, q))), return; end
    firstMoves = threatMoves(A, k);
    for idx = 1:numel(firstMoves)
        afterFirst = A; afterFirst(firstMoves(idx)) = p;
        if any(any(winMask(A, p))) || andNode(afterFirst, k - 1)
            [fy, fx] = ind2sub(size(A), firstMoves(idx));
            line(end + 1, :) = [fx fy];
        end
    end
    ok = ~isempty(line);
elseif isempty(firstXY)
    [ok, line] = orNode(A, k);
else
    firstCell = sub2ind(size(A), firstXY(2), firstXY(1));
    if A(firstCell) ~= 0, ok = false; return; end
    if gk_winAfterMove(A, firstXY(1), firstXY(2), p, 5), ok = true; line = [firstXY p]; return; end
    afterFirst = A; afterFirst(firstCell) = p;
    [ok, line] = andNode(afterFirst, k - 1);
    line = [firstXY p; line];
end

    function [ok, line] = orNode(A, k)
        stats.orNodes = stats.orNodes + 1;
        line = zeros(0, 3);
        ok = false;
        mine = winMask(A, p);
        if any(mine(:))
            [y, x] = find(mine, 1);
            ok = gk_winAfterMove(A, x, y, p, 5);
            assert(ok, 'winMask disagrees with gk_winAfterMove');
            line = [x y p];
            return;
        end
        if k <= 1, return; end
        theirs = winMask(A, q);
        if nnz(theirs) >= 2, return; end
        if nnz(theirs) == 1
            moves = find(theirs);
        else
            moves = threatMoves(A, k);
        end
        for i = 1:numel(moves)
            B = A; B(moves(i)) = p;
            [ok, rest] = andNode(B, k - 1);
            if ok
                [y, x] = ind2sub(size(A), moves(i));
                line = [x y p; rest];
                return;
            end
        end
    end

    function [ok, line] = andNode(A, k)
        stats.andNodes = stats.andNodes + 1;
        line = zeros(0, 3);
        ok = false;
        if any(any(winMask(A, q))), return; end
        mine = winMask(A, p);
        if nnz(mine) >= 2 && k >= 1, ok = true; return; end
        if nnz(mine) == 1
            B = A; B(mine) = q;
            [ok, rest] = orNode(B, k);
            [y, x] = ind2sub(size(A), find(mine));
            line = [x y q; rest];
            return;
        end
        if k <= 1, return; end
        doubles = doubleThreatCells(A);
        near = nearMask(A, 4) & A == 0;
        replies = find(A == 0);
        isNear = near(replies);
        far = replies(~isNear);
        replies = replies(isNear);
        if isempty(doubles) && ~isempty(far)
            pick = unique(round(linspace(1, numel(far), min(samples, numel(far)))));
            far = far(pick);
        end
        replies = [replies; far];
        stats.farChecked = stats.farChecked + numel(far);
        for i = 1:numel(replies)
            r = replies(i);
            B = A; B(r) = q;
            if ~isempty(doubles) && ~localWin(B, r, q) && any(~sharesWindow(doubles, r, size(A)))
                stats.shortcut = stats.shortcut + 1;
                continue;
            end
            [okR, rest] = orNode(B, k);
            if ~okR, return; end
            if isempty(line)
                [y, x] = ind2sub(size(A), r);
                line = [x y q; rest];
            end
        end
        ok = true;
    end

    function moves = threatMoves(A, k)
        P = double(A == p); O = double(A ~= p & A ~= 0);
        need = 3; if k >= 3, need = 2; end
        live = false(size(A));
        for d = 1:4
            K = kern(d);
            np = conv2(P, K, 'valid'); no = conv2(O, K, 'valid');
            live = live | conv2(double(np >= need & no == 0), K, 'full') > 0;
        end
        cand = find(live & A == 0);
        score = zeros(numel(cand), 1);
        for i = 1:numel(cand)
            B = A; B(cand(i)) = p;
            n = nnz(winMask(B, p));
            if n >= 2
                score(i) = 100;
            elseif n == 1 && k >= 3
                score(i) = 50;
            elseif k >= 3 && ~isempty(doubleThreatCells(B))
                score(i) = 10;
            end
        end
        [score, order] = sort(score, 'descend');
        moves = cand(order(score > 0));
    end

    function cells = doubleThreatCells(A)
        P = double(A == p); O = double(A ~= p & A ~= 0);
        live = false(size(A));
        for d = 1:4
            K = kern(d);
            np = conv2(P, K, 'valid'); no = conv2(O, K, 'valid');
            live = live | conv2(double(np >= 3 & no == 0), K, 'full') > 0;
        end
        cand = find(live & A == 0);
        cells = zeros(0, 1);
        for i = 1:numel(cand)
            B = A; B(cand(i)) = p;
            if nnz(winMask(B, p)) >= 2, cells(end + 1, 1) = cand(i); end
        end
    end
end

function M = winMask(A, p)
P = double(A == p); O = double(A ~= p & A ~= 0);
M = false(size(A));
for d = 1:4
    K = kern(d);
    if size(A, 1) < size(K, 1) || size(A, 2) < size(K, 2), continue; end
    np = conv2(P, K, 'valid'); no = conv2(O, K, 'valid');
    M = M | conv2(double(np == 4 & no == 0), K, 'full') > 0;
end
M = M & A == 0;
end

function tf = localWin(B, r, q)
[R, C] = size(B);
[y, x] = ind2sub([R C], r);
ys = max(1, y - 4):min(R, y + 4); xs = max(1, x - 4):min(C, x + 4);
tf = any(any(winMask(B(ys, xs), q)));
end

function tf = sharesWindow(cells, r, sz)
[yc, xc] = ind2sub(sz, cells);
[yr, xr] = ind2sub(sz, r);
dy = abs(yc - yr); dx = abs(xc - xr);
tf = (dx == 0 | dy == 0 | dx == dy) & max(dx, dy) <= 4;
end

function M = nearMask(A, radius)
M = conv2(double(A ~= 0), ones(2 * radius + 1), 'same') > 0;
end

function K = kern(d)
switch d
    case 1, K = ones(1, 5);
    case 2, K = ones(5, 1);
    case 3, K = eye(5);
    otherwise, K = fliplr(eye(5));
end
end
