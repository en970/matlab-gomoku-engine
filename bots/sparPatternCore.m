function [x, y] = sparPatternCore(A, pl, lineLength, defenceWeight, edgeBias, replyWeight)
if nargin < 3 || isempty(lineLength), lineLength = 5; end
[R, C] = size(A);
L = lineLength;
op = 3 - pl;
empty = find(A == 0);
if isempty(empty), x = -1; y = -1; return; end
if ~any(A(:))
    if edgeBias > 0, y = min(3, R); x = min(3, C); else, y = ceil(R / 2); x = ceil(C / 2); end
    return;
end
FIVE = 1e9;
cands = nearCells(A, 2);
if isempty(cands), cands = empty; end
attack = zeros(numel(cands), 1);
defence = zeros(numel(cands), 1);
for i = 1:numel(cands)
    attack(i) = cellValue(A, cands(i), pl);
    defence(i) = cellValue(A, cands(i), op);
end
[best, idx] = max(attack);
if best >= FIVE, [y, x] = ind2sub([R C], cands(idx)); return; end
[best, idx] = max(defence);
if best >= FIVE, [y, x] = ind2sub([R C], cands(idx)); return; end
[cy, cx] = ind2sub([R C], cands);
edgeDistance = min([cy - 1, R - cy, cx - 1, C - cx], [], 2);
score = attack + defenceWeight * defence - edgeBias * edgeDistance;
[~, order] = sort(score, 'descend');
top = cands(order(1:min(10, numel(order))));
topScore = score(order(1:min(10, numel(order))));
if replyWeight > 0
    total = zeros(numel(top), 1);
    for i = 1:numel(top)
        B = A;
        B(top(i)) = pl;
        replies = nearCells(B, 2);
        worst = 0;
        for j = 1:numel(replies)
            v = cellValue(B, replies(j), op) + 0.5 * cellValue(B, replies(j), pl);
            if v > worst, worst = v; end
        end
        total(i) = topScore(i) - replyWeight * worst;
    end
    [~, k] = max(total);
else
    k = 1;
end
[y, x] = ind2sub([R C], top(k));

    function cells = nearCells(B, radius)
        mask = B ~= 0;
        grown = mask;
        for dy = -radius:radius
            for dx = -radius:radius
                grown = grown | shiftMask(mask, dy, dx);
            end
        end
        cells = find(grown & B == 0);
    end

    function S = shiftMask(M, dy, dx)
        S = false(size(M));
        ys = max(1, 1 + dy):min(R, R + dy);
        xs = max(1, 1 + dx):min(C, C + dx);
        S(ys, xs) = M(ys - dy, xs - dx);
    end

    function v = cellValue(B, cell, p)
        [r0, c0] = ind2sub([R C], cell);
        steps = [0 1; 1 0; 1 1; -1 1];
        levels = zeros(1, 4);
        for d = 1:4
            line = zeros(1, 2 * L + 1);
            for k = -L:L
                r = r0 + k * steps(d, 1);
                c = c0 + k * steps(d, 2);
                if r < 1 || r > R || c < 1 || c > C
                    line(k + L + 1) = 3 - p;
                elseif k == 0
                    line(k + L + 1) = p;
                else
                    line(k + L + 1) = B(r, c);
                end
            end
            levels(d) = lineLevel(line, p);
        end
        if any(levels >= 6), v = FIVE; return; end
        open4 = nnz(levels == 5);
        four = nnz(levels == 4);
        open3 = nnz(levels == 3);
        three = nnz(levels == 2);
        two = nnz(levels == 1);
        v = 1e6 * open4 + 2e4 * four + 4e3 * open3 + 300 * three + 30 * two;
        if open4 > 0 || four >= 2, v = v + 5e7;
        elseif four >= 1 && open3 >= 1, v = v + 2e7;
        elseif open3 >= 2, v = v + 2e5;
        end
    end

    function level = lineLevel(line, p)
        centre = L + 1;
        if runAt(line, centre, p) >= L, level = 6; return; end
        w = winSpots(line, p);
        if w >= 2, level = 5; return; end
        if w == 1, level = 4; return; end
        bestThree = 0;
        for j = max(1, centre - L + 1):min(numel(line), centre + L - 1)
            if line(j) ~= 0, continue; end
            line(j) = p;
            w2 = winSpots(line, p);
            line(j) = 0;
            if w2 >= 2, bestThree = 3; break; end
            if w2 == 1, bestThree = max(bestThree, 2); end
        end
        if bestThree > 0, level = bestThree; return; end
        level = 0;
        for s = max(1, centre - L + 1):min(centre, numel(line) - L + 1)
            seg = line(s:s + L - 1);
            if all(seg == 0 | seg == p) && nnz(seg == p) >= 2, level = 1; return; end
        end
    end

    function w = winSpots(line, p)
        w = 0;
        centre = L + 1;
        for j = 1:numel(line)
            if line(j) ~= 0, continue; end
            line(j) = p;
            if runAt(line, centre, p) >= L && runAt(line, j, p) >= L, w = w + 1; end
            line(j) = 0;
        end
    end

    function n = runAt(line, j, p)
        if line(j) ~= p, n = 0; return; end
        a = j; b = j;
        while a > 1 && line(a - 1) == p, a = a - 1; end
        while b < numel(line) && line(b + 1) == p, b = b + 1; end
        n = b - a + 1;
    end
end
