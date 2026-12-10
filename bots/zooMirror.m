function [x, y] = zooMirror(A, pl, lineLength)
x = -1; y = -1;
[R, C] = size(A);
if ~any(A(:) == 0)
    return;
end
plo = 3 - pl;
M = nearMask(A);
B = patternValues(A, pl, lineLength, M, 1.0, 1.0);
W = winCells(A, pl, lineLength, M);
if any(W(:)), [x, y] = pickBest(B, W); return; end
W = winCells(A, plo, lineLength, M);
if any(W(:)), [x, y] = pickBest(B, W); return; end
F = openFourCells(A, plo, lineLength, M);
if any(F(:)), [x, y] = pickBest(B, F); return; end
[oy, ox] = find(A == plo);
Mirror = false(R, C);
for k = 1:numel(oy)
    my = R + 1 - oy(k); mx = C + 1 - ox(k);
    if A(my, mx) == 0
        Mirror(my, mx) = true;
    end
end
if any(Mirror(:))
    Bm = patternValues(A, pl, lineLength, Mirror, 1.0, 1.0);
    [x, y] = pickBest(Bm, Mirror);
    return;
end
[x, y] = pickBest(B, M);
end


function B = patternValues(A, pl, L, M, wa, wd)
B = -inf(size(A));
D = [0 1; 1 0; 1 1; 1 -1];
plo = 3 - pl;
[ys, xs] = find(M);
for k = 1:numel(ys)
    att = 0; def = 0;
    for d = 1:4
        [n, op] = lineAt(A, ys(k), xs(k), D(d,1), D(d,2), pl);
        att = att + shapeScore(n, op, L, 1e7);
        [n, op] = lineAt(A, ys(k), xs(k), D(d,1), D(d,2), plo);
        def = def + shapeScore(n, op, L, 1e6);
    end
    B(ys(k), xs(k)) = wa * att + wd * def;
end
end

function s = shapeScore(n, op, L, five)
s = 0;
if n >= L
    s = five;
elseif op == 0
    s = 0;
elseif n == L - 1
    if op == 2, s = 50000; else, s = 4000; end
elseif n == L - 2
    if op == 2, s = 3000; else, s = 150; end
elseif n == L - 3
    if op == 2, s = 100; else, s = 10; end
else
    if op == 2, s = 3; else, s = 1; end
end
end

function [n, op] = lineAt(A, y, x, dy, dx, p)
[R, C] = size(A);
n = 1; op = 0;
yy = y + dy; xx = x + dx;
while yy >= 1 && yy <= R && xx >= 1 && xx <= C && A(yy,xx) == p
    n = n + 1; yy = yy + dy; xx = xx + dx;
end
if yy >= 1 && yy <= R && xx >= 1 && xx <= C && A(yy,xx) == 0
    op = op + 1;
end
yy = y - dy; xx = x - dx;
while yy >= 1 && yy <= R && xx >= 1 && xx <= C && A(yy,xx) == p
    n = n + 1; yy = yy - dy; xx = xx - dx;
end
if yy >= 1 && yy <= R && xx >= 1 && xx <= C && A(yy,xx) == 0
    op = op + 1;
end
end

function M = nearMask(A)
[R, C] = size(A);
E = A == 0;
if ~any(A(:))
    M = false(R, C);
    M(ceil(R/2), ceil(C/2)) = true;
    return;
end
M = conv2(double(A ~= 0), ones(5), 'same') > 0 & E;
if ~any(M(:))
    M = E;
end
end

function W = winCells(A, p, L, M)
W = false(size(A));
D = [0 1; 1 0; 1 1; 1 -1];
[ys, xs] = find(M);
for k = 1:numel(ys)
    for d = 1:4
        n = lineAt(A, ys(k), xs(k), D(d,1), D(d,2), p);
        if n >= L
            W(ys(k), xs(k)) = true;
            break;
        end
    end
end
end

function F = openFourCells(A, p, L, M)
F = false(size(A));
D = [0 1; 1 0; 1 1; 1 -1];
[ys, xs] = find(M);
for k = 1:numel(ys)
    for d = 1:4
        [n, op] = lineAt(A, ys(k), xs(k), D(d,1), D(d,2), p);
        if n == L - 1 && op == 2
            F(ys(k), xs(k)) = true;
            break;
        end
    end
end
end

function [x, y] = pickBest(B, M)
x = -1; y = -1;
if ~any(M(:))
    return;
end
B(~M) = -inf;
best = max(B(:));
idx = find(B == best);
k = idx(randi(numel(idx)));
[y, x] = ind2sub(size(B), k);
end
