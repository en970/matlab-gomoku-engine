function [x, y] = zooBlockThree(A, pl, lineLength)
x = -1; y = -1;
if ~any(A(:) == 0)
    return;
end
plo = 3 - pl;
M = nearMask(A);
B = windowValues(A, pl, lineLength, M);
W = winCells(A, pl, lineLength, M);
if any(W(:)), [x, y] = pickBest(B, W); return; end
W = winCells(A, plo, lineLength, M);
if any(W(:)), [x, y] = pickBest(B, W); return; end
F = openFourCells(A, pl, lineLength, M);
if any(F(:)), [x, y] = pickBest(B, F); return; end
F = openFourCells(A, plo, lineLength, M);
if any(F(:)), [x, y] = pickBest(B, F); return; end
[x, y] = pickBest(B, M);
end

function B = windowValues(A, pl, L, M)
[R, C] = size(A);
plo = 3 - pl;
B = -inf(R, C);
D = [0 1; 1 0; 1 1; 1 -1];
Wm = 10 .^ (0:L-1); Wm(L) = 1e6;
Wo = 0.9 * Wm;
[ys, xs] = find(M);
for k = 1:numel(ys)
    v = 0;
    for d = 1:4
        for s = -(L-1):0
            y0 = ys(k) + s * D(d,1); x0 = xs(k) + s * D(d,2);
            y1 = y0 + (L-1) * D(d,1); x1 = x0 + (L-1) * D(d,2);
            if min([y0 y1]) < 1 || max([y0 y1]) > R || min([x0 x1]) < 1 || max([x0 x1]) > C
                continue;
            end
            mine = 0; theirs = 0;
            for t = 0:L-1
                c = A(y0 + t * D(d,1), x0 + t * D(d,2));
                if c == pl, mine = mine + 1; elseif c == plo, theirs = theirs + 1; end
            end
            if theirs == 0
                v = v + Wm(mine + 1);
            end
            if mine == 0
                v = v + Wo(theirs + 1);
            end
        end
    end
    B(ys(k), xs(k)) = v;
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
