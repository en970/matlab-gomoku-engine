function [x, y] = zooCorner(A, pl, lineLength)
x = -1; y = -1;
[R, C] = size(A);
E = A == 0;
if ~any(E(:))
    return;
end
if ~any(A(:))
    cornerIndex = randi(4);
    if mod(cornerIndex, 2) == 1, x = 1; else, x = C; end
    if cornerIndex < 3, y = 1; else, y = R; end
    return;
end
if nnz(A) == 1
    [oy, ox] = find(A ~= 0);
    if A(1, ox) == 0
        x = ox; y = 1;
    else
        x = ox; y = R;
    end
    return;
end
W = winCells(A, pl, lineLength, E);
if any(W(:)), [x, y] = pickBest(zeros(R, C), W); return; end
W = winCells(A, 3 - pl, lineLength, E);
if any(W(:)), [x, y] = pickBest(zeros(R, C), W); return; end
B = expValues(A, pl, lineLength, 3, 4);
[x, y] = pickBest(B, E);
end

function B = expValues(A, pl, lineLength, ca, cd)
[R, C] = size(A);
plo = 3 - pl;
D = [0 1; 1 0; 1 1; 1 -1];
B = -ones(R, C);
for J = 1:R
    for I = 1:C
        if A(J,I) ~= 0
            continue;
        end
        v = 0;
        for K = 1:4
            [e1, m1, o1] = walkLine(A, J, I, D(K,1), D(K,2), pl, plo);
            [e2, m2, o2] = walkLine(A, J, I, -D(K,1), -D(K,2), pl, plo);
            if e1 + e2 >= lineLength - 1
                v = v + e1 + e2;
            end
            v = v + ca * exp(m1 + m2);
            if o1 + o2 > 2
                v = v + cd * exp(o1 + o2);
            end
        end
        B(J,I) = v;
    end
end
end

function [e, m, o] = walkLine(A, J, I, dy, dx, pl, plo)
[R, C] = size(A);
e = 0; m = 0; o = 0;
eOn = true; mOn = true; oOn = true;
yy = J + dy; xx = I + dx;
while yy >= 1 && yy <= R && xx >= 1 && xx <= C && (eOn || mOn || oOn)
    v = A(yy, xx);
    if eOn
        if v == 0 || v == pl, e = e + 1; else, eOn = false; end
    end
    if mOn
        if v == pl, m = m + 1; else, mOn = false; end
    end
    if oOn
        if v == plo, o = o + 1; else, oOn = false; end
    end
    yy = yy + dy; xx = xx + dx;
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
