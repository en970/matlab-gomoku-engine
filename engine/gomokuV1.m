function [x, y] = gomokuV1(A, pl, lineLength)
if nargin < 3 || isempty(lineLength), lineLength = 5; end
L = lineLength;
[R, C] = size(A);
op = 3 - pl;

e = find(A == 0, 1);
if isempty(e), x = -1; y = -1; return; end
[y, x] = ind2sub([R C], e);

if ~any(A(:))
    x = ceil(C/2); y = ceil(R/2); return;
end

occ = double(A ~= 0);
near = conv2(occ, ones(5), 'same') > 0 & A == 0;
[cy, cx] = find(near);
if isempty(cx), return; end

for i = 1:numel(cx)
    if winsAt(A, cx(i), cy(i), pl, L, R, C)
        x = cx(i); y = cy(i); return;
    end
end

ow = false(numel(cx),1);
for i = 1:numel(cx)
    ow(i) = winsAt(A, cx(i), cy(i), op, L, R, C);
end
if any(ow)
    cx = cx(ow); cy = cy(ow);
end

[Wa, Wd] = weights(L);
best = -inf;
for i = 1:numel(cx)
    s = scoreCell(A, cx(i), cy(i), pl, op, L, R, C, Wa, Wd);
    s = s - 1e-3 * (abs(cx(i) - (C+1)/2) + abs(cy(i) - (R+1)/2));
    if s > best
        best = s; x = cx(i); y = cy(i);
    end
end
end

function tf = winsAt(A, x, y, p, L, R, C)
D = [1 0; 0 1; 1 1; 1 -1];
tf = false;
for d = 1:4
    dx = D(d,1); dy = D(d,2); n = 1;
    xx = x + dx; yy = y + dy;
    while n < L && xx >= 1 && xx <= C && yy >= 1 && yy <= R && A(yy,xx) == p
        n = n + 1; xx = xx + dx; yy = yy + dy;
    end
    xx = x - dx; yy = y - dy;
    while n < L && xx >= 1 && xx <= C && yy >= 1 && yy <= R && A(yy,xx) == p
        n = n + 1; xx = xx - dx; yy = yy - dy;
    end
    if n >= L, tf = true; return; end
end
end

function s = scoreCell(A, x, y, pl, op, L, R, C, Wa, Wd)
D = [1 0; 0 1; 1 1; 1 -1];
s = 0;
for d = 1:4
    dx = D(d,1); dy = D(d,2);
    for off = 0:L-1
        sx = x - off*dx; sy = y - off*dy;
        ex = sx + (L-1)*dx; ey = sy + (L-1)*dy;
        if sx < 1 || sx > C || ex < 1 || ex > C || sy < 1 || sy > R || ey < 1 || ey > R
            continue;
        end
        nm = 0; no = 0;
        for k = 0:L-1
            v = A(sy + k*dy, sx + k*dx);
            if v == pl, nm = nm + 1; elseif v == op, no = no + 1; end
        end
        if no == 0, s = s + Wa(nm + 1); end
        if nm == 0, s = s + Wd(no + 1); end
    end
end
end

function [Wa, Wd] = weights(L)
if L == 5
    Wa = [1 12 150 2500 1e6];
    Wd = [1 10 120 2000 5e5];
else
    Wa = 12 .^ (0:L-1);
    Wd = 10 .^ (0:L-1);
end
end
