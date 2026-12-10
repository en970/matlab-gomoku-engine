function [x, y] = zooShape(A, pl, lineLength)
if nargin < 3 || isempty(lineLength), lineLength = 5; end
N = size(A,1); L = lineLength;
if ~any(A(:))
    x = ceil(N/2); y = ceil(N/2); return;
end
S = setup(N, L);
S.t0 = tic; S.tl = 0.5; S.K = [10 7]; S.W = 1e9;
LS = zeros(numel(S.lines), 2);
for k = 1:numel(S.lines)
    LS(k,:) = lineScore(A(S.lines{k}), S);
end
best = 0;
for d = 1:4
    [~, m, ab] = nm(A, pl, d, -inf, inf, LS, S, true);
    if ab, break; end
    if m > 0, best = m; end
    if toc(S.t0) > 0.15, break; end
end
if best == 0 || A(best) ~= 0
    f = find(A == 0); best = f(1);
end
[y, x] = ind2sub(size(A), best);
end
function S = setup(N, L)
S.L = L; S.N = N;
lines = {}; [R, C] = ndgrid(1:N, 1:N); I = reshape(1:N*N, N, N);
for r = 1:N, lines{end+1} = I(r,:); end
for c = 1:N, lines{end+1} = I(:,c)'; end
for k = -(N-L):(N-L)
    lines{end+1} = diag(I, k)';
    lines{end+1} = diag(fliplr(I), k)';
end
S.lines = lines;
S.cellLines = zeros(N*N, 4);
cnt = zeros(N*N, 1);
for k = 1:numel(lines)
    for j = lines{k}
        cnt(j) = cnt(j) + 1; S.cellLines(j, cnt(j)) = k;
    end
end
pats = {repmat('x', 1, L)}; w = 1e7;
pats{end+1} = ['.' repmat('x', 1, L-1) '.']; w(end+1) = 2e5;
P = patterns(L, L-1, false); pats = [pats P]; w = [w 4000*ones(1, numel(P))];
P = patterns(L-1, L-2, true); pats = [pats P]; w = [w 1500*ones(1, numel(P))];
P = patterns(L, L-2, false); pats = [pats P]; w = [w 150*ones(1, numel(P))];
P = patterns(L-1, 2, true); pats = [pats P]; w = [w 40*ones(1, numel(P))];
P = patterns(L, 1, false); pats = [pats P]; w = [w 2*ones(1, numel(P))];
S.pats = pats; S.w = w;
end
function P = patterns(len, nx, wrap)
P = {};
cmb = nchoosek(1:len, nx);
for i = 1:size(cmb, 1)
    s = repmat('.', 1, len); s(cmb(i,:)) = 'x';
    if wrap, s = ['.' s '.']; end
    P{end+1} = s;
end
end
function v = lineScore(vals, S)
m1 = '.xo'; m2 = '.ox';
s1 = ['o' m1(vals+1) 'o']; s2 = ['o' m2(vals+1) 'o'];
v = [0 0];
if ~any(vals), return; end
for i = 1:numel(S.pats)
    v(1) = v(1) + S.w(i)*numel(strfind(s1, S.pats{i}));
    v(2) = v(2) + S.w(i)*numel(strfind(s2, S.pats{i}));
end
end
function [s, win] = runScore(A, r, c, p, N, L)
s = 0; win = false;
D = [0 1; 1 0; 1 1; 1 -1];
T = [500 1e4 1e5; 50 300 3000; 5 20 100; 0 1 4];
for d = 1:4
    n = 1; op = 0;
    for sg = [-1 1]
        rr = r + sg*D(d,1); cc = c + sg*D(d,2);
        while rr >= 1 && rr <= N && cc >= 1 && cc <= N && A(rr,cc) == p
            n = n + 1; rr = rr + sg*D(d,1); cc = cc + sg*D(d,2);
        end
        if rr >= 1 && rr <= N && cc >= 1 && cc <= N && A(rr,cc) == 0, op = op + 1; end
    end
    if n >= L, win = true; s = s + 1e7;
    elseif n == L-1, s = s + T(1, op+1);
    elseif n == L-2, s = s + T(2, op+1);
    elseif n == L-3, s = s + T(3, op+1);
    else, s = s + T(4, op+1);
    end
end
end
function e = evalLS(LS, p)
e = sum(LS(:,p)) - 1.1*sum(LS(:,3-p));
end
function [v, bm, ab] = nm(A, p, d, al, be, LS, S, isRoot)
bm = 0; ab = false; v = -inf;
if toc(S.t0) > S.tl, ab = true; v = 0; return; end
o = 3 - p; N = S.N; L = S.L;
nr = find(conv2(double(A ~= 0), ones(5), 'same') > 0 & A == 0);
if isempty(nr)
    nr = find(A == 0);
    if isempty(nr), v = 0; return; end
end
sc = zeros(numel(nr), 1); wn = false(numel(nr), 1); lz = wn;
for i = 1:numel(nr)
    [r, c] = ind2sub([N N], nr(i));
    [a, wn(i)] = runScore(A, r, c, p, N, L);
    [b, lz(i)] = runScore(A, r, c, o, N, L);
    sc(i) = a + 0.9*b;
end
if any(wn)
    bm = nr(find(wn, 1)); v = S.W + d; return;
end
if nnz(lz) >= 2
    bm = nr(find(lz, 1)); v = -S.W - d; return;
elseif nnz(lz) == 1
    C = nr(lz);
else
    [~, ord] = sort(sc, 'descend');
    C = nr(ord(1:min(S.K(2 - isRoot), numel(ord))));
end
for i = 1:numel(C)
    m = C(i);
    A(m) = p; L2 = LS;
    for k = S.cellLines(m, S.cellLines(m,:) > 0)
        L2(k,:) = lineScore(A(S.lines{k}), S);
    end
    if d <= 1
        val = evalLS(L2, p);
    else
        [cv, ~, ab] = nm(A, o, d-1, -be, -max(al, v), L2, S, false);
        val = -cv;
    end
    A(m) = 0;
    if ab, return; end
    if val > v, v = val; bm = m; end
    if v >= be, return; end
end
end
