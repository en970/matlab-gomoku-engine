function [x, y] = zooDeep(A, pl, lineLength)
if nargin < 3 || isempty(lineLength), lineLength = 5; end
t0 = tic;
N = size(A,1); L = lineLength;
S.L = L; S.wv = [0 3*9.^(0:L-2) 1e7 1e7]; S.W = 1e9; S.t0 = t0; S.tl = 0.95; S.K = [12 8]; S.dm = 0.9;
x = 0; y = 0;
if ~any(A(:))
    x = ceil(N/2); y = ceil(N/2); return;
end
[gp, ~, wp, wo] = zmaps(A, pl, L, S.wv);
best = 0;
if any(wp(:))
    [~, best] = max(wp(:));
elseif any(wo(:))
    s = gp; s(wo == 0) = -inf; [~, best] = max(s(:));
else
    for d = 1:12
        [v, m, ab] = nm(A, pl, d, -inf, inf, 0, S, true);
        if ab, break; end
        if m > 0, best = m; end
        if abs(v) >= S.W/2 || toc(t0) > 0.3*S.tl, break; end
    end
end
if best == 0 || A(best) ~= 0
    f = find(A == 0); best = f(1);
end
[y, x] = ind2sub(size(A), best);
end
function [v, bm, ab] = nm(A, p, d, al, be, E, S, isRoot)
bm = 0; ab = false; v = -inf;
if toc(S.t0) > S.tl, ab = true; v = 0; return; end
o = 3 - p;
[gp, go, wp, wo] = zmaps(A, p, S.L, S.wv);
if any(wp(:))
    [~, bm] = max(wp(:)); v = S.W + d; return;
end
f = find(wo(:));
if numel(f) >= 2
    bm = f(1); v = -S.W - d; return;
elseif numel(f) == 1
    C = f;
else
    nr = conv2(double(A ~= 0), ones(5), 'same') > 0 & A == 0;
    sc = gp + S.dm*go; sc(~nr) = -inf;
    [ss, ord] = sort(sc(:), 'descend');
    k = min(S.K(2 - isRoot), nnz(isfinite(ss)));
    C = ord(1:k);
    if isempty(C)
        C = find(A(:) == 0, 1);
        if isempty(C), v = 0; return; end
    end
end
for i = 1:numel(C)
    m = C(i); En = E + gp(m);
    if d <= 1
        val = En;
    else
        A(m) = p;
        [cv, ~, ab] = nm(A, o, d-1, -be, -max(al, v), -En, S, false);
        A(m) = 0;
        if ab, return; end
        val = -cv;
    end
    if val > v, v = val; bm = m; end
    if v >= be, return; end
end
end
function [gp, go, wp, wo, tp, to] = zmaps(A, p, L, wv)
N = size(A,1); P = L-1; M = N+2*P;
B = 3*ones(M); B(P+1:P+N, P+1:P+N) = A;
Xp = double(B==p); Xo = double(B==3-p); Xb = double(B==3);
c = L; gp = zeros(M); go = gp; wp = gp; wo = gp; tp = gp; to = gp;
D = [0 1; 1 0; 1 1; 1 -1];
for d = 1:4
    Ks = zeros(2*L-1); Ka = Ks;
    for t = 0:L-1
        Ks(c - t*D(d,1), c - t*D(d,2)) = 1;
        Ka(c + t*D(d,1), c + t*D(d,2)) = 1;
    end
    np = round(conv2(Xp, Ks, 'same')); no = round(conv2(Xo, Ks, 'same')); nb = round(conv2(Xb, Ks, 'same'));
    vp = no==0 & nb==0; vo = np==0 & nb==0;
    Gp = vp .* (wv(np+2) - wv(np+1)) + (vo & no>0) .* wv(no+1);
    Go = vo .* (wv(no+2) - wv(no+1)) + (vp & np>0) .* wv(np+1);
    gp = gp + conv2(Gp, Ka, 'same'); go = go + conv2(Go, Ka, 'same');
    wp = wp + conv2(double(vp & np==L-1), Ka, 'same'); wo = wo + conv2(double(vo & no==L-1), Ka, 'same');
    tp = tp + conv2(double(vp & np==L-2), Ka, 'same'); to = to + conv2(double(vo & no==L-2), Ka, 'same');
end
I = P+1:P+N; E = A~=0;
gp = gp(I,I); go = go(I,I); wp = round(wp(I,I)); wo = round(wo(I,I)); tp = round(tp(I,I)); to = round(to(I,I));
gp(E) = -inf; go(E) = -inf; wp(E) = 0; wo(E) = 0; tp(E) = 0; to(E) = 0;
end
