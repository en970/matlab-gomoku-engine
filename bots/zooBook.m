function [x, y] = zooBook(A, pl, lineLength)
if nargin < 3 || isempty(lineLength), lineLength = 5; end
N = size(A,1); L = lineLength; o = 3 - pl;
S.L = L; S.wv = [0 4 30 260 2200 1e7 1e7]; S.W = 1e9; S.t0 = tic; S.tl = 0.45; S.K = [10 7]; S.dm = 0.6;
if numel(S.wv) ~= L + 2, S.wv = [0 4*8.^(0:L-2) 1e7 1e7]; end
c0 = ceil(N/2);
if ~any(A(:))
    x = c0; y = c0; return;
end
[gp, go, wp, wo, ~, to] = zmaps(A, pl, L, S.wv);
best = 0;
if any(wp(:))
    [~, best] = max(wp(:));
elseif any(wo(:))
    s = gp; s(wo == 0) = -inf; [~, best] = max(s(:));
else
    best = book(A, pl, o, gp, go, to, c0);
    if best == 0
        for d = 1:3
            [~, m, ab] = nm(A, pl, d, -inf, inf, 0, S, true);
            if ab, break; end
            if m > 0, best = m; end
        end
    end
end
if best == 0 || A(best) ~= 0
    f = find(A == 0); best = f(1);
end
[y, x] = ind2sub(size(A), best);
end
function m = book(A, pl, o, gp, go, to, c0)
m = 0; N = size(A,1);
[mr, mc] = find(A == pl); [qr, qc] = find(A == o);
if numel(mr) > 3 || numel(qr) > 4 || any(to(:) > 0), return; end
if isempty(mr)
    [~, k] = min(abs(qr - c0) + abs(qc - c0));
    r = qr(k); c = qc(k);
    D = [sign(c0 - r) sign(c0 - c); 1 1; -1 -1; 1 -1; -1 1];
    D(D == 0) = 1;
    for i = 1:size(D,1)
        rr = r + D(i,1); cc = c + D(i,2);
        if rr >= 1 && rr <= N && cc >= 1 && cc <= N && A(rr,cc) == 0
            m = sub2ind([N N], rr, cc); return;
        end
    end
    return;
end
[~, k] = min(abs(mr - c0) + abs(mc - c0));
r = mr(k); c = mc(k);
T = [1 1; -1 -1; 1 -1; -1 1; 2 2; -2 -2; 2 -2; -2 2; 0 2; 2 0; 0 -2; -2 0; 1 2; 2 1];
lim = 0.7 * max(gp(:) + 0.5*go(:));
bs = -inf;
for i = 1:size(T,1)
    rr = r + T(i,1); cc = c + T(i,2);
    if rr < 2 || rr > N-1 || cc < 2 || cc > N-1 || A(rr,cc) ~= 0, continue; end
    if any(A(rr,cc) == o), continue; end
    blk = sum(sum(A(max(rr-1,1):min(rr+1,N), max(cc-1,1):min(cc+1,N)) == o));
    s = gp(rr,cc) + 0.5*go(rr,cc) - 5*blk - 0.5*i;
    if gp(rr,cc) + 0.5*go(rr,cc) >= lim && s > bs
        bs = s; m = sub2ind([N N], rr, cc);
    end
end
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
    nr = conv2(double(A ~= 0), ones(3), 'same') > 0 & A == 0;
    sc = gp + S.dm*go; sc(~nr) = -inf;
    [ss, ord] = sort(sc(:), 'descend');
    C = ord(1:min(S.K(2 - isRoot), nnz(isfinite(ss))));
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
