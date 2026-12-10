function [x, y] = zooGuard(A, pl, lineLength)
if nargin < 3 || isempty(lineLength), lineLength = 5; end
N = size(A,1); L = lineLength; o = 3 - pl;
wv = [0 1 12 140 1800 1e7 1e7];
if numel(wv) ~= L + 2, wv = [0 12.^(0:L-2) 1e7 1e7]; end
if ~any(A(:))
    x = ceil(N/2); y = ceil(N/2); return;
end
[gp, go, wp, wo, tp] = zmaps(A, pl, L, wv);
best = 0;
if any(wp(:))
    [~, best] = max(wp(:));
elseif any(wo(:))
    s = gp; s(wo == 0) = -inf; [~, best] = max(s(:));
else
    f = find(tp(:) > 0);
    [~, k] = sort(gp(f), 'descend'); f = f(k(1:min(8, numel(k))));
    for i = 1:numel(f)
        B = A; B(f(i)) = pl;
        [~, ~, w2] = zmaps(B, pl, L, wv);
        if nnz(w2) >= 2, best = f(i); break; end
    end
    if best == 0
        nr = conv2(double(A ~= 0), ones(5), 'same') > 0 & A == 0;
        sc = go + 0.5*gp; sc(~nr) = -inf;
        [ss, ord] = sort(sc(:), 'descend');
        C = ord(1:min(14, nnz(isfinite(ss))));
        bs = -inf;
        for i = 1:numel(C)
            B = A; B(C(i)) = pl;
            [hq, ~, wq, ~, tq] = zmaps(B, o, L, wv);
            h = sort(hq(isfinite(hq)), 'descend');
            if isempty(h), h = 0; end
            thr = h(1) + 0.4*sum(h(2:min(3, end))) + 1e6*nnz(wq) + 600*nnz(tq >= 2);
            if ~any(wq(:))
                nf = numel(openFours(B, o, L, wv)); thr = thr + 2e5*nf;
                if nf == 0
                    hq(~isfinite(hq)) = -inf; [~, oc] = sort(hq(:), 'descend');
                    for j = 1:min(8, numel(oc))
                        if isDanger(B, o, oc(j), L, wv), thr = thr + 1e5; end
                    end
                end
            end
            s = -thr + 0.6*gp(C(i));
            if s > bs, bs = s; best = C(i); end
        end
    end
end
if best == 0 || A(best) ~= 0
    f = find(A == 0); best = f(1);
end
[y, x] = ind2sub(size(A), best);
end
function t = isDanger(A, p, c, L, wv)
t = false;
if A(c) ~= 0, return; end
B = A; B(c) = p;
[~, ~, w] = zmaps(B, p, L, wv);
if nnz(w) >= 2, t = true; return; end
q2 = openFours(B, p, L, wv);
if nnz(w) > 0 && ~isempty(q2), t = true; return; end
if numel(q2) < 2, return; end
for i = 1:numel(q2)
    B2 = B; B2(q2(i)) = 3 - p;
    if isempty(openFours(B2, p, L, wv)), return; end
end
t = true;
end
function q = openFours(A, p, L, wv)
q = zeros(0,1);
[gp, ~, ~, ~, tp] = zmaps(A, p, L, wv);
f = find(tp(:) >= 2);
[~, k] = sort(gp(f), 'descend'); f = f(k);
for i = 1:numel(f)
    B = A; B(f(i)) = p;
    [~, ~, w] = zmaps(B, p, L, wv);
    if nnz(w) >= 2, q(end+1,1) = f(i); end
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
