function [x, y] = zooMinimax(A, pl, lineLength)
if nargin < 3 || isempty(lineLength), lineLength = 5; end
N = size(A,1); L = lineLength; o = 3 - pl;
wv = [0 1 10 100 1000 1e7 1e7];
if numel(wv) ~= L + 2, wv = [0 10.^(0:L-2) 1e7 1e7]; end
if ~any(A(:))
    x = ceil(N/2); y = ceil(N/2); return;
end
[gp, go, wp] = zmaps(A, pl, L, wv);
best = 0;
if any(wp(:))
    [~, best] = max(wp(:));
else
    C = topMoves(A, gp + go, 10);
    bv = -inf;
    for i = 1:numel(C)
        B = A; B(C(i)) = pl;
        [hp, ho] = zmaps(B, o, L, wv);
        R = topMoves(B, hp + ho, 10);
        if isempty(R)
            v = boardEval(B, pl, L, wv);
        else
            v = inf;
            for j = 1:numel(R)
                B2 = B; B2(R(j)) = o;
                v = min(v, boardEval(B2, pl, L, wv));
                if v <= bv, break; end
            end
        end
        if v > bv, bv = v; best = C(i); end
    end
end
if best == 0 || A(best) ~= 0
    f = find(A == 0); best = f(1);
end
[y, x] = ind2sub(size(A), best);
end
function C = topMoves(A, sc, k)
nr = conv2(double(A ~= 0), ones(5), 'same') > 0 & A == 0;
sc(~nr) = -inf;
[ss, ord] = sort(sc(:), 'descend');
C = ord(1:min(k, nnz(isfinite(ss))));
end
function e = boardEval(A, p, L, wv)
N = size(A,1); P = L-1; M = N + 2*P;
B = 3*ones(M); B(P+1:P+N, P+1:P+N) = A;
Xp = double(B == p); Xo = double(B == 3-p); Xb = double(B == 3);
K = {ones(1,L), ones(L,1), eye(L), fliplr(eye(L))};
e = 0;
for d = 1:4
    np = round(conv2(Xp, K{d}, 'valid')); no = round(conv2(Xo, K{d}, 'valid')); nb = round(conv2(Xb, K{d}, 'valid'));
    vp = no == 0 & nb == 0 & np > 0; vo = np == 0 & nb == 0 & no > 0;
    e = e + sum(wv(np(vp)+1)) - 1.2*sum(wv(no(vo)+1));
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
