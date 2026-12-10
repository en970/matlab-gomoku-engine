function [x, y] = zooThreat(A, pl, lineLength)
if nargin < 3 || isempty(lineLength), lineLength = 5; end
N = size(A,1); L = lineLength; o = 3 - pl;
wv = [0 2 20 180 1500 1e7 1e7];
if numel(wv) ~= L + 2, wv = [0 2*9.^(0:L-2) 1e7 1e7]; end
if ~any(A(:))
    x = ceil(N/2); y = ceil(N/2); return;
end
t0 = tic;
[gp, go, wp, wo] = zmaps(A, pl, L, wv);
best = 0;
if any(wp(:))
    [~, best] = max(wp(:));
elseif any(wo(:))
    s = gp; s(wo == 0) = -inf; [~, best] = max(s(:));
else
    S = struct('L', L, 'wv', wv, 't0', t0, 'tl', 0.22, 'n', 0, 'nmax', 600);
    [ok, m] = vcf(A, pl, 12, S);
    if ok
        best = m;
    else
        S.t0 = tic;
        [opp, om, seq] = vcf(A, o, 12, S);
        q = dangers(A, o, S);
        nr = conv2(double(A ~= 0), ones(5), 'same') > 0 & A == 0;
        sc = gp + 0.85*go; sc(~nr) = -inf;
        if ~opp && isempty(q)
            [~, best] = max(sc(:));
        else
            [ss, ord] = sort(sc(:), 'descend');
            C = unique([om(om > 0); seq(:); q; ord(1:min(10, nnz(isfinite(ss))))], 'stable');
            C = C(A(C) == 0);
            bs = -inf; b2 = -inf; alt = 0;
            for i = 1:numel(C)
                B = A; B(C(i)) = pl;
                [~, ~, w3] = zmaps(B, pl, L, wv);
                okv = true;
                if opp && ~any(w3(:))
                    S.t0 = tic; S.tl = 0.05;
                    okv = ~vcf(B, o, 10, S);
                end
                if okv && sc(C(i)) > b2, b2 = sc(C(i)); alt = C(i); end
                okd = any(w3(:)) || (isempty(openFours(B, o, S)) && ~any(arrayfun(@(c) isDanger(B, o, c, S), q)));
                if okv && okd && sc(C(i)) > bs, bs = sc(C(i)); best = C(i); end
            end
            if best == 0, best = alt; end
            if best == 0 && ~isempty(q), best = q(1); end
            if best == 0, best = om; end
        end
    end
end
if best == 0 || A(best) ~= 0
    f = find(A == 0); best = f(1);
end
[y, x] = ind2sub(size(A), best);
end
function q = dangers(A, p, S)
q = openFours(A, p, S);
if ~isempty(q), return; end
g = zmaps(A, p, S.L, S.wv);
[~, f] = sort(g(:), 'descend'); f = f(1:min(6, nnz(isfinite(g))));
for i = 1:numel(f)
    if isDanger(A, p, f(i), S), q(end+1,1) = f(i); end
end
end
function t = isDanger(A, p, c, S)
t = false;
if A(c) ~= 0, return; end
B = A; B(c) = p;
[~, ~, w] = zmaps(B, p, S.L, S.wv);
if nnz(w) >= 2, t = true; return; end
q2 = openFours(B, p, S);
if nnz(w) > 0 && ~isempty(q2), t = true; return; end
if numel(q2) < 2, return; end
for i = 1:numel(q2)
    B2 = B; B2(q2(i)) = 3 - p;
    if isempty(openFours(B2, p, S)), return; end
end
t = true;
end
function q = openFours(A, p, S)
q = zeros(0,1);
[gp, ~, ~, ~, tp] = zmaps(A, p, S.L, S.wv);
f = find(tp(:) >= 2);
[~, k] = sort(gp(f), 'descend'); f = f(k);
for i = 1:numel(f)
    B = A; B(f(i)) = p;
    [~, ~, w] = zmaps(B, p, S.L, S.wv);
    if nnz(w) >= 2, q(end+1,1) = f(i); end
end
end
function [ok, m, seq] = vcf(A, p, depth, S)
ok = false; m = 0; seq = zeros(0,1);
if depth <= 0 || toc(S.t0) > S.tl, return; end
[gp, ~, wp, wo, tp] = zmaps(A, p, S.L, S.wv);
if any(wp(:)), [~, m] = max(wp(:)); ok = true; seq = m; return; end
if any(wo(:)), return; end
f = find(tp(:) > 0);
[~, k] = sort(gp(f), 'descend'); f = f(k(1:min(10, numel(k))));
for i = 1:numel(f)
    B = A; B(f(i)) = p;
    [~, ~, w2, wo2] = zmaps(B, p, S.L, S.wv);
    if any(wo2(:)), continue; end
    q = find(w2(:));
    if numel(q) >= 2, ok = true; m = f(i); seq = [f(i); q(:)]; return; end
    if numel(q) == 1
        B(q) = 3 - p;
        [ok2, ~, s2] = vcf(B, p, depth - 1, S);
        if ok2, ok = true; m = f(i); seq = [f(i); q; s2]; return; end
    end
    if toc(S.t0) > S.tl, return; end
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
