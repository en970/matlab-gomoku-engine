function A = sparGreedyBoard(N, target, seed, pattern)
if nargin < 4, pattern = 'any'; end
rng(seed, 'twister');
A = zeros(N);
order = randperm(N * N);
if strcmp(pattern, 'edge')
    [r, c] = ind2sub([N N], order);
    keep = min([r - 1; N - r; c - 1; N - c], [], 1) <= 1;
    order = order(keep);
end
placed = 0;
for k = 1:numel(order)
    if placed >= target, break; end
    [r, c] = ind2sub([N N], order(k));
    p = randi(2);
    for q = [p 3 - p]
        A(r, c) = q;
        if ~gk_winAfterMove(A, c, r, q, 5), placed = placed + 1; break; end
        A(r, c) = 0;
    end
end
end
