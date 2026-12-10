function O = sparEdgeOpenings(n, seed, N)
rng(seed, 'twister');
O = cell(1, n);
for i = 1:n
    k = randi([2 4]);
    near = [randi([2 4]), randi([N-3 N-1])];
    c = [near(randi(2)), randi([3 N-2])];
    if randi(2) == 2, c = fliplr(c); end
    if randi(3) == 1, c = [near(randi(2)), near(randi(2))]; end
    cells = zeros(0, 2);
    while size(cells, 1) < k
        p = min(max(c + randi([-2 2], 1, 2), 1), N);
        if ~ismember(p, cells, 'rows'), cells(end+1, :) = p; end
    end
    O{i} = [cells, 2 - mod((1:k)', 2)];
end
end
