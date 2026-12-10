function O = gk_randomOpenings(n, seed, N)
rng(seed, 'twister');
O = cell(1, n);
for i = 1:n
    k = randi([2 4]);
    c = randi([6 N-5], 1, 2);
    cells = zeros(0, 2);
    while size(cells,1) < k
        p = c + randi([-3 3], 1, 2);
        if ~ismember(p, cells, 'rows'), cells(end+1,:) = p; end
    end
    O{i} = [cells, 2 - mod((1:k)', 2)];
end
end
