function Z = gk_vctPuzzles()
M = {};
M(end+1,:) = {'H1_three_then_double_three', 1, 4, 'attack', 0, 0, { ...
    '..........'
    '..........'
    '..XX......'
    '......XX..'
    '....X.....'
    '..........'
    '.O.....O..'
    '..O....O..'
    '..........'}};
M(end+1,:) = {'H2_three_then_four_three', 1, 4, 'attack', 0, 0, { ...
    '..........'
    '....O.....'
    '....X..O..'
    '....X.....'
    '..XX......'
    '......XX..'
    '.O........'
    '.....O..O.'
    '..........'}};
M(end+1,:) = {'H3_edge_dead_three_decoy', 1, 4, 'decoy', 0, 0, { ...
    'XXX.......'
    '..........'
    '...X......'
    '...X......'
    '..........'
    '.....O.O..'
    '.O......O.'
    '..........'}};
M(end+1,:) = {'C1', 1, 4, 'attack', 0, 0, { ...
    '........'
    '.....OX.'
    '.O...OX.'
    '..O.X...'
    '..OX....'
    '...X.O..'
    '..X.....'
    '........'}};
M(end+1,:) = {'C2', 1, 4, 'attack', 0, 0, { ...
    '........'
    '..X..XO.'
    '...O..O.'
    '.XX.....'
    '...X..X.'
    '.O.O....'
    '.XO..O..'
    '........'}};
M(end+1,:) = {'C3', 1, 4, 'attack', 0, 0, { ...
    '........'
    '.X....X.'
    '.O..XO..'
    '.O.O....'
    '..X..O..'
    '.OX...O.'
    '...XX...'
    '........'}};
M(end+1,:) = {'C4', 1, 4, 'attack', 0, 0, { ...
    '........'
    '...OX...'
    '....X...'
    '......O.'
    '..X..X..'
    '.OO..O..'
    '.OXX.OX.'
    '........'}};
M(end+1,:) = {'C5', 1, 4, 'attack', 0, 0, { ...
    '........'
    '.XO.O...'
    '.X......'
    '.O.X.XO.'
    '.O.O.O..'
    '..X..X..'
    '...X....'
    '........'}};
M(end+1,:) = {'C6', 1, 4, 'attack', 0, 0, { ...
    '........'
    '.....XO.'
    '..O.X...'
    '..X.....'
    '.X.O.X..'
    '.XO...O.'
    '...O....'
    '........'}};
Z = struct('name', {}, 'A', {}, 'pl', {}, 'k', {}, 'kind', {}, 'base', {});
for i = 1:size(M, 1)
    rows = M{i, 7};
    S = zeros(numel(rows), numel(rows{1}));
    for r = 1:numel(rows)
        S(r, rows{r} == 'X') = 1;
        S(r, rows{r} == 'O') = 2;
    end
    switch M{i, 4}
        case 'decoy', variants = {'topleft', 'swap_topleft_T'};
        otherwise, variants = {'centre', 'topleft', 'bottomright', 'leftedge_T', 'swap_bottomleft', 'swap_rightedge_F', 'defend_centre'};
    end
    for v = 1:numel(variants)
        T = S; pl = 1; name = variants{v};
        if contains(name, '_T'), T = T.'; end
        if contains(name, '_F'), T = fliplr(T); end
        if startsWith(name, 'swap'), pl = 2; T = (T == 1) * 2 + (T == 2) * 1; end
        kind = M{i, 4};
        if startsWith(name, 'defend'), pl = 2; kind = 'defence'; end
        [ys, xs] = find(T);
        T = T(min(ys):max(ys), min(xs):max(xs));
        [h, w] = size(T);
        A = zeros(25);
        switch name
            case {'centre', 'defend_centre'}, r0 = 13 - floor(h / 2); c0 = 13 - floor(w / 2);
            case {'topleft', 'swap_topleft_T'}, r0 = 1; c0 = 1;
            case 'bottomright', r0 = 26 - h; c0 = 26 - w;
            case 'leftedge_T', r0 = 9; c0 = 1;
            case 'swap_bottomleft', r0 = 26 - h; c0 = 1;
            otherwise, r0 = 7; c0 = 26 - w;
        end
        A(r0:r0 + h - 1, c0:c0 + w - 1) = T;
        Z(end + 1) = struct('name', [M{i, 1} '_' name], 'A', A, 'pl', pl, 'k', M{i, 3}, 'kind', kind, 'base', M{i, 1});
    end
end
end
