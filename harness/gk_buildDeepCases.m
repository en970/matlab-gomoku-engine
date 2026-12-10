function cases = gk_buildDeepCases(families, seed, basesPerFamily, outFile, wallLimit, vcfLengths)
if nargin < 1 || isempty(families), families = {'defend_three', 'opponent_vcf', 'own_vcf', 'fork', 'edge_false_three', 'counter_attack'}; end
if ischar(families), families = {families}; end
if nargin < 2 || isempty(seed), seed = 2026; end
if nargin < 3 || isempty(basesPerFamily), basesPerFamily = 10; end
if nargin < 5 || isempty(wallLimit), wallLimit = 480; end
if nargin < 6 || isempty(vcfLengths), vcfLengths = [2 4]; end
dense = vcfLengths(1) >= 4;
root = fileparts(fileparts(mfilename('fullpath')));
if nargin < 4 || isempty(outFile), outFile = fullfile(root, 'tests', 'deep_cases.mat'); end
rng(seed, 'twister');
started = tic;
cases = emptyCases();
seen = containers.Map();
for f = 1:numel(families)
    family = families{f};
    accepted = 0;
    attempts = 0;
    familyBudget = wallLimit * f / numel(families);
    while accepted < basesPerFamily && toc(started) < familyBudget
        attempts = attempts + 1;
        [A, pl, variant, ok] = proposeBoard(family, dense);
        if ~ok, continue; end
        proverOpts = labelOptions(family);
        [S, info, ok] = labelBoard(A, pl, family, vcfLengths, proverOpts);
        if ~ok, continue; end
        accepted = accepted + 1;
        baseId = sprintf('%s-%d-%02d', family, seed, accepted);
        transforms = randperm(8, 2) - 1;
        for v = 1:2
            swapped = v == 2;
            B = transformBoard(A, transforms(v));
            player = pl;
            if swapped, B = swapIds(B); player = 3 - pl; end
            expected = transformBoard(S.allowedMask, transforms(v));
            T = gk_proveCase(B, player, 5, proverOpts);
            if ~T.settled
                fprintf('variant %d of %s skipped: node limit reached after transform\n', v, baseId);
                continue;
            end
            if ~isequal(T.allowedMask, expected) || ~strcmp(T.kind, S.kind) || ~T.settled
                save(fullfile(tempdir, sprintf('deep_mismatch_%s.mat', baseId)), 'A', 'pl', 'B', 'player', 'S', 'T', 'expected');
                error('deep:transform', 'transformed label mismatch in %s (settled %d, kind %s/%s, allowed %d/%d)', ...
                    baseId, T.settled, S.kind, T.kind, nnz(expected), nnz(T.allowedMask));
            end
            key = sprintf('%d', [B(:); player]);
            if isKey(seen, key), continue; end
            seen(key) = true;
            c = struct();
            c.id = sprintf('%s-v%d', baseId, v);
            c.family = family;
            c.variant = variant;
            c.player = player;
            c.board = int8(B);
            c.allowed = T.allowed;
            c.allowedMask = T.allowedMask;
            c.lossMask = T.lossMask;
            c.kind = T.kind;
            c.strict = T.strict;
            c.ownVcfLength = info.ownLength;
            c.opponentVcfLength = info.opponentLength;
            c.transform = transforms(v);
            c.swapped = swapped;
            c.proverNodes = T.nodes;
            c.defenceThrees = proverOpts.defendThrees * strcmp(T.kind, 'defence');
            c.relabelled = zeros(0, 1);
            cases(end + 1, 1) = c;
        end
        fprintf('%6.0fs %-18s base %2d (attempt %4d) %-14s kind %-7s allowed %d strict %d own %d opp %d\n', ...
            toc(started), family, accepted, attempts, variant, S.kind, size(S.allowed, 1), S.strict, info.ownLength, info.opponentLength);
    end
    fprintf('%s: %d bases from %d attempts\n', family, accepted, attempts);
end
save(outFile, 'cases');
fprintf('saved %d cases to %s in %.0f s\n', numel(cases), outFile, toc(started));
end

function cases = emptyCases()
cases = struct('id', {}, 'family', {}, 'variant', {}, 'player', {}, 'board', {}, 'allowed', {}, ...
    'allowedMask', {}, 'lossMask', {}, 'kind', {}, 'strict', {}, 'ownVcfLength', {}, ...
    'opponentVcfLength', {}, 'transform', {}, 'swapped', {}, 'proverNodes', {}, 'defenceThrees', {}, 'relabelled', {});
end

function opts = labelOptions(family)
opts = struct('defendThrees', 1);
if any(strcmp(family, {'defend_three', 'opponent_vcf', 'opponent_vct', 'edge_false_three'})), opts.defendThrees = 2; end
end

function [A, pl, variant, ok] = proposeBoard(family, dense)
A = zeros(25);
pl = randi(2);
op = 3 - pl;
ok = true;
centre = pickCentre();
switch family
    case 'defend_three'
        if rand < 0.5, shape = [-1 0 1]; variant = 'open_three'; else, shape = [-1 0 2]; variant = 'broken_three'; end
        [A, ok] = placeLine(A, centre, randomDirection(), shape, op, setdiff([-3 -2 1 2 3 4], shape));
        A = addNoise(A, centre, pl, randi([3 7]), op, randi([1 4]));
    case {'opponent_vcf', 'opponent_vct'}
        variant = 'cluster';
        n = randi([6 9]) + 3 * dense;
        A = addNoise(A, centre, op, n, pl, n - randi([0 2]));
    case {'own_vcf', 'own_vct'}
        variant = 'cluster';
        n = randi([6 9]) + 3 * dense;
        A = addNoise(A, centre, pl, n, op, n + randi([-1 1]));
    case 'fork'
        steps = [0 1; 1 0; 1 1; -1 1];
        dirs = bsxfun(@times, steps(randperm(4, 2), :), 2 * (rand(2, 1) < 0.5) - 1);
        if rand < 0.5
            variant = 'four_three';
            [A, ok1] = placeLine(A, centre, dirs(1, :), [-3 -2 -1], pl, [0 1 2]);
            [A, ok2] = placeLine(A, centre, dirs(2, :), [-2 -1], pl, [-3 -4 1 2 3]);
            [A, ok3] = placeLine(A, centre, dirs(1, :), -4, op, []);
            ok = ok1 && ok2 && ok3;
        else
            variant = 'three_three';
            [A, ok1] = placeLine(A, centre, dirs(1, :), [-2 -1], pl, [0 -3 -4 1 2]);
            [A, ok2] = placeLine(A, centre, dirs(2, :), [-2 -1], pl, [-3 -4 1 2]);
            ok = ok1 && ok2;
        end
        A = addNoise(A, centre, pl, randi([1 3]), op, randi([3 6]));
    case 'edge_false_three'
        [A, ok1] = placeEdgeThree(A, op);
        other = pickCentre();
        if rand < 0.5
            variant = 'real_threat_elsewhere';
            [A, ok2] = placeLine(A, other, randomDirection(), [-1 0 1], op, [-2 2]);
            A = addNoise(A, other, pl, randi([2 5]), op, randi([0 2]));
        else
            variant = 'own_win_elsewhere';
            [A, ok2] = placeLine(A, other, randomDirection(), [-1 0 1], pl, [-2 2]);
            A = addNoise(A, other, pl, randi([1 3]), op, randi([2 4]));
        end
        ok = ok1 && ok2;
    case 'counter_attack'
        [A, ok1] = placeLine(A, centre, randomDirection(), [-1 0 1], op, [-2 2]);
        other = centre + randi([-5 5], 1, 2);
        if rand < 0.5
            variant = 'own_cluster';
            A = addNoise(A, other, pl, randi([5 8]), op, randi([3 6]));
        else
            variant = 'own_three';
            [A, ok2] = placeLine(A, other, randomDirection(), [-1 0 2], pl, [-2 3]);
            ok1 = ok1 && ok2;
            A = addNoise(A, other, pl, randi([1 3]), op, randi([2 5]));
        end
        ok = ok1;
    otherwise
        error('deep:family', 'unknown family %s', family);
end
if ok, ok = gk_boardWinner(A, 5) == 0 && nnz(A) < 40; end
end

function centre = pickCentre()
region = randi(3);
switch region
    case 1
        corner = [randi([3 5]) randi([3 5])];
        if rand < 0.5, corner(1) = 26 - corner(1); end
        if rand < 0.5, corner(2) = 26 - corner(2); end
        centre = corner;
    case 2
        centre = [randi([3 5]) randi([7 19])];
        if rand < 0.5, centre(1) = 26 - centre(1); end
        if rand < 0.5, centre = fliplr(centre); end
    otherwise
        centre = [randi([8 18]) randi([8 18])];
end
end

function step = randomDirection()
steps = [0 1; 1 0; 1 1; -1 1];
step = steps(randi(4), :);
if rand < 0.5, step = -step; end
end

function [A, ok] = placeLine(A, centre, step, offsets, p, emptyOffsets)
ok = true;
for k = offsets
    pos = centre + k * step;
    if any(pos < 1 | pos > 25) || A(pos(1), pos(2)) ~= 0, ok = false; return; end
    A(pos(1), pos(2)) = p;
end
for k = emptyOffsets
    pos = centre + k * step;
    if any(pos < 1 | pos > 25) || A(pos(1), pos(2)) ~= 0, ok = false; return; end
end
end

function [A, ok] = placeEdgeThree(A, p)
ok = true;
side = randi(4);
along = randi([4 22]);
d = randi(3);
switch side
    case 1, start = [1 along]; inward = [1 0];
    case 2, start = [25 along]; inward = [-1 0];
    case 3, start = [along 1]; inward = [0 1];
    otherwise, start = [along 25]; inward = [0 -1];
end
if d == 2
    step = inward + fliplr(abs(inward)) * (2 * (rand < 0.5) - 1);
else
    step = inward;
end
for k = 0:4
    pos = start + k * step;
    if any(pos < 1 | pos > 25), ok = false; return; end
    if k < 3, A(pos(1), pos(2)) = p; end
end
end

function A = addNoise(A, centre, p1, n1, p2, n2)
for p = [p1 p2]
    if p == p1, n = n1; else, n = n2; end
    placed = 0; tries = 0;
    while placed < n && tries < 200
        tries = tries + 1;
        pos = centre + randi([-3 3], 1, 2);
        if any(pos < 1 | pos > 25) || A(pos(1), pos(2)) ~= 0, continue; end
        A(pos(1), pos(2)) = p;
        placed = placed + 1;
    end
end
end

function [S, info, ok] = labelBoard(A, pl, family, vcfLengths, proverOpts)
S = []; ok = false;
op = 3 - pl;
info = struct('ownLength', 0, 'opponentLength', 0);
if ~isempty(gk_legalWins(A, pl, 5)) || ~isempty(gk_legalWins(A, op, 5)), return; end
own = gk_proveCase(A, pl, 5, struct('mode', 'vcf', 'maxFours', 8));
theirs = gk_proveCase(A, op, 5, struct('mode', 'vcf', 'maxFours', 8));
if own.status == -1 || theirs.status == -1, return; end
info.ownLength = own.length * (own.status == 1);
info.opponentLength = theirs.length * (theirs.status == 1);
switch family
    case 'defend_three'
        if info.ownLength > 0 || info.opponentLength ~= 1, return; end
    case 'opponent_vcf'
        if info.ownLength > 0 || info.opponentLength < vcfLengths(1) || info.opponentLength > vcfLengths(2), return; end
    case 'own_vcf'
        if info.ownLength < vcfLengths(1) || info.ownLength > vcfLengths(2), return; end
    case 'fork'
        if info.ownLength == 1 || info.ownLength > 2, return; end
    case 'edge_false_three'
    case 'counter_attack'
        if info.ownLength < 1 || info.ownLength > 4 || info.opponentLength ~= 1, return; end
    case 'opponent_vct'
        if info.ownLength > 0 || info.opponentLength > 0 || theirs.status ~= 0, return; end
        Q = gk_proveCase(A, op, 5, struct('mode', 'choose'));
        if Q.status ~= 1, return; end
    case 'own_vct'
        if info.ownLength > 0 || own.status ~= 0, return; end
        Q = gk_proveCase(A, pl, 5, struct('mode', 'choose'));
        if Q.status ~= 1, return; end
end
S = gk_proveCase(A, pl, 5, proverOpts);
if ~S.settled, return; end
allowedCount = size(S.allowed, 1);
switch family
    case {'defend_three', 'opponent_vcf', 'opponent_vct'}
        ok = strcmp(S.kind, 'defence') && allowedCount >= 1 && allowedCount <= 8;
    case {'own_vcf', 'counter_attack'}
        ok = strcmp(S.kind, 'attack') && allowedCount <= 8;
    case {'fork', 'own_vct'}
        ok = strcmp(S.kind, 'attack') && allowedCount <= 6;
    case 'edge_false_three'
        edgeCells = edgeThreeNeighbours(A, op);
        if isempty(edgeCells), return; end
        if strcmp(S.kind, 'defence')
            ok = allowedCount >= 1 && allowedCount <= 8 && all(S.lossMask(edgeCells)) && info.opponentLength == 1;
        else
            ok = allowedCount <= 8 && ~any(S.winMask(edgeCells)) && info.ownLength >= 1;
        end
end
end

function cells = edgeThreeNeighbours(A, p)
cells = zeros(0, 1);
steps = [0 1; 1 0; 1 1; -1 1];
[ys, xs] = find(A == p);
for k = 1:numel(ys)
    for d = 1:4
        for sgn = [1 -1]
            step = sgn * steps(d, :);
            before = [ys(k) xs(k)] - step;
            if all(before >= 1 & before <= 25), continue; end
            run = [ys(k) xs(k)] + (0:4)' * step;
            if any(run(:) < 1 | run(:) > 25), continue; end
            idx = sub2ind([25 25], run(:, 1), run(:, 2));
            if all(A(idx(1:3)) == p) && all(A(idx(4:5)) == 0)
                cells = [cells; idx(4:5)];
            end
        end
    end
end
cells = unique(cells);
end

function B = transformBoard(A, k)
B = rot90(A, mod(k, 4));
if k >= 4, B = fliplr(B); end
end

function B = swapIds(A)
B = A;
B(A == 1) = 2;
B(A == 2) = 1;
end
