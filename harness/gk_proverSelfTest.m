function ok = gk_proverSelfTest()
ok = true;
ok = expectAllowed('open three', stones([11 13 2; 12 13 2; 13 13 2]), 1, [10 13; 14 13]) && ok;
ok = expectAllowed('broken three', stones([11 13 2; 12 13 2; 14 13 2]), 1, [10 13; 13 13; 15 13]) && ok;
ok = expectAllowed('open three player two', stones([11 13 1; 12 14 1; 13 15 1]), 2, [10 12; 14 16]) && ok;
S = gk_proveCase(stones([1 13 2; 2 13 2; 3 13 2]), 1, 5);
ok = report('edge false three has no losing cell', strcmp(S.kind, 'defence') && ~any(S.lossMask(:)) && S.settled) && ok;
S = gk_proveCase(stones([9 13 2; 10 13 1; 11 13 1; 12 13 1; 13 11 1; 13 12 1]), 1, 5);
ok = report('four-three found', S.winMask(13, 13) && strcmp(S.kind, 'attack')) && ok;
board = stones([11 13 1; 12 13 1; 13 11 1; 13 12 1]);
S = gk_proveCase(board, 1, 5);
ok = report('three-three found', S.winMask(13, 13) && strcmp(S.kind, 'attack')) && ok;
full = gk_proveCase(board, 1, 5, struct('mode', 'after', 'cells', sub2ind([25 25], 13, 13), 'fullReplies', true));
ok = report('three-three with every reply', full.status == 1) && ok;
board(13, 10) = 2;
S = gk_proveCase(board, 1, 5);
ok = report('three-three broken by one blocked end is not a proven win', ~S.winMask(13, 13)) && ok;
board = stones([11 13 1; 12 13 1; 13 11 1; 13 12 1; 20 20 2; 20 21 2; 20 22 2]);
S = gk_proveCase(board, 1, 5);
ok = report('three-three refuted by opponent open three', ~S.winMask(13, 13)) && ok;
S = gk_proveCase(stones([5 5 1; 6 5 1; 7 5 1; 8 5 1]), 1, 5);
ok = report('open four wins at both ends', S.winMask(5, 4) && S.winMask(5, 9)) && ok;
rngState = rng; rng(7, 'twister');
mismatches = 0;
for trial = 1:40
    A = zeros(25);
    cluster = randi([3 21], 1, 2);
    for k = 1:16
        y = min(25, max(1, cluster(1) + randi([-3 3]))); x = min(25, max(1, cluster(2) + randi([-3 3])));
        A(y, x) = 1 + mod(k, 2);
    end
    if gk_boardWinner(A, 5) ~= 0, continue; end
    S = gk_proveCase(A, 1, 5);
    W = gk_legalWins(A, 1, 5);
    for k = 1:size(W, 1)
        if ~S.winMask(W(k, 2), W(k, 1)), mismatches = mismatches + 1; end
    end
    [wy, wx] = find(S.winMask);
    for k = 1:numel(wy)
        if ~S.settled, break; end
        full = gk_proveCase(A, 1, 5, struct('mode', 'after', 'cells', sub2ind([25 25], wy(k), wx(k)), 'fullReplies', true));
        if full.status ~= 1, mismatches = mismatches + 1; fprintf('restriction mismatch trial %d cell %d,%d\n', trial, wx(k), wy(k)); end
    end
end
rng(rngState);
ok = report('random boards: immediate wins and full-reply recheck', mismatches == 0) && ok;
end

function A = stones(list)
A = zeros(25);
for k = 1:size(list, 1), A(list(k, 2), list(k, 1)) = list(k, 3); end
end

function ok = expectAllowed(name, A, pl, expected)
S = gk_proveCase(A, pl, 5);
got = sortrows(S.allowed);
ok = report(name, strcmp(S.kind, 'defence') && S.settled && isequal(got, sortrows(expected)));
if ~ok, disp(got); end
end

function ok = report(name, ok)
if ok, fprintf('PASS %s\n', name); else, fprintf('FAIL %s\n', name); end
end
