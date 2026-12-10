function V = gk_verifyDeepCases(file, defenders, maxCases, strategyNodes)
root = fileparts(fileparts(mfilename('fullpath')));
if nargin < 1 || isempty(file), file = fullfile(root, 'tests', 'deep_cases.mat'); end
if nargin < 2 || isempty(defenders), defenders = {@gomokuV5, @nearRandomDefender}; end
loaded = load(file, 'cases');
cases = loaded.cases;
if nargin < 3 || isempty(maxCases), maxCases = numel(cases); end
if nargin < 4 || isempty(strategyNodes), strategyNodes = 600000; end
rng(99, 'twister');
rows = {};
for i = 1:min(maxCases, numel(cases))
    c = cases(i);
    A = double(c.board);
    if strcmp(c.kind, 'attack')
        claimed = find(c.allowedMask);
        winner = c.player;
    else
        claimed = find(c.lossMask & proximity(A, 2));
        winner = 3 - c.player;
    end
    if isempty(claimed), continue; end
    claimed = claimed(randperm(numel(claimed), min(2, numel(claimed))));
    if isfield(c, 'relabelled') && ~isempty(c.relabelled), claimed = unique([claimed(:); c.relabelled(:)]); end
    for m = claimed'
        for d = 1:numel(defenders)
            B = A;
            B(m) = c.player;
            [outcome, plies] = playOut(B, 3 - c.player, winner, defenders{d}, strategyNodes);
            rows(end + 1, :) = {c.id, c.kind, m, func2str(defenders{d}), outcome, plies};
            if ~strcmp(outcome, 'claim_held')
                fprintf('SOUNDNESS FAIL %s cell %d defender %s outcome %s\n', c.id, m, func2str(defenders{d}), outcome);
            end
        end
    end
end
V = cell2table(rows, 'VariableNames', {'id', 'kind', 'cell', 'defender', 'outcome', 'plies'});
fprintf('verified %d claims: %d held, %d failed\n', height(V), nnz(strcmp(V.outcome, 'claim_held')), nnz(~strcmp(V.outcome, 'claim_held')));
end

function [outcome, plies] = playOut(B, toMove, winner, defender, strategyNodes)
outcome = 'claim_held';
for plies = 1:60
    w = gk_boardWinner(B, 5);
    if w == winner, return; end
    if w ~= 0, outcome = 'defender_won'; return; end
    if toMove == winner
        Q = gk_proveCase(B, winner, 5, struct('mode', 'choose'));
        if Q.status ~= 1, Q = gk_proveCase(B, winner, 5, struct('mode', 'choose', 'attackThrees', 2, 'nodeLimit', strategyNodes)); end
        if Q.status ~= 1, outcome = 'strategy_lost_track'; return; end
        B(Q.move) = winner;
    else
        [x, y] = defender(B, toMove, 5);
        if ~gk_isLegal(B, x, y), outcome = 'defender_illegal'; return; end
        B(y, x) = toMove;
    end
    toMove = 3 - toMove;
end
outcome = 'no_result';
end

function near = proximity(A, radius)
near = conv2(double(A ~= 0), ones(2 * radius + 1), 'same') > 0;
end

function [x, y] = nearRandomDefender(A, p, L)
near = find(proximity(A, 1) & A == 0);
mine = gk_legalWins(A, p, L);
if ~isempty(mine), x = mine(1, 1); y = mine(1, 2); return; end
theirs = gk_legalWins(A, 3 - p, L);
if ~isempty(theirs), k = randi(size(theirs, 1)); x = theirs(k, 1); y = theirs(k, 2); return; end
[y, x] = ind2sub(size(A), near(randi(numel(near))));
end
