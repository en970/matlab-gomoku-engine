function S = gk_proveCase(A, pl, lineLength, opts)
if nargin < 3 || isempty(lineLength), lineLength = 5; end
if nargin < 4, opts = struct(); end
cfg = applyOptions(opts);
[rows, cols] = size(A);
L = lineLength;
board = double(A(:));
[windows, cellWindows] = buildWindows(rows, cols, L);
windowCount = size(windows, 1);
stoneCount = [sum(board(windows) == 1, 2), sum(board(windows) == 2, 2)];
nodes = 0;
totalNodes = 0;
nodeLimit = cfg.nodeLimit;
fullReplies = cfg.fullReplies;
opponent = 3 - pl;

switch cfg.mode
    case 'vcf'
        S = vcfQuery();
    case 'after'
        S = afterQuery();
    case 'choose'
        S = chooseQuery();
    otherwise
        S = classify();
end

    function Q = vcfQuery()
        Q = struct('status', 0, 'length', 0, 'proof', [], 'nodes', 0);
        for depth = 1:cfg.maxFours
            resetNodes();
            [status, proof] = solve(pl, 0, depth);
            Q.nodes = Q.nodes + nodes;
            Q.status = status;
            if status == 1, Q.length = depth; Q.proof = proof; return; end
            if status == 0 && ~reachedDepth(pl, depth), return; end
        end
    end

    function Q = chooseQuery()
        Q = struct('move', 0, 'status', 0, 'nodes', 0);
        own = winCellsOf(pl);
        if ~isempty(own), Q.move = own(1); Q.status = 1; return; end
        threats = winCellsOf(opponent);
        if numel(threats) >= 2, return; end
        if isscalar(threats), moves = threats; else, moves = unique([fourCellsOf(pl); threeCellsOf(pl)]); end
        for k = 1:numel(moves)
            resetNodes();
            status = afterMove(moves(k), pl, cfg.attackThrees, cfg.maxFours);
            Q.nodes = Q.nodes + nodes;
            if status == 1, Q.move = moves(k); Q.status = 1; return; end
            if status == -1, Q.status = -1; end
        end
    end

    function Q = afterQuery()
        resetNodes();
        Q = struct('status', afterMove(cfg.cells(1), pl, cfg.attackThrees, cfg.maxFours), 'nodes', 0);
        Q.nodes = nodes;
    end

    function resetNodes()
        totalNodes = totalNodes + nodes;
        nodes = 0;
    end

    function reached = reachedDepth(attacker, depth)
        reached = depth < cfg.maxFours && ~isempty(fourCellsOf(attacker));
    end

    function S = classify()
        empties = find(board == 0);
        winStatus = nan(rows * cols, 1);
        lossStatus = nan(rows * cols, 1);
        shortcut = false(rows * cols, 1);
        resetNodes();
        [passStatus, passProof] = shortestLine(opponent, cfg.maxFours);
        if passStatus == 1
            relevant = relevantCells(passProof, opponent);
            irrelevant = setdiff(empties, relevant);
            lossStatus(irrelevant) = 1;
            winStatus(irrelevant) = 0;
            shortcut(irrelevant) = true;
        end
        threatMoves = [fourCellsOf(pl); threeCellsOf(pl); winCellsOf(opponent)];
        for k = 1:numel(empties)
            spot = empties(k);
            if shortcut(spot), continue; end
            resetNodes();
            threesHere = cfg.attackThrees * any(threatMoves == spot);
            winStatus(spot) = afterMove(spot, pl, threesHere, cfg.maxFours);
            if winStatus(spot) == 1, lossStatus(spot) = 0; continue; end
            resetNodes();
            put(spot, pl);
            lossStatus(spot) = solve(opponent, cfg.defendThrees, cfg.maxFours);
            take(spot, pl);
        end
        resetNodes();
        classMap = zeros(rows, cols);
        classMap(board ~= 0) = 9;
        classMap(empties(winStatus(empties) == 1)) = 1;
        classMap(empties(lossStatus(empties) == 1 & winStatus(empties) ~= 1)) = -1;
        unknownWin = empties(winStatus(empties) == -1);
        unknownLoss = empties(lossStatus(empties) == -1 & winStatus(empties) ~= 1);
        S = struct();
        S.classMap = classMap;
        S.winMask = reshape(classMap == 1, rows, cols);
        S.lossMask = reshape(classMap == -1, rows, cols);
        S.unknownWinMask = false(rows, cols); S.unknownWinMask(unknownWin) = true;
        S.unknownLossMask = false(rows, cols); S.unknownLossMask(unknownLoss) = true;
        S.opponentPassWin = passStatus;
        S.shortcutCells = nnz(shortcut);
        S.nodes = totalNodes;
        if any(S.winMask(:))
            S.kind = 'attack';
            S.allowedMask = S.winMask;
            S.settled = ~any(S.unknownWinMask(:));
            nonWin = board == 0 & classMap(:) ~= 1;
            S.strict = S.settled && all(classMap(nonWin) == -1);
        else
            S.kind = 'defence';
            S.allowedMask = reshape(board == 0, rows, cols) & ~S.lossMask;
            S.settled = ~any(S.unknownLossMask(:)) && ~any(S.unknownWinMask(:));
            S.strict = S.settled;
        end
        [ay, ax] = find(S.allowedMask);
        S.allowed = [ax ay];
    end

    function [status, proof] = shortestLine(attacker, maxDepth)
        status = 0; proof = [];
        for depth = 1:maxDepth
            [status, proof] = solve(attacker, 0, depth);
            if status == 1, return; end
            if status == 0 && ~reachedDepth(attacker, depth), return; end
        end
    end

    function put(spot, p)
        board(spot) = p;
        ids = cellWindows{spot};
        stoneCount(ids, p) = stoneCount(ids, p) + 1;
    end

    function take(spot, p)
        board(spot) = 0;
        ids = cellWindows{spot};
        stoneCount(ids, p) = stoneCount(ids, p) - 1;
    end

    function cells = emptyCellsInWindows(mask)
        if ~any(mask), cells = zeros(0, 1); return; end
        members = windows(mask, :);
        members = members(:);
        cells = unique(members(board(members) == 0));
    end

    function cells = winCellsOf(p)
        cells = emptyCellsInWindows(stoneCount(:, p) == L - 1 & stoneCount(:, 3 - p) == 0);
    end

    function cells = fourCellsOf(p)
        cells = emptyCellsInWindows(stoneCount(:, p) == L - 2 & stoneCount(:, 3 - p) == 0);
    end

    function cells = threeCellsOf(p)
        cells = emptyCellsInWindows(stoneCount(:, p) == L - 3 & stoneCount(:, 3 - p) == 0);
    end

    function five = madeFive(spot, p)
        five = any(stoneCount(cellWindows{spot}, p) == L);
    end

    function proof = makeProof(attackCells, defendCells, finalCells, isLine)
        proof = struct('attack', attackCells(:), 'defend', defendCells(:), 'final', finalCells(:), 'isLine', isLine);
    end

    function [status, proof] = solve(attacker, threesLeft, foursLeft)
        proof = [];
        nodes = nodes + 1;
        if nodes > nodeLimit, status = -1; return; end
        defender = 3 - attacker;
        own = winCellsOf(attacker);
        if ~isempty(own), status = 1; proof = makeProof([], [], own, true); return; end
        threats = winCellsOf(defender);
        if numel(threats) >= 2, status = 0; return; end
        if isscalar(threats)
            moves = threats;
        else
            if foursLeft > 0, moves = fourCellsOf(attacker); else, moves = zeros(0, 1); end
            if threesLeft > 0, moves = [moves; setdiff(threeCellsOf(attacker), moves)]; end
        end
        status = 0;
        for k = 1:numel(moves)
            [s, sub] = afterMove(moves(k), attacker, threesLeft, foursLeft);
            if s == 1, status = 1; proof = sub; return; end
            if s == -1, status = -1; end
        end
    end

    function [status, proof] = afterMove(spot, attacker, threesLeft, foursLeft)
        proof = [];
        defender = 3 - attacker;
        put(spot, attacker);
        if madeFive(spot, attacker)
            status = 1; proof = makeProof(spot, [], [], true);
        elseif ~isempty(winCellsOf(defender))
            status = 0;
        else
            own = winCellsOf(attacker);
            if numel(own) >= 2
                status = 1; proof = makeProof(spot, [], own, true);
            elseif isscalar(own)
                if foursLeft <= 0
                    status = 0;
                else
                    put(own, defender);
                    [status, sub] = solve(attacker, threesLeft, foursLeft - 1);
                    take(own, defender);
                    if status == 1
                        proof = makeProof([spot; sub.attack], [own; sub.defend], sub.final, sub.isLine);
                    end
                end
            elseif threesLeft > 0
                status = quietProof(attacker, threesLeft - 1, foursLeft);
                if status == 1, proof = makeProof(spot, [], [], false); end
            else
                status = 0;
            end
        end
        take(spot, attacker);
    end

    function status = quietProof(attacker, threesLeft, foursLeft)
        defender = 3 - attacker;
        [passStatus, passProof] = solve(attacker, threesLeft, foursLeft);
        if passStatus ~= 1, status = passStatus; return; end
        if passProof.isLine && ~fullReplies
            replies = relevantCells(passProof, attacker);
        else
            replies = find(board == 0);
        end
        first = [fourCellsOf(defender); passProof.defend; passProof.attack; passProof.final];
        replies = [intersect(first, replies, 'stable'); setdiff(replies, first)];
        status = 1;
        for k = 1:numel(replies)
            put(replies(k), defender);
            s = solve(attacker, threesLeft, foursLeft);
            take(replies(k), defender);
            if s == 0, status = 0; return; end
            if s == -1, status = -1; end
        end
    end

    function cells = relevantCells(proof, attacker)
        defender = 3 - attacker;
        marked = false(rows * cols, 1);
        lineCells = [proof.attack; proof.defend; proof.final];
        marked(lineCells) = true;
        touching = unique(cell2mat(cellWindows([proof.attack; proof.final])));
        if ~isempty(touching)
            members = windows(touching, :);
            marked(members(:)) = true;
        end
        blocksPerWindow = zeros(windowCount, 1);
        for k = 1:numel(proof.defend)
            ids = cellWindows{proof.defend(k)};
            blocksPerWindow(ids) = blocksPerWindow(ids) + 1;
        end
        danger = stoneCount(:, attacker) == 0 & stoneCount(:, defender) + blocksPerWindow >= L - 2;
        if any(danger)
            members = windows(danger, :);
            marked(members(:)) = true;
        end
        cells = find(marked & board == 0);
    end
end

function cfg = applyOptions(opts)
cfg = struct('mode', 'classify', 'maxFours', 8, 'attackThrees', 1, 'defendThrees', 1, ...
    'nodeLimit', 250000, 'fullReplies', false, 'cells', []);
optionNames = fieldnames(opts);
for k = 1:numel(optionNames), cfg.(optionNames{k}) = opts.(optionNames{k}); end
end

function [windows, cellWindows] = buildWindows(rows, cols, L)
directions = [1 0; 0 1; 1 1; -1 1];
windows = zeros(0, L);
for d = 1:4
    dy = directions(d, 1); dx = directions(d, 2);
    for x = 1:cols
        for y = 1:rows
            ys = y + dy * (0:L-1);
            xs = x + dx * (0:L-1);
            if all(ys >= 1 & ys <= rows & xs >= 1 & xs <= cols)
                windows(end + 1, :) = (xs - 1) * rows + ys;
            end
        end
    end
end
cellWindows = cell(rows * cols, 1);
for w = 1:size(windows, 1)
    for k = 1:L
        cellWindows{windows(w, k)}(end + 1, 1) = w;
    end
end
end
