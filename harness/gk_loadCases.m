function C = gk_loadCases(file)
raw = jsondecode(fileread(file));
if isstruct(raw), C = num2cell(raw); else, C = raw; end
for i = 1:numel(C)
    c = C{i};
    c.allowedMoves = reshape(c.allowedMoves, [], 2);
    if isempty(c.ownWinningMoves), c.ownWinningMoves = zeros(0,2); else, c.ownWinningMoves = reshape(c.ownWinningMoves, [], 2); end
    if isempty(c.opponentWinningMoves), c.opponentWinningMoves = zeros(0,2); else, c.opponentWinningMoves = reshape(c.opponentWinningMoves, [], 2); end
    c.stones = reshape(c.stones, [], 3);
    C{i} = c;
end
end
