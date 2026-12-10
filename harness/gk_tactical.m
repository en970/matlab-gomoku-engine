function T = gk_tactical(bot, C)
N = numel(C); status = strings(N,1); mode = strings(N,1); sec = nan(N,1);
for i = 1:N
    c = C{i}; A = gk_caseBoard(c); mode(i) = string(c.mode);
    clear global; rng(1000 + i, 'twister');
    t = tic;
    try
        [~, x, y] = evalc('feval(bot, A, c.player, c.lineLength)');
        sec(i) = toc(t);
    catch ME
        sec(i) = toc(t); status(i) = "error"; continue;
    end
    [ok, why] = gk_isLegal(A, x, y);
    if ~ok, status(i) = "illegal_" + why; continue; end
    if c.mode == "legal_only", status(i) = "pass_legal";
    elseif any(all(c.allowedMoves == [x y], 2)), status(i) = "pass";
    else, status(i) = "miss"; end
end
T = table(mode, status, sec);
end
