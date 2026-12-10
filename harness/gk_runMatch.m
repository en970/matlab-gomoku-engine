function G = gk_runMatch(bot1, bot2, opts)
if nargin < 3, opts = struct(); end
N = getf(opts,'N',25); L = getf(opts,'L',5); seed = getf(opts,'seed',1);
opening = getf(opts,'opening',zeros(0,3));
clear global;
rng(seed, 'twister');
A = zeros(N);
for k = 1:size(opening,1), A(opening(k,2), opening(k,1)) = opening(k,3); end
bots = {bot1, bot2};
pl = 1 + (nnz(A==1) > nnz(A==2));
moves = zeros(0,3); times = zeros(0,1);
G = struct('winner',0,'reason','','moves',[],'times',[],'whoWinCheck',NaN,'board',[]);
while true
    if ~any(A(:) == 0), G.reason = 'draw_full'; break; end
    t = tic;
    try
        [~, x, y] = evalc('feval(bots{pl}, A, pl, L)');
        dt = toc(t);
    catch ME
        G.winner = 3 - pl; G.reason = sprintf('error_p%d:%s', pl, ME.identifier);
        times(end+1,1) = toc(t); break;
    end
    times(end+1,1) = dt;
    [ok, why] = gk_isLegal(A, x, y);
    if ~ok
        G.winner = 3 - pl; G.reason = sprintf('illegal_p%d:%s', pl, why); break;
    end
    A(y,x) = pl; moves(end+1,:) = [x y pl];
    if gk_winAfterMove(A, x, y, pl, L)
        G.winner = pl; G.reason = 'five'; break;
    end
    pl = 3 - pl;
end
G.moves = moves; G.times = times; G.board = A;
w = gk_boardWinner(A, L);
if strcmp(G.reason,'five') || strcmp(G.reason,'draw_full')
    assert(w == G.winner, 'referee mismatch: oracle %d vs %d', w, G.winner);
end
if exist('WhoWin','file') == 2, G.whoWinCheck = WhoWin(A, L); end
end
function v = getf(s, f, d)
if isfield(s,f) && ~isempty(s.(f)), v = s.(f); else, v = d; end
end
