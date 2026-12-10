function G = runMatch(bot1, bot2, varargin)
root = fileparts(mfilename('fullpath'));
addpath(fullfile(root,'harness'));
opts = struct(varargin{:});
G = gk_runMatch(bot1, bot2, opts);
fprintf('%s (P1) vs %s (P2): winner %d, %s, %d moves\n', func2str(bot1), func2str(bot2), G.winner, G.reason, size(G.moves,1));
end
