function [standings, games] = runTournament(bots, openings, seeds, outFile)
root = fileparts(mfilename('fullpath'));
addpath(fullfile(root,'harness'));
if nargin < 2 || isempty(openings), openings = {zeros(0,3)}; end
if nargin < 3 || isempty(seeds), seeds = 1; end
n = numel(bots);
names = cellfun(@botName, bots, 'UniformOutput', false);
points = zeros(n,1); wins = zeros(n,1); draws = zeros(n,1); losses = zeros(n,1);
faults = zeros(n,1); maxMs = zeros(n,1);
rows = {};
for i = 1:n
    for j = 1:n
        if i == j, continue; end
        for o = 1:numel(openings)
            for s = seeds
                G = gk_runMatch(bots{i}, bots{j}, struct('seed', s, 'opening', openings{o}));
                k = size(openings{o}, 1);
                t1 = G.times(1 + mod(k, 2):2:end);
                t2 = G.times(2 - mod(k, 2):2:end);
                maxMs(i) = max([maxMs(i); 1000*t1]); maxMs(j) = max([maxMs(j); 1000*t2]);
                if G.winner == 0
                    points([i j]) = points([i j]) + 1; draws([i j]) = draws([i j]) + 1;
                else
                    w = i; l = j; if G.winner == 2, w = j; l = i; end
                    points(w) = points(w) + 3; wins(w) = wins(w) + 1; losses(l) = losses(l) + 1;
                    if ~strcmp(G.reason, 'five'), faults(l) = faults(l) + 1; end
                end
                rows(end+1,:) = {names{i}, names{j}, o, s, G.winner, G.reason, size(G.moves,1), mat2str(G.moves(:,1:2))};
            end
        end
    end
end
standings = sortrows(table(names(:), points, wins, draws, losses, faults, maxMs, ...
    'VariableNames', {'bot','points','W','D','L','faults','max_ms'}), 'points', 'descend');
games = cell2table(rows, 'VariableNames', {'p1','p2','opening','seed','winner','reason','moves','moveList'});
disp(standings);
if nargin >= 4 && ~isempty(outFile)
    writetable(games, outFile);
    writetable(standings, strrep(outFile, '.csv', '_standings.csv'));
end
end

function s = botName(b)
handleText = func2str(b);
s = handleText;
m = regexp(handleText, '(GomokuAI\w*|gomoku\w+|zoo\w+|spar\w+)', 'tokens', 'once');
if ~isempty(m), s = m{1}; end
opt = regexp(handleText, 'struct\((.*)\)', 'tokens', 'once');
if ~isempty(opt), s = [s '_' regexprep(opt{1}, '[^\w.]', '')]; end
end
