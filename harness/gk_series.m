function T = gk_series(botA, botB, openings, seeds)
rows = {};
for o = 1:numel(openings)
    for s = seeds
        for side = 1:2
            opts = struct('seed', s, 'opening', openings{o});
            if side == 1
                G = gk_runMatch(botA, botB, opts);
            else
                G = gk_runMatch(botB, botA, opts);
            end
            result = 'D';
            if G.winner == side, result = 'W'; elseif G.winner == 3 - side, result = 'L'; end
            myTimes = G.times(mod((1:numel(G.times))', 2) == mod(side + size(openings{o},1), 2));
            rows(end+1,:) = {func2str(botA), func2str(botB), o, s, side, result, G.reason, ...
                size(G.moves,1), 1000*max([myTimes; 0]), 1000*prctile([myTimes; 0], 95), mat2str(G.moves(:,1:2))};
        end
    end
end
T = cell2table(rows, 'VariableNames', {'engine','opponent','opening','seed','side','result','reason','moves','max_ms','p95_ms','moveList'});
end
