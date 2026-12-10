function cases = gk_mergeDeepCases(partFiles, outFile)
cases = [];
seen = containers.Map();
for f = 1:numel(partFiles)
    loaded = load(partFiles{f}, 'cases');
    for k = 1:numel(loaded.cases)
        c = loaded.cases(k);
        key = sprintf('%d', [double(c.board(:)); c.player]);
        if isKey(seen, key), continue; end
        seen(key) = true;
        if isempty(cases), cases = c; else, cases(end + 1, 1) = c; end
    end
end
order = {'defend_three', 'opponent_vcf', 'own_vcf', 'fork', 'edge_false_three', 'counter_attack', 'opponent_vct', 'own_vct'};
[~, rank] = ismember({cases.family}, order);
[~, idx] = sortrows([rank(:) (1:numel(cases))']);
cases = cases(idx);
save(outFile, 'cases');
fprintf('merged %d cases into %s\n', numel(cases), outFile);
end
