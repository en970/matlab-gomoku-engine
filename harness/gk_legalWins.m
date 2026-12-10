function W = gk_legalWins(A, pl, L)
[ys, xs] = find(A == 0);
keep = false(numel(xs),1);
for i = 1:numel(xs)
    keep(i) = gk_winAfterMove(A, xs(i), ys(i), pl, L);
end
W = [xs(keep) ys(keep)];
end
