function gk_pairs(T, label)
n = height(T) / 2; a = 0; b = 0; none = 0;
for k = 1:n
    r1 = T.result{2*k-1}; r2 = T.result{2*k};
    if strcmp(r1,'W') && strcmp(r2,'W'), a = a + 1;
    elseif strcmp(r1,'L') && strcmp(r2,'L'), b = b + 1;
    else, none = none + 1; end
end
fprintf('%-40s pairs %d: engine sweeps %d, opponent sweeps %d, split %d\n', label, n, a, b, none);
end
