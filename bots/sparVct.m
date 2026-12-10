function [x, y] = sparVct(A, pl, lineLength)
if nargin < 3 || isempty(lineLength), lineLength = 5; end
op = 3 - pl;
k = 3;
o = struct('vcfTime', 0.05 * k, 'deepenStop', 0.09 * k, 'searchTime', 0.16 * k, 'totalTime', 0.18 * k, ...
    'vctTime', 0.025 * k, 'safeVctTime', 0.01 * k, 'defendVctStop', 0.07 * k, 'searchVctStop', 0.12 * k);
[x, y, info] = gomokuV6(A, pl, lineLength, o);
if x < 1 || any(strcmp(info.stage, {'win', 'block', 'lost', 'vcf', 'vct', 'centre'})), return; end
own = gk_proveCase(A, pl, lineLength, struct('mode', 'choose', 'attackThrees', 2, 'nodeLimit', 6000));
if own.status == 1, [y, x] = ind2sub(size(A), own.move); return; end
theirs = gk_proveCase(A, op, lineLength, struct('mode', 'choose', 'attackThrees', 2, 'nodeLimit', 4000));
if theirs.status ~= 1, return; end
first = sub2ind(size(A), y, x);
tried = first;
if ~stillLost(first), return; end
[R, C] = size(A);
[ty, tx] = ind2sub([R C], theirs.move);
[dy, dx] = ndgrid(-2:2, -2:2);
ny = ty + dy(:); nx = tx + dx(:);
ok = ny >= 1 & ny <= R & nx >= 1 & nx <= C;
cells = [theirs.move; sub2ind([R C], ny(ok), nx(ok))];
cells = cells(A(cells) == 0);
cells = unique(cells, 'stable');
for i = 1:min(numel(cells), 12)
    if any(tried == cells(i)), continue; end
    tried(end + 1) = cells(i);
    if ~stillLost(cells(i)), [y, x] = ind2sub([R C], cells(i)); return; end
end

    function lost = stillLost(cell)
        B = A;
        B(cell) = pl;
        Q = gk_proveCase(B, op, lineLength, struct('mode', 'choose', 'attackThrees', 2, 'nodeLimit', 2000));
        lost = Q.status == 1;
    end
end
