function gk_showBoard(A, lastXY)
[ys, xs] = find(A ~= 0);
if isempty(xs), disp('(empty)'); return; end
[R, C] = size(A);
x0 = max(1,min(xs)-2); x1 = min(C,max(xs)+2); y0 = max(1,min(ys)-2); y1 = min(R,max(ys)+2);
fprintf('    '); fprintf('%3d', x0:x1); fprintf('\n');
for y = y0:y1
    fprintf('%3d ', y);
    for x = x0:x1
        ch = '  .'; if A(y,x) == 1, ch = '  O'; elseif A(y,x) == 2, ch = '  X'; end
        if nargin > 1 && ~isempty(lastXY) && x == lastXY(1) && y == lastXY(2), ch(2) = '*'; end
        fprintf('%s', ch);
    end
    fprintf('\n');
end
end
