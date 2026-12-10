function tf = gk_winAfterMove(A, x, y, pl, L)
[R, C] = size(A);
D = [1 0; 0 1; 1 1; 1 -1];
tf = false;
for d = 1:4
    dx = D(d,1); dy = D(d,2); n = 1;
    xx = x + dx; yy = y + dy;
    while xx >= 1 && xx <= C && yy >= 1 && yy <= R && A(yy,xx) == pl && n < L
        n = n + 1; xx = xx + dx; yy = yy + dy;
    end
    xx = x - dx; yy = y - dy;
    while xx >= 1 && xx <= C && yy >= 1 && yy <= R && A(yy,xx) == pl && n < L
        n = n + 1; xx = xx - dx; yy = yy - dy;
    end
    if n >= L, tf = true; return; end
end
end
