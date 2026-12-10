function w = gk_boardWinner(A, L)
w = 0; [R, C] = size(A);
D = [1 0; 0 1; 1 1; 1 -1];
for p = 1:2
    found = false;
    for y = 1:R
        for x = 1:C
            if A(y,x) ~= p, continue; end
            for d = 1:4
                dx = D(d,1); dy = D(d,2);
                px = x - dx; py = y - dy;
                if px >= 1 && px <= C && py >= 1 && py <= R && A(py,px) == p, continue; end
                n = 0; xx = x; yy = y;
                while xx >= 1 && xx <= C && yy >= 1 && yy <= R && A(yy,xx) == p
                    n = n + 1; xx = xx + dx; yy = yy + dy;
                end
                if n >= L, found = true; break; end
            end
            if found, break; end
        end
        if found, break; end
    end
    if found, w = w + p; end
end
end
