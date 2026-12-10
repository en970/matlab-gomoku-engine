function A = gk_caseBoard(c)
A = zeros(c.boardSize);
for j = 1:size(c.stones,1), A(c.stones(j,2), c.stones(j,1)) = c.stones(j,3); end
end
