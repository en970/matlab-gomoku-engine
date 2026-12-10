function [x, y] = sparEdge(A, pl, lineLength)
if nargin < 3 || isempty(lineLength), lineLength = 5; end
[x, y] = sparPatternCore(A, pl, lineLength, 0.9, 40, 0.6);
end
