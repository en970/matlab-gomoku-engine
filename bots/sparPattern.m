function [x, y] = sparPattern(A, pl, lineLength)
if nargin < 3 || isempty(lineLength), lineLength = 5; end
[x, y] = sparPatternCore(A, pl, lineLength, 1.1, 0, 0.6);
end
