function testEngine(bot)
root = fileparts(mfilename('fullpath'));
addpath(fullfile(root,'harness'), fullfile(root,'engine'), root);
if nargin < 1, bot = @gomokuV1; end
n = 0;
A = mod(reshape(1:625,25,25),2) + 1; [x,y] = bot(A,1,5); assert(x==-1 && y==-1); n=n+1;
A(7,19) = 0; [x,y] = bot(A,2,5); assert(x==19 && y==7, 'one-empty'); n=n+1;
[x,y] = bot(zeros(25),1,5); assert(gk_isLegal(zeros(25),x,y)); n=n+1;
for p = [1 2]
    for s = [1 1; 25 1; 1 25; 25 25; 13 1; 1 13; 25 13; 13 25]'
        A = zeros(25); A(s(2),s(1)) = 3-p; [x,y] = bot(A,p,5); assert(gk_isLegal(A,x,y)); n=n+1;
    end
end
for L = [3 4]
    for N = [3 5 7 10]
        A = zeros(N); A(1,1) = 1; [x,y] = bot(A,2,L); assert(gk_isLegal(A,x,y)); n=n+1;
    end
end
A = zeros(10,20); A(10,20) = 1; [x,y] = bot(A,2,5); assert(gk_isLegal(A,x,y)); n=n+1;
A = zeros(25); A(3,16:19) = 1; A(20,3) = 2; A(10,10) = 2; A(11,11) = 2; A(12,13) = 2;
[x,y] = bot(A,1,5); assert((x==20 && y==3) || (x==15 && y==3), 'transpose'); n=n+1;
C = gk_loadCases(fullfile(root,'tests','tactical_cases.json'));
ids = find(cellfun(@(c) ~strcmp(c.mode,'legal_only'), C));
for i = ids(1:40)'
    c = C{i}; A0 = gk_caseBoard(c); N = size(A0,1);
    M0 = zeros(N); for k = 1:size(c.allowedMoves,1), M0(c.allowedMoves(k,2), c.allowedMoves(k,1)) = 1; end
    for t = 1:8
        A = d4(A0,t); M = d4(M0,t); [x,y] = bot(A,c.player,5);
        assert(gk_isLegal(A,x,y) && M(y,x)==1, 'D4 case %s t=%d', c.id, t); n=n+1;
    end
end
A = zeros(25); A(12:15,12) = 1; A(11,13) = 2; A(11,12) = 2; A(5,5) = 2;
[x1,y1] = bot(A,2,5); [x2,y2] = bot(A,2,5); assert(x1==x2 && y1==y2 && x1==12 && y1==16); n=n+1;
if nargin(bot) == 4 || nargin(bot) < 0
    A = zeros(25); A(12:14,12) = 1; A(11,13) = 2; A(15,12) = 2;
    o = struct('maxNodes', 300, 'searchTime', 100, 'deepenStop', 100, 'totalTime', 100, 'vcfTime', 100);
    try
        [x1,y1] = bot(A,2,5,o); [x2,y2] = bot(A,2,5,o); assert(x1==x2 && y1==y2, 'fixed-node repeatability'); n=n+1;
    catch err
        if ~strcmp(err.identifier, 'MATLAB:TooManyInputs'), rethrow(err); end
    end
end
fprintf('testEngine(%s): %d checks passed\n', func2str(bot), n);
end
function B = d4(A, t)
B = rot90(A, mod(t-1,4)); if t > 4, B = B.'; end
end
