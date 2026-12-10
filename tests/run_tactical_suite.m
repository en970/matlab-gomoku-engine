function report = run_tactical_suite(bot, fixtureFile)
if nargin < 2
    fixtureFile = fullfile(fileparts(mfilename('fullpath')), 'tactical_cases.json');
end
C = jsondecode(fileread(fixtureFile));
N = numel(C); ids = strings(N,1); modes = strings(N,1); status = strings(N,1);
seconds = nan(N,1); xs = nan(N,1); ys = nan(N,1);
for i=1:N
    c = C(i); ids(i)=string(c.id); modes(i)=string(c.mode);
    A=zeros(c.boardSize); S=c.stones;
    for j=1:size(S,1), A(S(j,2),S(j,1))=S(j,3); end
    t=tic;
    try
        [x,y]=bot(A,c.player,c.lineLength);
        seconds(i)=toc(t);
        if ~(isnumeric(x)&&isnumeric(y)&&isreal(x)&&isreal(y)&&isscalar(x)&&isscalar(y)&&isfinite(x)&&isfinite(y)&&x==fix(x)&&y==fix(y)&&x>=1&&y>=1&&x<=size(A,2)&&y<=size(A,1))
            status(i)="invalid_coordinates"; continue;
        end
        xs(i)=x; ys(i)=y;
        if A(y,x)~=0, status(i)="occupied"; continue; end
        if strcmp(c.mode,'legal_only')
            status(i)="pass_legal_only";
        elseif any(all(c.allowedMoves==[x,y],2))
            status(i)="pass_tactical";
        else
            status(i)="missed_required_move";
        end
    catch ME
        seconds(i)=toc(t); status(i)="error:"+string(ME.identifier);
    end
end
report=table(ids,modes,status,seconds,xs,ys);
disp(groupsummary(report,'status'));
end
