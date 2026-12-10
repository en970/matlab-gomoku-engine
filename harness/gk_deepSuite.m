function R = gk_deepSuite(bot, engineOpts, file, warmUp)
root = fileparts(fileparts(mfilename('fullpath')));
if nargin < 2, engineOpts = []; end
if nargin < 3 || isempty(file), file = fullfile(root, 'tests', 'deep_cases.mat'); end
if ischar(bot) || isstring(bot), bot = str2func(char(bot)); end
loaded = load(file, 'cases');
cases = loaded.cases;
n = numel(cases);
id = strings(n, 1); family = strings(n, 1); kind = strings(n, 1); status = strings(n, 1);
x = nan(n, 1); y = nan(n, 1); ms = nan(n, 1); blunder = false(n, 1); altWin = false(n, 1); reason = strings(n, 1);
reportsInfo = nargout(bot) >= 3;
if ~exist('warmUp', 'var') || warmUp
    try
        [~] = evalc('bot(double(cases(1).board), cases(1).player, 5)');
    catch
    end
end
for i = 1:n
    c = cases(i);
    id(i) = c.id; family(i) = c.family; kind(i) = c.kind;
    A = double(c.board);
    clear global;
    rng(1000 + i, 'twister');
    started = tic;
    try
        if reportsInfo && ~isempty(engineOpts)
            [~, xi, yi, info] = evalc('bot(A, c.player, 5, engineOpts)');
        elseif reportsInfo
            [~, xi, yi, info] = evalc('bot(A, c.player, 5)');
        else
            [~, xi, yi] = evalc('bot(A, c.player, 5)');
            info = struct('error', '');
        end
        ms(i) = 1000 * toc(started);
    catch
        ms(i) = 1000 * toc(started);
        status(i) = "error";
        continue;
    end
    [legal, why] = gk_isLegal(A, xi, yi);
    if ~legal, status(i) = "illegal"; reason(i) = string(why); continue; end
    x(i) = xi; y(i) = yi;
    if ~isempty(info.error), status(i) = "error"; continue; end
    blunder(i) = c.lossMask(yi, xi);
    if c.allowedMask(yi, xi), status(i) = "pass"; else, status(i) = "miss"; end
    if status(i) == "miss" && strcmp(c.kind, 'attack') && ~blunder(i)
        Q = gk_proveCase(A, c.player, 5, struct('mode', 'after', 'cells', sub2ind(size(A), yi, xi), 'attackThrees', 2, 'nodeLimit', 400000));
        if Q.status == 1, status(i) = "pass"; altWin(i) = true; end
    end
end
R = table(id, family, kind, status, x, y, ms, blunder, altWin, reason);
end
