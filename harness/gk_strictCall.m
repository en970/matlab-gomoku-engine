function [x, y] = gk_strictCall(engine, A, p, L, opts)
if nargin < 5, opts = struct(); end
[x, y, info] = engine(A, p, L, opts);
if ~isempty(info.error)
    error('engine:caught', '%s', info.error);
end
end
