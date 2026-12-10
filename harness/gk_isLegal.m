function [ok, why] = gk_isLegal(A, x, y)
ok = false; why = '';
if ~(isnumeric(x) && isnumeric(y) && isscalar(x) && isscalar(y))
    why = 'not_numeric_scalar'; return; end
if ~(isreal(x) && isreal(y) && isfinite(x) && isfinite(y))
    why = 'not_real_finite'; return; end
if x ~= fix(x) || y ~= fix(y), why = 'not_integer'; return; end
[R, C] = size(A);
if x < 1 || y < 1 || x > C || y > R, why = 'out_of_range'; return; end
if A(y,x) ~= 0, why = 'occupied'; return; end
ok = true;
end
