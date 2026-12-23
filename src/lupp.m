function I = lupp(U, k)
%lupp - Row selection via LU with partial pivoting (DEIM)
%   I = lupp(U) selects k = size(U, 2) rows from an n-by-k matrix U
%   (n >= k) using MATLAB's built-in LU factorization with partial
%   pivoting.
%
%   I = lupp(U, k) selects k rows (1 <= k <= min(size(U))) from U(:, 1:k).
%
%   Returns a 1-by-k row vector I of selected row indices in pivot order.
%
%   References:
%   S. Chaturantabut and D. C. Sorensen, "Nonlinear model reduction via
%   discrete empirical interpolation," SIAM J. Sci. Comput.,
%   32(5):2737-2764, 2010.
%   Z. Drmac and S. Gugercin, "A new selection operator for the discrete
%   empirical interpolation method--improved a priori error bound and
%   extensions," SIAM J. Sci. Comput., 38(2):A631-A648, 2016.

[n, r] = size(U);
if nargin < 2 || isempty(k)
    k = r;
end
if ~isscalar(k) || ~isnumeric(k) || ~isreal(k) || k < 1 || k > min(n, r) || k ~= floor(k)
    error('lupp:invalidK', 'k must be an integer between 1 and min(size(U)).');
end

if k == r
    [~, ~, p] = lu(U, 'vector');
else
    [~, ~, p] = lu(U(:, 1:k), 'vector');
end
I = reshape(p(1:k), 1, k);
end
