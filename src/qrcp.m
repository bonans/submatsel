function I = qrcp(U, k)
%qrcp - Row selection via column-pivoted QR (QDEIM)
%   I = qrcp(U) selects k = size(U, 2) rows from an n-by-k matrix U
%   (n >= k) by applying MATLAB's built-in column-pivoted QR to U'.
%
%   I = qrcp(U, k) selects k rows (1 <= k <= min(size(U))).
%
%   Returns a 1-by-k row vector I of selected row indices in pivot order.
%
%   References:
%   P. Businger and G. H. Golub, "Linear least squares solutions by
%   Householder transformations," Numer. Math., 7(3):269-276, 1965.
%   Z. Drmac and S. Gugercin, "A new selection operator for the discrete
%   empirical interpolation method--improved a priori error bound and
%   extensions," SIAM J. Sci. Comput., 38(2):A631-A648, 2016.

[n, r] = size(U);
if nargin < 2 || isempty(k)
    k = r;
end
if ~isscalar(k) || ~isnumeric(k) || ~isreal(k) || k < 1 || k > min(n, r) || k ~= floor(k)
    error('qrcp:invalidK', 'k must be an integer between 1 and min(size(U)).');
end

[~, ~, p] = qr(U', 'econ', 'vector');
I = reshape(p(1:k), 1, k);
end
