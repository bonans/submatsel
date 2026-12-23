function test_opt2row()
%test_opt2row - Unit tests for SubMatSel algorithms (opt2row, bsqr, maxvol)

here = fileparts(mfilename('fullpath'));
root = fileparts(here);
addpath(fullfile(root, 'src'));
addpath(fullfile(root, 'papers', 'opt2'));

rng(20261221, 'twister');
tol = 1e-11;

%% 1. Random orthonormal matrices (uniform and nonuniform weights, sum(w) <= 1)
for n = [2, 3, 4, 5, 10, 50, 200]
    for trial = 1:25
        [U, ~] = qr(randn(n, 2), 0);

        % Uniform weights
        [I, wnorm, invnorm] = opt2row(U);
        assert(numel(I) == 2 && I(1) < I(2) && I(1) >= 1 && I(2) <= n);
        sv = svd(U(I, :));
        spec_true = 1 / sv(2);
        frob_true = hypot(1 / sv(1), 1 / sv(2));
        assert(abs(invnorm - spec_true) <= tol * max(1, spec_true));
        assert(abs(wnorm - spec_true / sqrt(n)) <= tol);
        assert(spec_true <= sqrt(n) * (1 + tol));
        assert(frob_true <= sqrt(1.5 * n) * (1 + tol));

        % Random positive weights with sum(w) = 1 and sum(w) < 1
        for scale = [1.0, 0.7]
            w = rand(n, 1) + 0.05;
            w = scale * w / sum(w);
            [Iw, wnorm_w, invnorm_w] = opt2row(U, w);
            assert(numel(Iw) == 2 && Iw(1) < Iw(2));
            Aw = U(Iw, :) ./ sqrt(w(Iw));
            svw = svd(Aw);
            assert(abs(wnorm_w - 1 / svw(2)) <= tol);
            assert(abs(invnorm_w - 1 / min(svd(U(Iw, :)))) <= tol * max(1, invnorm_w));
            assert(1 / svw(2) <= 1 + tol);
            assert(hypot(1 / svw(1), 1 / svw(2)) <= sqrt(1.5) * (1 + tol));
        end
    end
end

%% 2. Edge cases: zero rows, parallel rows, and extreme row-norm scales
% Zero rows
[U0, ~] = qr(randn(12, 2), 0);
U_zero = [zeros(3, 2); U0(1:5, :); zeros(4, 2); U0(6:12, :); zeros(2, 2)];
[I_z, wnorm_z, invnorm_z] = opt2row(U_zero);
assert(all(vecnorm(U_zero(I_z, :), 2, 2) > 0));
assert(wnorm_z <= 1 + tol);
assert(invnorm_z <= sqrt(size(U_zero, 1)) * (1 + tol));
assert(norm(inv(U_zero(I_z, :)), 'fro') <= sqrt(1.5 * size(U_zero, 1)) * (1 + tol));

% Parallel / repeated rows (three-block equality cases, Theorem 4.1)
for blocks = {[1, 1, 1], [1, 2, 3], [2, 5, 11], [1, 20, 20]}
    b = blocks{1};
    n = sum(b);
    U_eq = threeblock2row(b(1), b(2), b(3));
    [I_eq, wnorm_eq, invnorm_eq] = opt2row(U_eq);
    assert(abs(invnorm_eq - sqrt(n)) <= tol * sqrt(n));
    assert(wnorm_eq <= 1 + tol);
    assert(norm(inv(U_eq(I_eq, :)), 'fro') <= sqrt(1.5 * n) * (1 + tol));
end

% Extreme row-norm scaling (weights spanning 1e-10 to ~1)
[U_sc, ~] = qr(randn(20, 2), 0);
w_sc = 10.^linspace(-10, 0, 20).';
w_sc = w_sc / sum(w_sc);
[I_sc, wnorm_sc] = opt2row(U_sc, w_sc);
A_sc = U_sc(I_sc, :) ./ sqrt(w_sc(I_sc));
sv_sc = svd(A_sc);
assert(wnorm_sc <= 1 + 1e-9);
assert(1 / sv_sc(2) <= 1 + 1e-9);
assert(hypot(1 / sv_sc(1), 1 / sv_sc(2)) <= sqrt(1.5) * (1 + 1e-9));

%% 3. Proposition 4.2 simultaneous suboptimality counterexample (odd and even n)
for n = [9, 15, 25, 12, 20, 30]
    if mod(n, 2) == 1
        m_blk = (n - 1) / 2;
        z = [sqrt(1 - 4 / n); sqrt(2 / n); sqrt(2 / n)];
        U_adv = threeblock2row(1, m_blk, m_blk, z);
    else
        n1 = n - 1;
        m_blk = (n1 - 1) / 2;
        z = [sqrt(1 - 4 / n1); sqrt(2 / n1); sqrt(2 / n1)];
        U_adv = [threeblock2row(1, m_blk, m_blk, z); 0, 0];
    end
    [I_opt, ~, v_opt] = opt2row(U_adv);
    [~, ~, v_ex] = exact2row(U_adv);
    [~, v_emv] = exactmaxvol2row(U_adv);
    I_mv = maxvol(U_adv);
    v_mv = inv2norm(U_adv(I_mv, :));
    [~, ~, p_bs] = bsqr(U_adv.', 2);
    v_bs = inv2norm(U_adv(p_bs(1:2), :));
    assert(abs(v_opt - v_ex) <= tol * v_ex);
    assert(v_opt < sqrt(n) && v_emv > sqrt(n) && v_mv > sqrt(n) && v_bs > sqrt(n));
    assert(norm(inv(U_adv(I_opt, :)), 'fro') <= sqrt(1.5 * n) * (1 + tol));
end

%% 4. Explicit simultaneous Frobenius tie-break check (12-by-2 weighted problem)
U_tb = [
    -0.011058807867963, -0.056603904258525;
     0.324943910099116, -0.258043038126030;
     0.123585240028219, -0.068081353752589;
     0.211641517580344,  0.296393770521265;
    -0.025799284592170,  0.070658487010424;
    -0.195079438315596, -0.144977308546840;
     0.018916640301875, -0.025962441492434;
     0.382297942466727,  0.008568621000246;
     0.219402544425734,  0.264709335449852;
    -0.311960947589037,  0.340850599220591;
     0.071570987809128, -0.101134056022059;
     0.155830242792099, -0.273822217000720];
[U_tb, ~] = qr(U_tb, 0);
for trial = 1:30
    w_tb = rand(size(U_tb, 1), 1) + 0.01;
    w_tb = w_tb / sum(w_tb);
    [I_tb, wnorm_tb] = opt2row(U_tb, w_tb);
    A_tb = U_tb(I_tb, :) ./ sqrt(w_tb(I_tb));
    assert(wnorm_tb <= 1 + tol);
    assert(norm(inv(A_tb), 'fro') <= sqrt(1.5) * (1 + tol));
end

%% 5. Smoke tests for bsqr, maxvol, qrcp, and lupp
[U_big, ~] = qr(randn(40, 5), 0);
[~, ~, p_bs] = bsqr(U_big.', 5);
I_bs = p_bs(1:5);
assert(norm(inv(U_big(I_bs, :)), 'fro')^2 <= 5 * (40 - 5 + 1) * (1 + tol));
I_mv = maxvol(U_big, [], 'eps', 0);
assert(max(abs(U_big / U_big(I_mv, :)), [], 'all') <= 1 + 1e-10);

% qrcp and lupp match MATLAB's built-in qr / lu pivots identically
I_qr = qrcp(U_big);
[~, ~, p_qr_ref] = qr(U_big.', 'vector');
assert(isequal(size(I_qr), [1, 5]) && isequal(I_qr, p_qr_ref(1:5)));
I_qr3 = qrcp(U_big, 3);
assert(isequal(size(I_qr3), [1, 3]) && isequal(I_qr3, p_qr_ref(1:3)));

I_lu = lupp(U_big);
[~, ~, p_lu_ref] = lu(U_big, 'vector');
assert(isequal(size(I_lu), [1, 5]) && isequal(I_lu, p_lu_ref(1:5)));
I_lu3 = lupp(U_big, 3);
assert(isequal(size(I_lu3), [1, 3]) && isequal(I_lu3, p_lu_ref(1:3)));

% Complex input check for qrcp and lupp
[U_cplx, ~] = qr(randn(25, 4) + 1i * randn(25, 4), 0);
[~, ~, p_qrc] = qr(U_cplx', 'vector');
assert(isequal(qrcp(U_cplx), p_qrc(1:4)));
[~, ~, p_luc] = lu(U_cplx, 'vector');
assert(isequal(lupp(U_cplx), p_luc(1:4)));

fprintf('test_opt2row: ALL TESTS PASSED.\n');
end
