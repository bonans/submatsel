# SubMatSel

MATLAB algorithms for selecting well-conditioned submatrices.

[![MATLAB](https://img.shields.io/badge/MATLAB-R2022a%2B-blue.svg)](https://www.mathworks.com/products/matlab.html)
[![License](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE.txt)

## Quick start

Run `setpath` from the repository root to add just [`src/`](src/) to the MATLAB path.
The code requires MATLAB R2022a or later and was tested with R2025a.

```matlab
setpath
[U, ~] = qr(randn(1000, 2), 'econ');
I = opt2row(U);
U_I = U(I, :);
```

For a real $n \times 2$ matrix with orthonormal columns, `opt2row` selects two rows in one pass using $O(n)$ operations and $O(1)$ auxiliary memory.
In exact arithmetic the selected submatrix satisfies $\|U_I^{-1}\|_2 \le \sqrt{n}$ and $\|U_I^{-1}\|_F \le \sqrt{3n/2}$.

## Functions

| Function | Purpose |
| --- | --- |
| [`opt2row(U, w)`](src/opt2row.m) | Select two rows of an orthonormal basis with two columns. The weights are optional. |
| [`bsqr(A, k)`](src/bsqr.m) | Perform $k$ steps of Bischof–Stewart column-pivoted QR. To select rows of $U$, apply it to `U.'`. |
| [`maxvol(A)`](src/maxvol.m) | Select a square submatrix of a tall matrix by local volume-increasing row swaps. |
| [`qrcp(U)`](src/qrcp.m) | Select rows of a tall matrix via column-pivoted QR (QDEIM). |
| [`lupp(U)`](src/lupp.m) | Select rows of a tall matrix via LU with partial pivoting (DEIM). |

## Papers

- [*Selecting $2 \times 2$ submatrices with optimally bounded inverses*](https://arxiv.org/abs/2611.34506), 2026. [Reproduce Figure 1](papers/opt2/).

## License and credits

SubMatSel is distributed under the [MIT License](LICENSE.txt).
`maxvol.m` is adapted from [TT-Toolbox](https://github.com/oseledets/TT-Toolbox) by Ivan Oseledets et al. (2009–2012).
`bsqr.m` is adapted from [BischofStewartQR](https://github.com/asdamle/BischofStewartQR) by Anil Damle (2026).
Both files retain their original MIT license notices.
