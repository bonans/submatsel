# Selecting 2 × 2 submatrices with optimally bounded inverses

[![DOI][doi-badge]][doi-link]
[![arXiv][arxiv-badge]][arxiv-link]
[![MATLAB][code-badge]][code-link]
[![License: MIT][license-badge]](../../LICENSE.txt)

[doi-badge]: https://img.shields.io/badge/DOI-10.48550/arXiv.2611.34506-blue
[doi-link]: https://doi.org/10.48550/arXiv.2611.34506

[arxiv-badge]: https://img.shields.io/badge/arXiv-2611.34506-red
[arxiv-link]: https://arxiv.org/abs/2611.34506

[code-badge]: https://img.shields.io/badge/MATLAB-≥R2022a-blue.svg
[code-link]: https://www.mathworks.com/products/matlab.html

[license-badge]: https://img.shields.io/badge/License-MIT-green.svg

This directory contains the reproducibility scripts and paper-specific helpers for the following paper (using the shared core algorithms in [`../../src/`](../../src/)):

Bonan Sun<br>
*Selecting* $2 \times 2$ *submatrices with optimally bounded inverses*<br>
arXiv preprint, [arXiv:2611.34506](https://arxiv.org/abs/2611.34506), 2026, https://doi.org/10.48550/arXiv.2611.34506

## Requirements

- **MATLAB** version R2022a or later (verified in MATLAB R2025a; no external toolboxes required)

## Quick Start

### Using `opt2row`

Given a matrix $U \in \mathbb{R}^{n \times 2}$ ($n \ge 2$) with orthonormal columns ($U^\top U = I_2$), `opt2row` selects a two-element row index set $I = \lbrace i, j \rbrace$ ($i < j$) in a single streaming pass ($\mathcal{O}(n)$ operations, $\mathcal{O}(1)$ auxiliary memory):

```matlab
addpath('../../src');   % or run setpath from the repository root

[U, ~] = qr(randn(1000, 2), 'econ');
[I, wnorm, invnorm] = opt2row(U);          % ||U(I,:)^(-1)||_2 <= sqrt(n), ||U(I,:)^(-1)||_F <= sqrt(3*n/2)

% General positive row weights w in (0, 1)^n with sum(w) <= 1 (A = diag(w.^(-1/2)) * U):
w = rand(1000, 1); w = w / sum(w);
[I_w, wnorm_w] = opt2row(U, w);            % ||A(I_w,:)^(-1)||_2 <= 1, ||A(I_w,:)^(-1)||_F <= sqrt(3/2)
```

### Reproducing the Paper Results

From `papers/opt2/`, run `reproduce_all` in MATLAB (~5 minutes on a modern machine):

```matlab
>> reproduce_all                      % Compute experiments and save figure
>> reproduce_all('mode', 'compute')   % Headless compute only (writes data/opt2_experiments.mat)
>> reproduce_all('mode', 'plot')      % Plot figures/opt2_experiments.pdf from saved data
```

From the command line inside `papers/opt2/` (headless batch mode):

```bash
matlab -batch "reproduce_all"
```

## Execution Modes

| Mode | Compute & save `.mat` | Plot & save `.pdf` |
|------|-----------------------|--------------------|
| `'compute&plot'` (default) | Yes | Yes |
| `'compute'` | Yes | No |
| `'plot'` | No (falls back if missing) | Yes |

## Output

| File | Description |
|------|-------------|
| [`data/opt2_experiments.mat`](data/opt2_experiments.mat) | Saved numerical results for both experiments in Section 5 |
| [`figures/opt2_experiments.pdf`](figures/opt2_experiments.pdf) | Fig. 1 (left & right): Perturbed 3-block matrices ($8 \le n \le 1024$) and Proposition 4.2 noise transition ($n = 512$) |

**Note on figures:** Figure 1 in the paper is rendered with TikZ/pgfplots directly from the values stored in `data/opt2_experiments.mat`. Running `figures_opt2.m` (or `reproduce_all`) generates the equivalent MATLAB vector figure `figures/opt2_experiments.pdf` from the same data.

## Code Structure

```
papers/opt2/
├── reproduce_all.m              # Main driver to run experiments and generate figures
├── run_opt2.m                   # Runs both experiments and saves data/opt2_experiments.mat
├── figures_opt2.m               # Plots figures/opt2_experiments.pdf from saved data
├── inv2norm.m                   # Proposition 3.2: closed-form ||B^(-1)||_2 for 2x2 matrices
├── threeblock2row.m             # Section 4: three-block orthonormal matrix generator
├── exactmaxvol2row.m            # Exhaustive global maximum-volume 2x2 row selection
├── exact2row.m                  # Exhaustive minimum ||U_I^(-1) diag(sqrt(w_I))||_2 search
├── data/                        # Saved numerical records
│   └── opt2_experiments.mat     # Precomputed R2025a results for Section 5
└── figures/                     # Output figures
    └── opt2_experiments.pdf     # MATLAB reproduction of Figure 1
```

Shared core algorithms in [`../../src/`](../../src/):
- [`opt2row.m`](../../src/opt2row.m): Algorithm 2, single-pass $\mathcal{O}(n)$ streaming $2 \times 2$ row selection.
- [`maxvol.m`](../../src/maxvol.m): Local maximum-volume swapping (adapted from TT-Toolbox).
- [`bsqr.m`](../../src/bsqr.m): Bischof–Stewart pivoted QR (adapted from Damle 2026).
- [`qrcp.m`](../../src/qrcp.m): Row selection via MATLAB's built-in column-pivoted QR (QDEIM).
- [`lupp.m`](../../src/lupp.m): Row selection via MATLAB's built-in LU with partial pivoting (DEIM).

## Third-Party Attributions

- [`../../src/maxvol.m`](../../src/maxvol.m) is adapted from [`oseledets/TT-Toolbox`](https://github.com/oseledets/TT-Toolbox) (MIT License, Copyright (c) 2009–2012 Ivan Oseledets et al.).
- [`../../src/bsqr.m`](../../src/bsqr.m) is adapted in MATLAB from [`asdamle/BischofStewartQR`](https://github.com/asdamle/BischofStewartQR) (MIT License, Copyright (c) 2026 Anil Damle).

## License

MIT License — see [LICENSE.txt](../../LICENSE.txt).

## Citation

If you use this code, please cite:

```bibtex
@misc{Sun2026opt2,
  author       = {Sun, Bonan},
  title        = {Selecting {$2 \times 2$} submatrices with optimally bounded inverses},
  howpublished = {arXiv preprint arXiv:2611.34506},
  year         = {2026},
  doi          = {10.48550/arXiv.2611.34506},
  url          = {https://doi.org/10.48550/arXiv.2611.34506}
}
```
