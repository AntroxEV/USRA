# USRA computational-core migration report

## Scope

All 18 `.m` sources remaining after the earlier `EN8RSA.m` migration now have
Python counterparts under `src/usra/`. MATLAB files were not edited. The
`SolverSettings.m` script is represented by module-level settings in
`solver_settings.py`.

## Translated modules

| MATLAB source | Python module | Custom dependencies |
|---|---|---|
| `acc2PSD.m` | [`acc2psd.py`](src/usra/acc2psd.py) | NumPy |
| `baseline.m` | [`baseline.py`](src/usra/baseline.py) | SciPy cumulative integration; NumPy polynomial fitting |
| `diffsec.m` | [`diffsec.py`](src/usra/diffsec.py) | NumPy |
| `Equivalent.m` | [`equivalent.py`](src/usra/equivalent.py) | SciPy interpolation |
| `FFTcompl.m` | [`fft_compl.py`](src/usra/fft_compl.py) | NumPy FFT |
| `IFFTcompl.m` | [`ifft_compl.py`](src/usra/ifft_compl.py) | NumPy FFT |
| `LinConvPSD.m` | [`lin_conv_psd.py`](src/usra/lin_conv_psd.py) | NumPy |
| `LinConvTH.m` | [`lin_conv_th.py`](src/usra/lin_conv_th.py) | `fft_compl`, `diffsec`, SciPy signal and MAT-file I/O |
| `LinEqConvPSD.m` | [`lin_eq_conv_psd.py`](src/usra/lin_eq_conv_psd.py) | `equivalent`, `peakmean` |
| `LinEqConvTH.m` | [`lin_eq_conv_th.py`](src/usra/lin_eq_conv_th.py) | `equivalent`, `fft_compl`, `diffsec`, SciPy signal and MAT-file I/O |
| `MatrixExponentialIntegrator.m` | [`matrix_exponential_integrator.py`](src/usra/matrix_exponential_integrator.py) | SciPy generalized eigenproblem and matrix exponential |
| `modulatingf.m` | [`modulating_f.py`](src/usra/modulating_f.py) | NumPy |
| `peakmean.m` | [`peakmean.py`](src/usra/peakmean.py) | SciPy integration |
| `PSDstatCP.m` | [`psd_stat_cp.py`](src/usra/psd_stat_cp.py) | NumPy |
| `QSTHgeneration.m` | [`qsth_generation.py`](src/usra/qsth_generation.py) | SciPy interpolation; NumPy RNG |
| `resp_spectr_MEXP.m` | [`resp_spectr_mexp.py`](src/usra/resp_spectr_mexp.py) | `matrix_exponential_integrator` |
| `SolverSettings.m` | [`solver_settings.py`](src/usra/solver_settings.py) | None |
| `SpCompPSD.m` | [`sp_comp_psd.py`](src/usra/sp_comp_psd.py) | NumPy |
| Previously migrated `EN8RSA.m` | [`en8rsa.py`](src/usra/en8rsa.py) | NumPy |

Dependency flow follows the audit's order: scalar/spectral utilities and FFT
helpers precede stochastic and equivalent-curve utilities; the linear
time-history solvers use the FFT and finite-difference helpers; the response
spectrum uses the matrix-exponential integrator.

## MATLAB-specific adaptations

- MATLAB one-based material indices are converted at the `equivalent` boundary;
  MATLAB-style column-major flattening is used where linear indexing matters.
- MATLAB complex unit powers are represented with `1j`. Matrix right-division
  in the integrator is translated as a right-side linear solve.
- `butter`/`filter`, `eig`, `expm`, interpolation, and integration use SciPy.
  NumPy FFT/IFFT operations preserve the source's shifted frequency grids;
  the symmetric IFFT path returns the real component.
- MATLAB `.mat` settings are read with SciPy's `loadmat`. The time-history
  solvers retain the source's current-working-directory lookup for
  `solversettings.mat`.
- `baseline` preserves the source's five-column output for a single input
  record: time, corrected acceleration, velocity, displacement, and trend.
  Thus the solver's MATLAB `y(:,4)` refers to its displacement output, not a
  fourth input channel. One-dimensional Python accelerations are normalized to
  column vectors before filtering and baseline correction.
- `QSTHgeneration` uses NumPy's process RNG without adding a seed; generated
  samples will not match MATLAB's random stream.
- Output vectors are represented as natural one-dimensional NumPy arrays;
  explicit trailing singleton dimensions are retained where the MATLAB
  solver returns three-dimensional arrays.
- The dormant `shake91=1` branches were retained alongside the active
  `shake91=0` calculations.

## Unresolved source issues retained

- `LinEqConvPSD.m` calls `Equivalent` with the wrong argument count/order.
  The translated malformed call is retained. Its outcrop TODO/typo is also
  retained, and the routine remains incomplete and unwired from the apps.
- The time-history solvers require `solversettings.mat` at the current working
  directory, matching MATLAB's relative-path behavior.
- The global, unseeded RNG behavior remains; NumPy and MATLAB streams differ.

## Validation performed

- Imported every module in `src/usra/` successfully.
- `pip check` reported no broken requirements.
- All six focused `EN8RSA` and baseline tests pass.
- No numerical comparison against MATLAB was attempted.

## Functions requiring numerical validation

All computational routines still require numerical validation against
reference MATLAB outputs or known analytical cases:

`en8rsa`, `baseline`, `psd_stat_cp`, `modulating_f`, `diffsec`, `peakmean`,
`sp_comp_psd`, `fft_compl`, `ifft_compl`, `acc2psd`, `qsth_generation`,
`equivalent`, `lin_conv_psd`, `lin_conv_th`,
`matrix_exponential_integrator`, `resp_spectr_mexp`, `lin_eq_conv_th`, and
`lin_eq_conv_psd`.

Prioritize baseline polynomial fitting/integration, FFT parity/frequency axes
and PSD normalization; transfer-matrix complex conventions;
interpolation/extrapolation; and modal integration. The equivalent-linear PSD
solver needs its existing defects addressed before it can be meaningfully
validated.
