# USRA Technical Audit for MATLAB-to-Python Migration

**Audit date:** 2026-12-22  
**Repository:** AntroxEV/USRA  
**Scope:** Every repository `.m` file and `.mlapp` package; read-only inspection only  
**Result:** The original audit examined 17 MATLAB `.m` files and 9 App Designer
`.mlapp` files. The repository now contains 19 `.m` files after adding
`baseline.m`.

**Follow-up update:** 2026-12-25. `baseline.m` was subsequently added and
translated to `src/usra/baseline.py`. Its output explains the time-history
solvers' fourth-column access for a single input accelerogram.

## 1. Executive summary

USRA is a procedural MATLAB implementation combining:

- one-dimensional linear site-response analysis;
- one-dimensional equivalent-linear site-response analysis;
- deterministic and Monte Carlo time-history analysis;
- PSD-based analysis;
- generated stationary/quasi-stationary time histories;
- response-spectrum generation and peak-response statistics;
- App Designer GUIs for soil profiles, cyclic curves, PSD input, signal processing, solver settings and time-history import.

The computational core is mostly separable from the GUI. However, some app callbacks contain orchestration and numerical post-processing, and several computational paths are incomplete or currently unusable:

1. `baseline.m` now implements polynomial baseline correction and its output columns account for `y(:,4)` in both time-history solvers: for one input accelerogram, column 4 is integrated displacement.
2. `LinEqConvPSD.m` contains two related defects: it calls `Equivalent` with the wrong argument count/order, and its outcrop branch explicitly says “TO DO - ERROR”.
3. `LinEqConvPSD.m` is not called by `mainSRA.mlapp`; the main app calls `LinConvPSD` for the PSD/RVT linear path and `LinEqConvTH` for equivalent-linear time-history paths.
4. No fuzzy computational implementation was found. `Fuzzy+RVT` is only a UI branch stub.
5. No seed or deterministic random-state management is present in `QSTHgeneration.m`; stochastic realization output depends on MATLAB's process RNG state.
6. No proprietary or third-party MATLAB package algorithm was identified in the source. The main external toolbox dependencies are Signal Processing, Statistics and Parallel Computing.

### Confidence legend

- **Verified:** direct source, MAT-file, or MATLAB runtime evidence.
- **Assumption:** inferred from context or the likely purpose of a file, but not directly proved.

## 2. Inventory of MATLAB computational functions

| File | Function | Purpose | Inputs | Outputs | Direct dependencies | Role |
|---|---|---|---|---|---|---|
| [acc2PSD.m](C:\Users\at924\OneDrive - University of Exeter\Research\USRA\USRA\acc2PSD.m:1) | `acc2PSD` | Average periodogram PSD over realizations | Realization matrix: first column time, remaining columns accelerations | `PSD`, `freq` in Hz | `fft`, `mean`, `zeros` | Convert time realizations to acceleration PSD |
| [baseline.m](C:\Users\at924\OneDrive - University of Exeter\Research\USRA\USRA\baseline.m:1) | `baseline` | Polynomial baseline correction and time integration | Acceleration, time step, polynomial degree | Time, corrected acceleration, velocity, displacement, trend columns | `polyfit`, `polyval`, `cumtrapz` | Correct acceleration baseline and derive velocity/displacement |
| [diffsec.m](C:\Users\at924\OneDrive - University of Exeter\Research\USRA\USRA\diffsec.m:1) | `diffsec` | Second-order finite-difference derivative | Function samples `funz`, spacing `dh` | `der` | None | Convert frequency-domain displacement/velocity history to acceleration |
| [EN8RSA.m](C:\Users\at924\OneDrive - University of Exeter\Research\USRA\USRA\EN8RSA.m:1) | `EN8RSA` | Eurocode 8-compatible elastic response spectrum | PGA `ag`, soil class `A-E`, optional period vector | `RSA`, `T` | None | Generate a target/design response spectrum |
| [Equivalent.m](C:\Users\at924\OneDrive - University of Exeter\Research\USRA\USRA\Equivalent.m:1) | `Equivalent` | Interpolate equivalent shear modulus ratio and damping | Cyclic-curve struct `NLcurve`, effective shear strain `gammaeff`, material index `mat` | `rappGi`, `csii` | `interp1` | Map strain to equivalent-linear soil properties |
| [FFTcompl.m](C:\Users\at924\OneDrive - University of Exeter\Research\USRA\USRA\FFTcompl.m:1) | `FFTcompl` | FFT with fftshifted symmetric frequency axis | Acceleration, time vector, optional FFT length | `fomega`, angular-frequency vector `omega` | `fft`, `fftshift`, `nextpow2`, `linspace` | Time-history frequency-domain transform |
| [IFFTcompl.m](C:\Users\at924\OneDrive - University of Exeter\Research\USRA\USRA\IFFTcompl.m:1) | `IFFTcompl` | Symmetric-spectrum inverse FFT | fftshifted complex spectrum `U` | Real/symmetric `Ut` | `ifft`, `ifftshift` | Inverse transform utility |
| [LinConvPSD.m](C:\Users\at924\OneDrive - University of Exeter\Research\USRA\USRA\LinConvPSD.m:1) | `LinConvPSD` | Linear 1-D transfer-function site response with PSD input | Layer thicknesses, input location, `G`, density `ro`, damping `csi`, bedrock PSD and angular frequencies | Soil transfer function `Hsoil`, depth PSD, depth vector `z` | No repository `.m` dependency; MATLAB base operations | PSD/RVT linear site-response solver |
| [LinConvTH.m](C:\Users\at924\OneDrive - University of Exeter\Research\USRA\USRA\LinConvTH.m:1) | `LinConvTH` | Linear 1-D time-history site response | Layers, input location, `G`, density, damping, acceleration, time | Surface/depth histories `Afft`, time `t2`, transfer function `H`, frequency `omega`, depths `z` | `load`, `butter`, `filter`, `baseline`, `FFTcompl`, `ifft`, `ifftshift`, `diffsec` | Deterministic/MCS linear time-history solver |
| [LinEqConvPSD.m](C:\Users\at924\OneDrive - University of Exeter\Research\USRA\USRA\LinEqConvPSD.m:1) | `LinEqConvPSD` | Intended equivalent-linear 1-D PSD response | Sublayer thicknesses, sublayer size, initial `G`, density, damping, material indices, bedrock PSD and angular frequencies | `Hsoil`, depth PSD | `peakmean`, `Equivalent` (call currently invalid) | PSD equivalent-linear solver; implementation incomplete |
| [LinEqConvTH.m](C:\Users\at924\OneDrive - University of Exeter\Research\USRA\USRA\LinEqConvTH.m:1) | `LinEqConvTH` | Equivalent-linear 1-D time-history site response | Layers, input location, `G`, density, damping, cyclic curves `ndata`, material indices, acceleration, time | Depth histories `Afft`, time, transfer function `H`, frequency `omega`, depths `z` | `load`, `butter`, `filter`, `baseline`, `FFTcompl`, `ifft`, `ifftshift`, `diffsec`, `Equivalent` | Main equivalent-linear MCS/deterministic solver |
| [MatrixExponentialIntegrator.m](C:\Users\at924\OneDrive - University of Exeter\Research\USRA\USRA\MatrixExponentialIntegrator.m:1) | `MatrixExponentialIntegrator` | State-space step-by-step SDOF/MDOF integration using matrix exponentials | Stiffness `K`, mass `M`, damping `C`, force history `f`, time step `dt` | State-space displacement output `Y` | `eig`, `expm`, matrix multiplication | Integrate acceleration or force time histories |
| [modulatingf.m](C:\Users\at924\OneDrive - University of Exeter\Research\USRA\USRA\modulatingf.m:1) | `modulatingf` | Cacciola-Deodatis quasi-stationary modulation | Time vector `t`, stationary window/duration `Ts` | Modulation vector `fi` | None | Modulate generated stochastic records |
| [peakmean.m](C:\Users\at924\OneDrive - University of Exeter\Research\USRA\USRA\peakmean.m:1) | `peakmean` | Vanmarcke-style peak factor estimate | PSD, angular-frequency vector, exceedance probability `p`, observation time `Ts` | Peak factor `pm`, expected peak count `npeak`, zeroth moment `lb0` | `trapz` | Peak acceleration estimate from PSD |
| [PSDstatCP.m](C:\Users\at924\OneDrive - University of Exeter\Research\USRA\USRA\PSDstatCP.m:1) | `PSDstatCP` | Clough-Penzien stationary PSD | Frequency vector, soil preset or custom parameters, intensity `Sw`, optional `wg,zg,wf,zf` | `PSD`, ground/filter frequencies and damping ratios | None | Create artificial stationary earthquake PSD |
| [QSTHgeneration.m](C:\Users\at924\OneDrive - University of Exeter\Research\USRA\USRA\QSTHgeneration.m:1) | `QSTHgeneration` | Shinozuka frequency-domain stochastic time-history generation | Sample count `nU`, time vector `t`, positive-frequency grid `ww`, PSD `G0`, modulation `phi` | `[time realization matrix, omegatot]` | `rand`, `interp1` | Generate stationary/quasi-stationary accelerograms |
| [resp_spectr_MEXP.m](C:\Users\at924\OneDrive - University of Exeter\Research\USRA\USRA\resp_spectr_MEXP.m:1) | `resp_spectr_MEXP` | Response spectrum by matrix-exponential integration | Acceleration, `dt`, optional period count and damping | Spectral acceleration `Sa`, period `T` | `MatrixExponentialIntegrator` | Generate acceleration response spectrum |
| [SpCompPSD.m](C:\Users\at924\OneDrive - University of Exeter\Research\USRA\USRA\SpCompPSD.m:1) | `SpCompPSD` | Match generated PSD to an elastic response spectrum | Target RSA, angular-frequency vector, observation time | Compatible PSD `G`, peak counts `npeak` | No repository dependency | Produce a spectrum-compatible PSD |
| [SolverSettings.m](C:\Users\at924\OneDrive - University of Exeter\Research\USRA\USRA\SolverSettings.m:1) | `SolverSettings` | Legacy/default settings script | None | Assigns variables in script context | None | Stored defaults only; not a function |

## 3. Dependency map

### 3.1 Main computational graph

```text
App Designer layer
  SoilProfile.mlapp
    -> mainSRA.UpdateProfile
  NLcurves.mlapp
    -> Equivalent curve data -> mainSRA.UpdateSoil
  THimport.mlapp
    -> FFTcompl
    -> mainSRA.UpdateTH
  GenTH.mlapp
    -> EN8RSA
    -> SpCompPSD
    -> modulatingf
    -> QSTHgeneration
    -> mainSRA.UpdateTH / UpdatePSD
  PSDinp.mlapp
    -> PSDstatCP
    -> EN8RSA
    -> SpCompPSD
    -> mainSRA.UpdatePSD
  RVTgen.mlapp
    -> modulatingf
    -> QSTHgeneration
    -> mainSRA.UpdateRVT
  SolverSet.mlapp -> mainSRA.UpdateSolver
  SignalProc.mlapp -> mainSRA.UpdateSignal

mainSRA.mlapp
  deterministic:
    LinConvTH
    LinEqConvTH
  MCS:
    LinConvTH / LinEqConvTH over multiple realizations
  RVT/PSD:
    LinConvPSD
  post-processing:
    acc2PSD
    peakmean
    resp_spectr_MEXP
    EN8RSA

LinConvTH
  solversettings.mat
  butter -> filter -> baseline
  FFTcompl
  ifft / ifftshift
  diffsec

LinEqConvTH
  solversettings.mat
  butter -> filter -> baseline
  FFTcompl
  transfer/strain model
  Equivalent
  ifft / ifftshift
  diffsec

LinEqConvPSD [not reached from mainSRA]
  peakmean
  Equivalent [invalid signature/order]

QSTHgeneration
  rand
  interp1

resp_spectr_MEXP
  MatrixExponentialIntegrator
    eig
    expm
```

### 3.2 Program-state and file dependencies

| Dependency | Files or apps | Verified use |
|---|---|---|
| `solversettings.mat` | `LinConvTH.m`, `LinEqConvTH.m`, `mainSRA.mlapp`, `SolverSet.mlapp` | `LinConvTH/LinEqConvTH` load `sdata`; app startup loads project settings and app save writes `sdata` and `ndata` |
| `PSDfirmsoil.mat` | `mainSRA.mlapp` startup | Loads `.AA` as default 5001x2 PSD |
| `Earthquake.txt` | Repository benchmark only | 2-column text time/acceleration table; no source call found |
| `THSpectrumC.mat` | Repository benchmark only | 3001x31 numeric matrix; no source call found |
| `test.mat` | Repository test asset only | Contains a solver-settings-like struct `a`; no source call found |
| `SoilProfile.sra` | `SoilProfile.mlapp`, `mainSRA.mlapp` reset logic | Plain text soil-profile persistence |
| `Bedrock.sra` | `SoilProfile.mlapp` | Plain text bedrock persistence |
| App Designer GUI properties | All `.mlapp` files | Form state is passed to child apps through public update methods |
| MATLAB current directory | All loaders/exporters | Relative paths for `.mat`, `.sra` and text files |
| No persistent/global variables | `.m` and app source | No `global` or `persistent` declarations found |

## 4. App Designer separation assessment

### 4.1 `mainSRA.mlapp`

`mainSRA.mlapp` is the computational orchestration layer. It is not purely presentation code.

Verified calls and callbacks include:

- `RunButtonPushed` dispatches deterministic, MCS and RVT branches.
- `LEQCOVSER`/`LEQCOVPAR` call `LinEqConvTH`.
- `LCOVSER`/`LCOVPAR` call `LinConvTH`.
- `LPSDSER` calls `LinConvPSD`.
- `ShowButtonPushed` calls `FFTcompl` and `acc2PSD`.
- response-spectrum callbacks call `resp_spectr_MEXP`.
- EC8 response-spectrum callbacks call `EN8RSA`.
- peak-statistics callbacks call `peakmean` and `acc2PSD`.
- MCS output processing calls `ecdf`, `histogram` and `stairs`.
- deterministic/MCS loops use MATLAB `parfor`, `parallel.pool.DataQueue`, `waitbar` and `uiprogressdlg`.

It stores soil, cyclic, input, PSD and solver state in app properties such as `Vs`, `vz`, `G`, `Ro`, `Csi`, `Mat`, `NLcurve`, `THarray`, `PSDarray`, `SRAoutput`, `solverdata`, `Mworkers`, `flagTH`, `flagLin`, `flagWave` and `nacc`.

These properties are GUI state, but they map cleanly to explicit CLI/API arguments or configuration objects in a procedural Python implementation.

### 4.2 Secondary apps

| App | Computational calls or embedded logic | Data exchanged with engine |
|---|---|---|
| `SoilProfile.mlapp` | Profile plot; `cumsum`; table/import/export logic | Thickness, Vs, density, damping and material arrays via `UpdateProfile` |
| `NLcurves.mlapp` | Imports cyclic-property tables and builds Xg/Yg/Xcsi/Ycsi curves | Cyclic-curve struct via `UpdateSoil` |
| `THimport.mlapp` | `FFTcompl`, frequency-axis scaling, dominant-frequency calculation | Time-history matrix/struct via `UpdateTH` |
| `PSDinp.mlapp` | `PSDstatCP`, `EN8RSA`, `SpCompPSD`; PSD plot | `[frequency, PSD]` array via `UpdatePSD` |
| `GenTH.mlapp` | `EN8RSA`, `SpCompPSD`, `modulatingf`, `QSTHgeneration`, interpolation | Time histories and PSD via `UpdateTH`/`UpdatePSD` |
| `RVTgen.mlapp` | `modulatingf`, `QSTHgeneration` | Generated TH matrix via `UpdateRVT` |
| `SolverSet.mlapp` | Solver parameter construction | `R`, `R2`, loops, tolerance and worker count via `UpdateSolver` |
| `SignalProc.mlapp` | Stores zero-padding/polynomial settings | `polin` and `npoints` via `UpdateSignal` |

`SignalProc.mlapp` UI does not execute the baseline/FFT code itself; it only forwards settings to the main app. `mainSRA` then passes a fixed subset of those settings into the `.m` solvers.

### 4.3 Computational functionality exclusive to app callbacks

Verified app-only logic includes:

- ECDF post-processing and peak-acceleration distributions in `mainSRA.mlapp`.
- plotting and selection of depths from the output transfer-function/acceleration arrays.
- app-side target RSA selection and soil-class mapping.
- spectrum-compatible PSD orchestration in `PSDinp.mlapp` and `GenTH.mlapp`.
- app-side generated time-history export logic.
- data/import/export table formatting.
- parallel-loop orchestration and progress reporting.
- RVT dialog construction and modulated time-history generation in `RVTgen.mlapp`.

The random-generation and signal-processing algorithms remain in `.m` functions, but app callbacks choose the modulation mode and seed state only indirectly.

## 5. Principal workflows

### 5.1 Deterministic linear time history

**Status: implemented; numerical validation remains pending.**

1. App imports or generates a time history.
2. `LinConvTH` loads `solversettings.mat`.
3. It optionally appends a logarithmic coda.
4. It applies a low-pass Butterworth filter and `baseline`.
5. `baseline` returns `[time, corrected acceleration, velocity, displacement, trend]`; it transforms column 4 (displacement for one input accelerogram) with `FFTcompl`.
6. It constructs complex stiffness/wavenumbers and transfer functions.
7. It reconstructs the symmetric spectrum and inverse FFTs it.
8. `diffsec` turns the inverse FFT output into acceleration.

### 5.2 Deterministic equivalent-linear time history

**Status: implemented; numerical validation remains pending.**

The solver iterates:

1. update complex shear moduli;
2. calculate layer wavenumbers;
3. construct transfer and shear-strain fields;
4. inverse-FFT strain histories;
5. find maximum strain;
6. interpolate cyclic curves through `Equivalent`;
7. update `G` and damping;
8. test convergence.

This is called by `mainSRA.mlapp` for deterministic and MCS equivalent-linear modes.

### 5.3 Monte Carlo time-history analysis

**Status: implemented in orchestration, subject to solver availability.**

The app runs either `LinConvTH` or `LinEqConvTH` over multiple realizations, serially or through `parfor`. Post-processing calculates depth-specific acceleration PSD, peak acceleration statistics, ECDF and histograms.

No soil-property sampling or soil-parameter randomization was found. The present MCS branch randomizes or imports seismic realizations rather than sampling soil variables.

### 5.4 PSD/RVT linear analysis

**Status: linear path implemented; analytical equivalent-linear PSD path incomplete.**

`LinConvPSD` computes linear depth response using complex transfer matrices and bedrock PSD.

The app calls this solver from `LPSDSER` in RVT mode. Thus the existing RVT workflow appears to use PSD-to-time-history/supporting site-response paths, not an independently identified closed-form random-vibration-theory equation.

### 5.5 Equivalent-linear PSD analysis

**Status: incomplete.**

`LinEqConvPSD.m` contains an equivalent-linear iteration over sublayers, but:

- `LinEqConvPSD` is not called by any `.mlapp`;
- it calls `Equivalent(gammaeff, mat)` whereas `Equivalent` requires `(NLcurve, gammaeff, mat)`;
- the outcrop branch contains `diplay('TO DO - ERROR...')`;
- no external call site was found.

### 5.6 Artificial stochastic time histories

**Status: implemented for stationary/quasi-stationary records.**

`PSDstatCP` generates a Clough-Penzien-style PSD; `EN8RSA` creates a target spectrum; `SpCompPSD` converts RSA to a compatible PSD; `QSTHgeneration` generates records; `modulatingf` applies quasi-stationary modulation.

The implementation does not explicitly set a seed or preserve a seeded RNG stream. That is a reproducibility gap.

### 5.7 Response spectra

**Status: implemented.**

`resp_spectr_MEXP` loops periods and uses `MatrixExponentialIntegrator` for an SDOF state-space solution. `EN8RSA` supplies code-form target spectra.

### 5.8 Fuzzy analysis

**Status: not implemented.**

`mainSRA.mlapp` contains UI text and a `Fuzzy+RVT` case, but the source's branch falls to `otherwise` and no fuzzy membership, possibility or interval operators were found in repository source.

## 6. MATLAB-specific dependency audit

### 6.1 Proprietary implementation versus proprietary algorithm

No proprietary third-party package or proprietary MATLAB internal method was identified as a dependency.

| Distinction | Finding |
|---|---|
| Proprietary implementation | MATLAB's closed-source numerical internals are used through `fft`, `eig`, `expm`, `interp1`, and `trapz`, but open-source implementations are available |
| Proprietary algorithm | No evidence was found that the USRA domain algorithms are MATLAB-proprietary |
| Published/domain method | EN 1998 response spectrum, Clough-Penzien PSD, Shinozuka generation, Cacciola-Deodatis modulation and Cacciola-Colajanni-Muscolino PSD compatibility are scientific algorithms |
| Licensing uncertainty | Implementation rights and the precise scientific-method publications are separate concerns; no source code/license for a third-party implementation was found |

### 6.2 MATLAB function and package table

| MATLAB function | Source/toolbox | Python alternative | Migration difficulty | Numerical equivalence | Class |
|---|---|---|---|---|---|
| `fft` | Base MATLAB data functions | NumPy `fft.fft`, SciPy `fft.fft` | Low | Direct FFT; matching length and axes is required | A |
| `ifft` | Base MATLAB data functions | NumPy `fft.ifft`, SciPy `fft.ifft` | Medium | NumPy/SciPy need explicit conjugate/Hermitian reconstruction; MATLAB `'symmetric'` also scales/real-fixes IFFT | B |
| `fftshift` / `ifftshift` | Base MATLAB | `numpy.fft.fftshift` / `ifftshift` | Low | Direct, with length-dependent odd/even behavior | A |
| `nextpow2` | Base MATLAB | `1 << (n - 1).bit_length()` or custom integer ceiling | Low | Direct for positive integer N | A |
| `interp1(...,'linear','extrap')` | Base MATLAB polynomial/interpolation support | `scipy.interpolate.interp1d` or `numpy.interp` plus manual extrapolation | Medium | MATLAB NaN and extrapolation behavior require testing; SciPy linear interpolation is equivalent for finite sorted 1-D data | B |
| `interp1(...,'nearest','extrap')` | Base MATLAB | `scipy.interpolate.interp1d(..., kind='nearest', fill_value='extrapolate')` | Medium | Tie behavior and floating-grid differences should be tested | B |
| `trapz` | Base MATLAB | `numpy.trapz` or `numpy.trapezoid` | Low | Direct for 1-D equally or irregularly spaced integration | A |
| `eig(K,M)` | Base MATLAB matrix functions | `scipy.linalg.eig(K,M)` | Medium | Eigenvalue set is usually equivalent; phase, ordering and generalized-eigenvector normalization differ | B |
| `expm` | Base MATLAB matrix functions | `scipy.linalg.expm` | Medium | Both use matrix-exponential algorithms but library rounding and result scale may differ | B |
| `butter` | Signal Processing Toolbox, not found in the audited runtime | `scipy.signal.butter` | Medium | Filter coefficient formulas are equivalent; coefficient normalization and floating precision may differ | B |
| `filter` | Base MATLAB data functions | `scipy.signal.lfilter` | Medium | Same IIR difference equation concept; initial-condition and edge-convention behavior need exact fixtures | B |
| `baseline` | Project function in `baseline.m` | `src/usra/baseline.py` using polynomial fitting and cumulative trapezoidal integration | Medium | Polynomial fitting and integration conventions need comparison | B |
| `rand` | Base MATLAB random functions | `numpy.random.Generator` or legacy MT-compatible streams | High | MATLAB RNG algorithm/output will not match NumPy default; seed and stream differ | B |
| `ecdf` | Statistics and Machine Learning Toolbox, not found in audited runtime | `scipy.stats.ecdf` or manual empirical CDF | Low-Medium | Equivalent conceptually; sample tie ordering and output shape need tests | B |
| `histogram` | Base MATLAB graphics | Matplotlib `hist` or NumPy histogram; C# charting separately | Low | Bin edges, density normalization and rounding must be explicit | B |
| `stairs` | Base MATLAB graphics | Matplotlib step plots | Low | Presentation-only; no numerical algorithm dependency | A |
| `parfor` | Parallel Computing Toolbox | `concurrent.futures`, ProcessPool, joblib or similar | Medium | Results should be independent; ordering and worker failure semantics differ | B |
| `parallel.pool.DataQueue` / `afterEach` | Parallel Computing Toolbox | Queue/callback mechanism in Python CLI or no GUI callback | Medium | UI reporting is presentation/coordination, not scientific computation | C |
| `load` / `save` | Base MATLAB I/O | `scipy.io.loadmat/savemat`, h5py for HDF5 `.mat` | Medium | MAT versions, structs and HDF5 nested objects require explicit conversion | B |
| `readtable` / `writetable` | Base MATLAB tabular I/O | pandas/NumPy CSV readers, openpyxl or text readers | Low-Medium | Type inference, headers and missing values differ | B |
| `uigetfile` / `uiputfile` | MATLAB desktop UI/App Designer | C# file dialogs or Python CLI paths | Low for CLI migration | GUI-only; no numerical equivalent | C |
| `uifigure`, `uiaxes`, `uibutton`, `uiprogressdlg`, App Designer callbacks | MATLAB App Designer | C# WPF/WinForms/Avalonia or another future GUI framework | High effort, no numerical dependency | GUI state and layout can be reimplemented; callback logic must be separated | C |
| `table`/MATLAB table data | Base MATLAB | pandas DataFrame or NumPy structured arrays | Medium | Column semantics and type conversion must be explicit | B |
| `linspace`, `logspace`, `cumsum`, `diff`, `find`, `min`, `max` | Base MATLAB | NumPy equivalents | Low | Direct mathematical equivalents; MATLAB empty/axis semantics differ | A |
| matrix indexing and transposes | MATLAB language | NumPy 0-based indexing and explicit 1/2-D arrays | Medium | Not a function but a major numerical risk: `A(i,:)`, `A(:,i)`, `A.'`, `'` and trailing dimensions differ | B |
| complex conjugate transpose `'` | MATLAB/NumPy distinction | NumPy `.conj().T`; MATLAB `.'` is only transpose | Medium | Preserve explicit MATLAB/A or conjugate semantics | B |

### 6.3 Repository custom functions that require porting

These are project code, not external MATLAB dependencies:

| Function | Python implementation requirement | Risk |
|---|---|---|
| `LinConvPSD` | 1-D complex transfer matrix and PSD multiplication | Medium; array orientation and complex boundary convention are critical |
| `LinConvTH` | Filter, baseline correction, FFT, transfer matrix, IFFT and finite differences | High; input layout and FFT reconstruction need checks |
| `LinEqConvTH` | Iterative equivalent-linear state update | High; convergence and strain scale checks |
| `LinEqConvPSD` | Iterative PSD equivalent-linear solver | High; invalid function call and outcrop TODO |
| `acc2PSD` | Periodogram/PSD averaging | Medium; normalization, Nyquist handling and realization layout |
| `QSTHgeneration` | PSD interpolation and stochastic phase synthesis | Medium; RNG and symmetric frequency-grid handling |
| `peakmean` | Spectral moments and Vanmarcke peak factor | Low-Medium |
| `SpCompPSD` | Spectrum-compatible PSD iterative recurrence | Medium; fixed xi and recurrence order |
| `EN8RSA` | Eurocode 8 piecewise spectral shape | Low |
| `PSDstatCP` | Clough-Penzien formula | Low |
| `diffsec` | Two-sided finite difference | Low |
| `MatrixExponentialIntegrator` | Generalized eigenproblem and state-space integration | Medium |

## 7. MATLAB numerical and language risks

### 7.1 FFT and PSD normalization

- `FFTcompl.m` uses zero-based/fftshifted frequency axis and multiplies angular frequency by `2*pi`.
- `acc2PSD.m` applies MATLAB `fft`, keeps the positive-frequency half, doubles interior bins and divides by `Fs*N`, then divides by `2*pi` to convert Fourier/Hz scaling to PSD in angular-frequency units.
- `IFFTcompl.m` uses `ifft(ifftshift(U),'symmetric')`, but NumPy has no symmetric option. The Python implementation must explicitly establish Hermitian symmetry and real-output policy.
- The odd/even NFFT branches in `FFTcompl.m` create slightly different frequency vectors and must be preserved.

### 7.2 Matrix and array indexing

- MATLAB uses 1-based indexing; NumPy will use 0-based indexing.
- MATLAB `A(:,j)` becomes `A[:, j]`; MATLAB `A(i,:)` becomes `A[i, :]`.
- MATLAB trailing singleton dimensions and column/row directions are implicit; explicit shape checks are essential.
- `baseline.m` returns the acceleration-derived time, corrected acceleration, velocity, displacement, and polynomial trend columns. For a single input accelerogram, `y(:,4)` is displacement as consumed by the solver.
- `LinEqConvPSD.m` has additional ambiguity between column and row PSD and frequency vectors.
- MATLAB `'` conjugate-transposes; `.'` only transposes. Python must distinguish `.conj().T` and `.T`.

### 7.3 Generalized eigenproblem

`MatrixExponentialIntegrator` uses `eig(K,M)`, normalizes eigenvectors by modal mass and assumes a real SDOF/MDOF state. SciPy's generalized eigenvectors can differ in eigenvector phase and sign. Eigenvalue sorting and modal normalization must be made explicit.

### 7.4 Matrix exponential integration

The state-space matrix uses:

```text
D_M = [0 I; -OM^2 -CC]
teta = expm(D_M*dt)
```

SciPy `expm` is a direct replacement, but the exact matrix right-divisions and state-vector dimensions must be retained. For a scalar SDOF, this is comparatively easy to validate.

### 7.5 Interpolation

`Equivalent.m` interpolates the two cyclic curves in `log10(strain)` against modulus/damping. `QSTHgeneration.m` interpolates PSD in linear frequency. Python interpolation must preserve:

- log-space abscissae;
- extrapolation in `Equivalent`;
- NaN handling;
- outside-grid zero filling in `QSTHgeneration`;
- sorted-frequency assumptions.

### 7.6 Random-number generation

MATLAB `rand` and NumPy RNG use different algorithms and sequences. `QSTHgeneration.m` has no seed. For benchmark stability, the Python CLI must support explicit seeds and persist them in run/configuration metadata.

### 7.7 Integration and filtering

- `peakmean.m` uses `trapz(wc, PSD)` and moment-weighted variants.
- `LinConvTH/LinEqConvTH` use Butterworth low-pass filtering and `baseline`.
- The Butterworth implementation is not present; `butter/filter` call to two missing dependencies may prevent current MATLAB execution.
- Baseline correction is a project algorithm; polynomial fitting and numerical integration still need validation against MATLAB.

### 7.8 Solver convergence and tolerances

Equivalent-linear loops compare damping and modulus in percent and stop on `tolmax`; convergence can be sensitive to:

- complex square roots;
- damping definition;
- strain scaling (`*R`, `*R2`);
- division by zero;
- iteration order;
- complex/real finite precision.

No convergence fixture is present in the repository.

### 7.9 Floating-point and sign conventions

The code uses `(-1)^0.5` to construct `j`; this should translate explicitly to `1j`. Complex wavenumber and transfer-matrix formulas depend on branch choices and sign. MATLAB/SciPy complex square roots differ only in pathological cases, but fixtures are important around negative and zero arguments.

## 8. Incomplete and planned functionality

| Finding | Evidence | Status |
|---|---|---|
| Baseline correction | `baseline.m`; called by both time-history solvers | Implemented; numerical validation pending |
| `y(:,4)` interpretation | `baseline.m` output columns; for one input record, column 4 is integrated displacement | Explained by baseline output layout |
| Invalid `LinEqConvPSD` call | `LinEqConvPSD.m:135-138` vs `Equivalent.m:1,10-11` | Broken |
| Outcrop `LinEqConvPSD` TODO | `LinEqConvPSD.m:104-107` | Incomplete |
| `LinEqConvPSD` not orchestrated | No call in `.mlapp` | Dormant/unwired |
| Fuzzy analysis UI only | `mainSRA.mlapp` contains `Fuzzy+RVT`, then `otherwise`; no fuzzy operators found | Planned/stub |
| No RNG seeding | `QSTHgeneration.m:10` uses `rand` | Reproducibility gap |
| No soil-property MCS sampling | MCS app source disables soil uncertainty and runs realizations | Scope limitation |
| Shake91 alternative untested | `shake91=1` branches exist in linear/equivalent solvers; comments mark it not tested | Not validated |
| Analytical RVT formula not found | `.m` search and app callback review | RVT branch is mostly PSD generation plus site response |

## 9. Existing datasets and validation benchmarks

| Asset | Verified structure | Intended/possible validation use | Status |
|---|---|---:|---|
| [Earthquake.txt](C:\Users\at924\OneDrive - University of Exeter\Research\USRA\USRA\Earthquake.txt) | Headerless text, 2 columns; inspected as time then value; no source call found | Raw time-history fixture for FFT, filtering, response spectra and site-response testing | Candidate benchmark |
| [PSDfirmsoil.mat](C:\Users\at924\OneDrive - University of Exeter\Research\USRA\USRA\PSDfirmsoil.mat) | Variable `AA`: 5001x2 numeric; frequencies from 0 to 314.159 rad/s in 0.0628319 increments; second column | Default app PSD benchmark for `LinConvPSD` and RVT | Direct benchmark |
| [THSpectrumC.mat](C:\Users\at924\OneDrive - University of Exeter\Research\USRA\USRA\THSpectrumC.mat) | Variable `ACC`: 3001x31 numeric; first column time with 0.01 s median interval; 30 realization columns; realization range approximately -0.2719 to 0.2931 | Time-history, PSD and MCS validation fixture | Candidate benchmark; purpose not documented |
| [solversettings.mat](C:\Users\at924\OneDrive - University of Exeter\Research\USRA\USRA\solversettings.mat) | `sdata`: R=0.65, R2=1, maxloops=50, polin=3, tol=1e-4, zeropad=500; `ndata`: cyclic curve vectors Xg/Yg/Xcsi/Ycsi | Equivalent-linear solver settings and cyclic curves | Direct benchmark |
| [test.mat](C:\Users\at924\OneDrive - University of Exeter\Research\USRA\USRA\test.mat) | Struct `a` with same solver settings as `solversettings.mat` | Duplicate/settings fixture | Candidate benchmark |
| App-defined example profiles | Example 1/2 buttons in `mainSRA.mlapp` set default Vs, densities, damping and profile vectors | Example deterministic, linear/equivalent-linear smoke tests | App-state benchmark; no external expected output |
| `NLcurve` app imports | CSV/MAT/table cyclic curves | Validate `interp1(log10(strain), curve...)` and property mapping | Candidate benchmark |

No file containing known expected outputs, reference transfer functions, reference surface accelerations or regression tolerances was found. The repository benchmark `.mat` files are therefore inputs or example datasets, not proven reference outputs.

## 10. Potential migration difficulties

1. **Baseline numerical equivalence:** MATLAB and SciPy/NumPy polynomial fitting and cumulative integration should be compared.
2. **Input layout:** baseline output column 4 represents displacement for the single-record input used by the time-history solver.
3. **Wrong/partial equivalent-linear PSD call:** `LinEqConvPSD` cannot be migrated as-is because of a signature mismatch and outcrop TODO.
4. **MATLAB solversettings persistence:** relative `.mat` loading must become explicit configuration or content, not an implicit working-directory side effect.
5. **Mixed row/column and struct/matrix representations:** app callbacks support both numeric matrices and struct arrays, requiring a normalized Python input shape.
6. **No outputs fixture:** there are no known expected output datasets or tolerances.
7. **Toolbox availability:** in the audited MATLAB runtime, `butter` and `ecdf` were not found even though relevant licenses/products were listed for some toolboxes.
8. **App-specific parallelism:** `parfor` does not need to be part of the computational API; independent sample parallelism should be a CLI/runtime concern.
9. **Random stream compatibility:** exact MATLAB-generated records will not be reproduced unless MATLAB-compatible RNG logic is intentionally implemented.
10. **Complex frequency-domain reconstruction:** sign, Nyquist, odd/even FFT length and real-valued enforcement require fixture tests.

## 11. Recommended porting order

The recommended order is dependency-first and validation-led.

### 1. Pure scalar/domain utilities

1. `EN8RSA`
2. `PSDstatCP`
3. `modulatingf`
4. `diffsec`
5. `peakmean`
6. `SpCompPSD`

These have no external custom solver dependencies and can establish basic numerical conventions.

### 2. Frequency-domain primitives

1. `FFTcompl`
2. `IFFTcompl`
3. `acc2PSD`

Use `Earthquake.txt` and `THSpectrumC.mat` to test FFT length, parity, scaling and PSD normalization.

### 3. Stochastic generation

1. `QSTHgeneration`
2. `Equivalent`

Add explicit seeded RNG and saved random-state metadata. Use `PSDfirmsoil.mat` and synthetic known-PSD cases as fixtures.

### 4. Linear benchmark solver

1. `LinConvPSD`
2. `LinConvTH`, including validation of baseline output layout and FFT reconstruction

These establish the transfer-matrix and frequency-domain outputs. `PSDfirmsoil.mat` is the clearest first PSD benchmark.

### 5. Response-spectrum utilities

1. `MatrixExponentialIntegrator`
2. `resp_spectr_MEXP`

Port and test against SDOF closed-form impulse/step cases before integrating app post-processing.

### 6. Equivalent-linear time-history solver

1. `LinEqConvTH`

This should be tested with:

- known default profile;
- `solversettings.mat`;
- `solversettings.ndata` cyclic curves;
- a single synthetic time history;
- `Earthquake.txt` once import layout is known;
- synthetic stationary histories.

Baseline output layout is established for a single accelerogram; baseline and solver outputs still need numerical validation.

### 7. Equivalent-linear PSD solver

1. Repair or specify the intended interface separately, then port `LinEqConvPSD`

Do not port its current two-argument `Equivalent` call verbatim. It also needs a documented outcrop condition and convergence fixture.

### 8. App-only computational orchestration

After the core is stable:

- normalize app data models and CLI inputs;
- port MCS serial and parallel execution;
- port ECDF/peak post-processing;
- add MAT/text/CSV import/export;
- defer App Designer GUI recreation because C# will own it.

### 9. Fuzzy+RVT

Leave the fuzzy and analytical-RVT portions out of the initial migration unless a separate requirement and implementation specification are supplied.

## 12. Final migration recommendation

The Python package should preserve the procedural function structure and existing array algorithms. It should expose the `.m` functions as modules/functions with explicit input contracts, but it should not yet contain an object-oriented redesign.

The initial package should be CLI-first and should not depend on MATLAB or App Designer. Numerical confidence should be built in the following order:

1. pure formulas;
2. FFT/PSD transforms;
3. stochastic generation;
4. linear transfer-matrix solvers;
5. response spectra;
6. equivalent-linear solvers;
7. MCS/parallel orchestration.

Before migration begins, the largest unresolved implementation decisions are:

- numerical equivalence of the `baseline` polynomial fitting and integration;
- accelerogram input dimensionality for multi-record calls to `LinConvTH` and `LinEqConvTH`;
- intended outcrop behavior in `LinEqConvPSD`;
- intended PSD dimensions and units;
- expected output fixtures/tolerances;
- exact RNG reproducibility policy.

