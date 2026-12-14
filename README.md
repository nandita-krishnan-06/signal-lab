# SignalLab — MATLAB Digital Signal Processing Toolkit

A small, tested DSP toolkit built on the signal-processing-lab experiments
(generation of signals, linear/circular convolution, cross-correlation,
DFT/IDFT, spectral analysis, IIR and FIR filter design). Every routine is
implemented from its definition, not wrapped around a built-in, and is
validated against MATLAB's own function for the same job.

## Files

| File | What it does | Validated against |
|---|---|---|
| `sl_dft.m` / `sl_idft.m` | Direct O(N²) DFT / IDFT (matrix form) | `fft` / `ifft` |
| `sl_fft.m` | Recursive radix-2 Cooley–Tukey FFT, falls back to `sl_dft` for non-power-of-2 lengths | `fft` |
| `sl_linconv.m` | Direct-sum linear convolution | `conv` |
| `sl_circconv.m` | N-point circular convolution | `cconv` |
| `sl_xcorr.m` | Unnormalized cross-correlation via convolution with a reversed sequence (same lag convention as `xcorr`) | `xcorr` |
| `sl_firdesign.m` | Windowed-sinc FIR design (low/high/bandpass/stop), with fir1's passband-gain scaling | `fir1` |
| `sl_iirfilter.m` | Direct-form-I difference-equation filtering | `filter` |
| `tests/SignalLabTests.m` | **Automated unit tests** (`matlab.unittest.TestCase`): one `verify*` assertion per behaviour, pass/fail, runnable by any CI | — |
| `run_tests.m` | Convenience script: runs the suite and prints a pass/fail table | — |
| `benchmark_signallab.m` | Supplementary script: prints numerical error and `tic/toc` timing vs. built-ins (for inspection, not CI) | — |
| `signallab_app.m` | Small `uifigure` app — pick an algorithm and signal length, see both outputs overlaid plus the error/timing readout | — |

## Running it

```matlab
run_tests              % runs the unittest suite, prints a pass/fail table
benchmark_signallab    % prints error / timing numbers for manual inspection
signallab_app          % opens the interactive comparison UI
```

## What "tested" means here

The real test suite lives in `tests/SignalLabTests.m` as a
`matlab.unittest.TestCase` subclass — the same framework MathWorks' own
engineers use — so each check is a deterministic pass/fail assertion,
not a printed number someone has to read and judge:

1. **Correctness** — `verifyEqual` / `verifyLessThan` against the
   built-in's output, across several signal sizes, including the exact
   worked examples from the lab's manual calculations (e.g.
   `sl_circconv([1 2 3 1],[1 2 2 1],4)` must equal `[11 9 10 12]`).
2. **Edge cases** — empty inputs, scalar/length-1 inputs, non-power-of-2
   FFT lengths, mismatched-length convolution/correlation pairs, and a
   circular-convolution length `N` smaller than either input (wrapped
   modulo N, as `cconv` does) — each as
   its own named test method, so a failure points at exactly what broke.
3. **Numerical behaviour** — the DFT/FFT tests span sizes 1 to 1000
   (1000 is deliberately *not* a power of 2), so the radix-2/DFT
   fallback path inside `sl_fft` is exercised and asserted on, not just
   assumed to match.
4. **Runtime** — kept separate, in `benchmark_signallab.m`: `tic/toc`
   timing of the manual routine vs. the built-in, since performance
   numbers belong in a benchmark report, not a pass/fail test.

Run `run_tests` to get a results table like:

```
Name                                          Passed  Failed  Incomplete
____________________________________________  ______  ______  __________
SignalLabTests/testDftMatchesBuiltinFft          true   false      false
SignalLabTests/testFftMatchesBuiltinForPo...     true   false      false
...
20/20 tests passed.
```

Notes:
- `sl_firdesign` applies the same passband-gain normalisation as `fir1`'s
  default, so coefficients match to floating-point precision.
- For unequal-length inputs, `xcorr` zero-pads the shorter sequence, so
  its output is longer than `sl_xcorr`'s; the overlapping lags match.
- Random test signals use a fixed seed (`rng(42)`), so runs are repeatable.
