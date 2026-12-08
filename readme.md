# Diode Laser Spectroscopy
Python analysis for the Rb diode-laser experiment. It turns the oscilloscope traces into frequencies and compares the hyperfine splittings to accepted values.

## Files

```
project/
  python/
    common.py
    plot.py
    calibration.py
    saturation.py
  plots/
  data/
    T0007.CSV  T0014.CSV  T0015.CSV  T0016.CSV  T0017.CSV
```

## Data files

| File | What it is |
|---|---|
| T0007 | Full scan: CH2/CH3 = Rb absorption, CH4 = interferometer fringes |
| T0014 | 87Rb-b saturated absorption (F=2) |
| T0015 | 85Rb-b saturated absorption (F=3) |
| T0016 | 87Rb-a saturated absorption (F=1) |
| T0017 | 85Rb-a saturated absorption (F=2) |

Channels: CH1 = piezo monitor, CH2 = detector, CH3 = reference beam (Doppler only), CH4 = interferometer.

## The scripts

**`common.py`** has the shared helpers, all using scipy:
- `load(name)` reads a CSV from `data/` and converts time to ms.
- `gauss_fit(...)` fits a Gaussian plus a linear background to a peak or dip. It returns the center and FWHM with errors.
- `sine_fit(...)` fits a sine plus a linear term to the interferometer fringes. It returns the fringe period with its error.

**`calibration.py`** turns time into frequency using T0007.
1. Finds the fringe extrema in CH4 and fits fringe number vs. time (cubic).
2. Each fringe is `c / 2ΔL` of frequency (set `DL` and `SIG_DL` at the top).
3. Fits the four Doppler dips in CH3 (87a, 85a, 85b, 87b).
4. Prints the dip frequencies relative to 87a (Hz) and the 87Rb and 85Rb ground-state splittings against accepted values (in σ).
5. Saves `calib.npz` (used by `saturation.py`) and `plots/calibration.png`.

**`saturation.py`** measures the excited-state hyperfine structure from T0014–T0017.
1. Gets the sweep rate (MHz/ms) for each file by sine-fitting the T0007 fringes near that file's peaks.
2. Fits each hyperfine and crossover peak with a Gaussian to get its time.
3. Converts time differences to frequency relative to a reference peak, with errors propagated in quadrature.
4. Compares to the accepted splittings and prints the difference in σ.
5. Saves `plots/saturated.png` (annotated spectra) and `plots/sinefits.png` (fringe fits and residuals).

**`plot.py`** displays one oscilloscope trace file and saves it to `plots/<file>.png`.
All generated plots are saved under the project-level `plots/` folder, with larger text and units on the axes.

## Things to know

- **Frequencies are relative**, measured from a reference peak in each file. The interferometer only gives differences, not absolute frequencies.
- **Check ΔL.** With `DL = 0.2545 m`, the splittings come out about 5–9% below the accepted values. The data imply ΔL ≈ 0.23 m. Re-check the measurement, or discuss it as a systematic in the report.
- **Check the peak labels.** The `peaks` dictionary in `saturation.py` holds my best-guess peak times and labels. Compare them to `saturated.png` and edit if any are wrong.
- **T0017 (85a) is unresolved.** The peaks blend together, so it has no accepted-value comparison.
- **Fringe-period error.** It includes a drift term, since the sweep rate changes slightly across the fit zone.