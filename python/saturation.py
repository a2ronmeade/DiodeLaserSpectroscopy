# Part 2: saturated-absorption hyperfine splittings, with the sweep calibrated by the interferometer (run 1_calibrate.py first)
import numpy as np, matplotlib.pyplot as plt
from common import load, gauss_fit, sine_fit, save_plot

cal = np.load("calib.npz"); te, df, sig_df = cal["te"], float(cal["df"]), float(cal["sig_df"])
fr = load("T0007")   # interferometer fringes (CH4) from the full scan

# 5P3/2 level positions (MHz) measured up from the lowest F' (Steck, Rb D2 line data); crossovers sit halfway between two levels
H87 = {"0": 0, "1": 72.218, "2": 229.165, "3": 495.815}
H85 = {"1": 0, "2": 29.372, "3": 92.773, "4": 213.413}
lev = lambda H, a: H[a]
xo = lambda H, a, b: (H[a] + H[b]) / 2

# file: [(label, guessed time in ms, accepted position in MHz or None)]. The first entry is the reference (a strong, clear dip).
# Guesses came from the plots (peak finder + expected spacing pattern): CHECK THEM against the annotated figure.
peaks = {
 "T0014 87b (F=2)": [("X23", 156.136, xo(H87, "2", "3")), ("F'3", 155.611, lev(H87, "3")), ("X13", 156.440, xo(H87, "1", "3")), ("F'2", 156.632, lev(H87, "2")), ("X12", 156.933, xo(H87, "1", "2")), ("F'1", 157.241, lev(H87, "1")), ("?",   155.855, None)],
 "T0015 85b (F=3)": [("X34", 151.571, xo(H85, "3", "4")), ("F'4", 151.339, lev(H85, "4")), ("X24", 151.695, xo(H85, "2", "4")), ("F'3", 151.804, lev(H85, "3")), ("X23", 151.930, xo(H85, "2", "3")), ("F'2", 152.055, lev(H85, "2"))],
 "T0016 87a (F=1)": [("X12", 129.360, xo(H87, "1", "2")), ("F'2", 129.049, lev(H87, "2")), ("X02", 129.510, xo(H87, "0", "2")), ("F'1", 129.665, lev(H87, "1")), ("X01", 129.803, xo(H87, "0", "1")), ("F'0", 129.952, lev(H87, "0"))],
 "T0017 85a (F=2)": [("X12", 139.926, xo(H85, "1", "2")), ("F'3", 139.601, lev(H85, "3")), ("X23", 139.740, xo(H85, "2", "3")), ("X13", 139.796, xo(H85, "1", "3")), ("F'2", 139.860, lev(H85, "2")), ("F'1", 139.995, lev(H85, "1"))],
}

fig, axs = plt.subplots(4, 1, figsize=(10, 14))
figf, axf = plt.subplots(2, 4, figsize=(16, 6), sharex="col")   # fringe sine fits and residuals
figf.suptitle("Interferometer fringe fits and residuals")
for ax, (title, pk) in zip(axs, peaks.items()):
    d = load(title[:5]); t, y = d.t.values, d.CH2.values
    # sweep rate (MHz/ms): sine fit of the fringes in a zone around this file's peaks; one period T = one fringe = df
    tm = np.mean([g[1] for g in pk]); T0 = 2 * np.diff(te[abs(te - tm) < 6]).mean()
    T, sT, tz, vz, fz = sine_fit(fr.t.values, fr.CH4.values, tm, 3, T0)
    sT = np.hypot(sT, abs(T - sine_fit(fr.t.values, fr.CH4.values, tm, 2, T0)[0]))   # add period drift (zone-width dependence) in quadrature
    rate = df / T; srate = rate * np.hypot(sT / T, sig_df / df)
    print(f"\n{title}: fringe period {T:.4f} +- {sT:.4f} ms, sweep rate {rate:.1f} +- {srate:.1f} MHz/ms")
    k = list(peaks).index(title); axf[0, k].plot(tz, vz, lw=0.3); axf[0, k].plot(tz, fz); axf[0, k].set_title(title[:5])
    axf[0, k].set_ylabel("Voltage (V)")
    axf[1, k].plot(tz, vz - fz, lw=0.3); axf[1, k].set(xlabel="Time (ms)", ylabel="Residual (V)")
    fits = [gauss_fit(t, y, g[1], 0.04) for g in pk]
    t0, st0 = fits[0][0], fits[0][1]
    print("label   t(ms)       freq vs ref (Hz)          accepted (Hz)   diff (sigma)   FWHM (Hz)")
    ax.plot((t0 - t) * rate, y, lw=0.5)           # x axis: frequency relative to the reference peak
    for g, (tc, stc, w, sw) in zip(pk, fits):
        dt = tc - t0
        f = 0.0 - rate * dt                          # frequency falls as time increases
        sf = np.sqrt((dt * srate)**2 + (rate * stc)**2 + (rate * st0)**2)   # error propagation: f = -rate * dt
        acc = None if g[2] is None else g[2] - pk[0][2]
        cmp = "" if acc is None else f"{(f - acc) / sf:+.1f}"
        print(f"{g[0]:5s} {tc:9.4f}   {f * 1e6:+.4e} +- {sf * 1e6:.1e}   {'' if acc is None else f'{acc * 1e6:+.4e}':>13}   {cmp:>10}   {w * rate * 1e6:.2e} +- {sw * rate * 1e6:.1e}")
        ax.axvline(f, color="r", lw=0.5); ax.text(f, y.max(), g[0], color="r")
    ax.set(title=title, xlabel="Frequency relative to reference peak (MHz)", ylabel="CH2 voltage (V)")
fig.tight_layout()
save_plot(fig, "saturated.png")
figf.tight_layout(rect=(0, 0, 1, 0.94))
save_plot(figf, "sinefits.png")
