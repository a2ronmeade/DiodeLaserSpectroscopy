from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np, pandas as pd
from scipy.optimize import curve_fit

PLOTS_DIR = Path(__file__).resolve().parent.parent / "plots"

plt.rcParams.update({
    "font.size": 16,
    "axes.titlesize": 18,
    "axes.labelsize": 16,
    "xtick.labelsize": 14,
    "ytick.labelsize": 14,
    "legend.fontsize": 13,
    "figure.titlesize": 20,
})

def save_plot(fig, filename):
    PLOTS_DIR.mkdir(exist_ok=True)
    fig.savefig(PLOTS_DIR / filename, dpi=160)

def load(name):
    """Read a Tektronix CSV. Returns dataframe with t in ms and CH1..CH4 in volts."""
    d = pd.read_csv(f"../data/{name}.CSV", skiprows=15)[["TIME", "CH1", "CH2", "CH3", "CH4"]]
    d["TIME"] *= 1e3
    return d.rename(columns={"TIME": "t"})

def gauss_fit(t, y, t0, win):
    """Fit gaussian + linear background to data within +-win of t0 (works for peaks or dips).
    Returns center, its error, FWHM, its error (same units as t)."""
    m = abs(t - t0) < win
    t, y = t[m], y[m]
    f = lambda t, A, c, s, b, k: A * np.exp(-(t - c)**2 / (2 * s**2)) + b + k * (t - t0)
    med = np.median(y)
    A0 = y[np.argmax(abs(y - med))] - med
    lo = [-np.inf, t0 - win / 2, 0, -np.inf, -np.inf]
    hi = [np.inf, t0 + win / 2, win, np.inf, np.inf]
    p, cov = curve_fit(f, t, y, p0=[A0, t0, win / 4, med, 0], bounds=(lo, hi))
    e = np.sqrt(np.diag(cov))
    return p[1], e[1], 2.355 * p[2], 2.355 * e[2]

def sine_fit(t, y, tc, win, T0):
    """Fit V = b + a*x + A sin(2 pi x/T) + B cos(2 pi x/T), x = t - tc, to data within +-win of tc.
    (Same as the handout's b + a t + A sin(2 pi (t/T + phi)), written so the phase needs no initial guess.)
    Returns T, its error, and the zone's t, y and fitted y (for plotting)."""
    m = abs(t - tc) < win
    x, v = t[m] - tc, y[m]
    f = lambda x, b, a, A, B, T: b + a * x + A * np.sin(2 * np.pi * x / T) + B * np.cos(2 * np.pi * x / T)
    p, cov = curve_fit(f, x, v, p0=[v.mean(), 0, 0, 0, T0])
    return p[4], np.sqrt(cov[4, 4]), t[m], v, f(x, *p)
