# Part 3: calibrate the laser sweep (fringes -> frequency) and measure ground-state splittings from T0007
import numpy as np, matplotlib.pyplot as plt
from scipy.signal import find_peaks
from common import load, gauss_fit, save_plot

c = 2.998e8
DL, SIG_DL = 0.2545, 0.005   # m: measured interferometer arm-length difference and its uncertainty
known = {"87": 6834.68, "85": 3035.73}   # ground-state hyperfine splittings (MHz)

d = load("T0007"); t = d.t.values

# --- fringes: CH4 extrema (max and min) are half-fringes ---
s = d.CH4.rolling(1000, center=True, min_periods=1).mean().values
pk, _ = find_peaks(s, distance=5000)
tr, _ = find_peaks(-s, distance=5000)
te = np.sort(np.r_[t[pk], t[tr]])
n = np.arange(len(te)) / 2                      # fringe number at each extremum
p = np.polyfit(te, n, 3)                        # n(t): fringes elapsed, cubic because sweep rate drifts
sig_n = (n - np.polyval(p, te)).std()           # scatter of fit -> uncertainty on n(t)
df = c / (2 * DL) / 1e6                         # MHz per fringe
sig_df = df * SIG_DL / DL
print(f"{len(te)} extrema, fit scatter {sig_n:.3f} fringes, calibration {df:.1f} +- {sig_df:.1f} MHz/fringe")

# --- Doppler-broadened dips in CH3 (reference beam, no pump): center of each ---
y = d.CH3.rolling(1000, center=True, min_periods=1).mean().values
pk, _ = find_peaks(y, prominence=0.05, distance=5000)
# time order is 87a, 85a, 85b, 87b: frequency decreases with time
fits = [gauss_fit(t, d.CH3.values, t[i], 2.5) for i in pk]
tc = np.array([f[0] for f in fits]); stc = np.array([f[1] for f in fits])
nc = np.polyval(p, tc); dnc = np.polyval(np.polyder(p), tc)
sn = np.sqrt(sig_n**2 + (dnc * stc)**2)         # uncertainty of n at each dip center

def split(i, j, label, iso):
    dn = nc[j] - nc[i]
    sdn = np.hypot(sn[i], sn[j])
    f, sf = dn * df, np.hypot(dn * sig_df, df * sdn)    # error propagation: f = dn * df
    print(f"{label}: {f:.0f} +- {sf:.0f} MHz, accepted {known[iso]:.0f}, off by {(f - known[iso]) / sf:.1f} sigma; "
          f"implied calibration {known[iso] / dn:.1f} MHz/fringe (DL = {c / 2 / (known[iso] / dn * 1e6):.3f} m)")
print("Doppler dip frequencies relative to 87a (Hz):")
for i, name in enumerate(["87a", "85a", "85b", "87b"]):
    dn = nc[i] - nc[0]; sdn = np.hypot(sn[i], sn[0]) if i else 0.0
    print(f"  {name}: {-dn * df * 1e6:+.4e} +- {np.hypot(dn * sig_df, df * sdn) * 1e6:.1e}")   # frequency falls as time increases
split(0, 3, "87Rb ground splitting (87a-87b)", "87")
split(1, 2, "85Rb ground splitting (85a-85b)", "85")

np.savez("calib.npz", te=te, n=n, df=df, sig_df=sig_df)

# --- plots: dips+fringes, and fringe fit with residuals ---
fig, ax = plt.subplots(1, 3, figsize=(16, 4))
ax[0].plot(t, d.CH3, label="CH3 (Doppler, no pump)"); ax[0].plot(t, d.CH4, label="CH4 (fringes)")
ax[0].plot(te, np.interp(te, t, s), "k.")
ax[0].plot(tc, np.interp(tc, t, y), "rx")
ax[0].set(title="Doppler signal and fringes", xlabel="Time (ms)", ylabel="Voltage (V)")
ax[0].legend(loc="lower left", fontsize=10)
ax[1].plot(te, n, "o"); ax[1].plot(te, np.polyval(p, te))
ax[1].set(title="Fringe calibration", xlabel="Time (ms)", ylabel="Fringe number (fringes)")
ax[2].plot(te, n - np.polyval(p, te), "o")
ax[2].set(title="Calibration residuals", xlabel="Time (ms)", ylabel="Residual (fringes)")
fig.tight_layout()
save_plot(fig, "calibration.png")
