# Interactive plot of one data file: python plot.py T0017   (use the toolbar zoom/pan; x axes are linked)
import sys, matplotlib.pyplot as plt
from common import load, save_plot

name = sys.argv[1] if len(sys.argv) > 1 else input("File (e.g. T0017): ")
d = load(name)
fig, axs = plt.subplots(4, 1, sharex=True, figsize=(12, 9))
for ax, ch in zip(axs, ["CH1", "CH2", "CH3", "CH4"]):
    ax.plot(d.t, d[ch], lw=0.5); ax.set_ylabel(f"{ch} (V)")
axs[0].set_title(f"{name} oscilloscope traces"); axs[-1].set_xlabel("Time (ms)")
fig.tight_layout()
save_plot(fig, f"{name}.png")
plt.show()
