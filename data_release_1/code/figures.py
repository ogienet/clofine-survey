"""Makes the three figures of the paper from the tables.  python figures.py"""
import os, pandas as pd, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
H = os.path.dirname(os.path.abspath(__file__)); T = os.path.join(H, '..', 'tables'); F = os.path.join(H, '..', 'figures')
f = pd.read_csv(os.path.join(T, 'finds.csv')); d = pd.read_csv(os.path.join(T, 'dates.csv'))
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False, 'savefig.dpi': 250, 'savefig.bbox': 'tight'})
def save(n): plt.savefig(os.path.join(F, n)); plt.close()

plt.figure(figsize=(5.2, 2.3))
h = -f[f.hours_from_discovery < 0].hours_from_discovery
edges = [0, 6, 24, 72, 240, 720, 6000]; names = ['under\n6 h', '6–24 h', '1–3\ndays', '3–10\ndays', '10–30\ndays', 'over 30\ndays']
c = np.histogram(h, edges)[0]; bars = plt.bar(names, c, color='0.45', edgecolor='black', linewidth=0.6); plt.bar_label(bars, fontsize=8)
plt.ylabel('asteroids'); plt.xlabel('time from our earliest picture to the discovery'); plt.xticks(fontsize=8); save('Figure 1 before discovery.png')

plt.figure(figsize=(5.2, 2.3))
edges = [0, 1.15, 1.45, 1.95, 2.95, 4.95, 10]; names = ['1.0–1.1', '1.2–1.4', '1.5–1.9', '2.0–2.9', '3.0–4.9', '5.0–9.7']
c = np.histogram(f.orbit_sharper, edges)[0]; bars = plt.bar(names, c, color=['white'] + ['0.55'] * 5, edgecolor='black', linewidth=0.6); plt.bar_label(bars, fontsize=8)
plt.ylabel('asteroids'); plt.xlabel('how many times sharper the orbit became (white: dates not worked out)'); save('Figure 2 sharper orbits.png')

plt.figure(figsize=(4.5, 3.6))
q = d[d.sigma_with_own_orbit.notna()]
for v, m, col, lab in (('stays', 'o', 'white', 'stays'), ('probably ruled out', '^', '0.65', 'probably ruled out'), ('looks ruled out', 's', 'black', 'looks ruled out')):
    s = q[q.verdict == v]; plt.scatter(s.sigma_with_nasa_orbit.clip(lower=0.04), s.sigma_with_own_orbit.clip(lower=0.04), marker=m, s=22, facecolor=col, edgecolor='black', linewidth=0.6, label=f'{lab} ({len(s)})')
plt.xscale('log'); plt.yscale('log'); plt.axvline(5, color='0.4', ls='--', lw=0.8); plt.axhline(4, color='0.4', ls=':', lw=1.2)
plt.xlabel('distance in units of our error, NASA’s orbit plus our places'); plt.ylabel('the same, our own orbit fit'); plt.legend(frameon=False, fontsize=8, loc='lower center', bbox_to_anchor=(0.45, 1.0), ncol=3, handletextpad=0.1, columnspacing=1.0); save('Figure 3 two calculations.png')
