"""Computes every number of the text from the tables and prints it with a label.  python check_numbers.py"""
import os, sys
sys.path = [x for x in sys.path if os.path.abspath(x or ".") != os.path.dirname(os.path.abspath(__file__))]   # this file must not hide Python's own module "numbers"
import pandas as pd, numpy as np
T = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tables')
r = lambda n: pd.read_csv(os.path.join(T, n + '.csv'))
f, p, d, s, n = r('finds'), r('places'), r('dates'), r('searched'), r('nasa_risk_list_2026-12-24')
def out(label, v): print(f'{label:62s} {v}')
out('asteroids on NASA list of 2026-12-24', len(n))
out('asteroids searched', len(s)); out('pictures searched', s.pictures_searched.sum())
for k, v in s.result.value_counts().items(): out('searched: ' + k, v)
out('found', len(f))
for k, v in f.how_found.value_counts().items(): out('found, how: ' + k, v)
out('pictures that show the finds', f.pictures.sum())
for k in (1, 2): out(f'finds with {k} picture(s)', (f.pictures == k).sum())
out('finds with 3 or more pictures', (f.pictures >= 3).sum())
out('rows of places.csv', len(p)); out('  of the two asteroids that were already published', (~p.asteroid.isin(f.asteroid)).sum()); p = p[p.asteroid.isin(f.asteroid)]
out('places measured', len(p)); out('places used', p.used.sum()); out('places not used', (~p.used).sum())
w = p[p.used & (p.snr < 3.5)]; out('places used below 3.5 times the noise', len(w)); out('  the faintest', w.snr.min()); out('  their asteroids are seen in at least so many pictures', f.set_index('asteroid').loc[w.asteroid.unique()].pictures.min())
for k, v in p.note.value_counts().items(): out('not used: ' + k, v)
for k, v in p.same_spot_another_night.value_counts().items(): out('same spot another night: ' + k, v)
out('places looked at on another night', (p.same_spot_another_night != 'not checked').sum())
out('first and last picture', p.time_utc.min()[:10] + ' ' + p.time_utc.max()[:10])
out('magnitude, brightest and faintest place', f'{p.mag.min()} {p.mag.max()}')
out('median error of a place, arcsec', p.err_arcsec.median())
out('size m, smallest, median, largest', f'{f.size_m.min()} {f.size_m.median()} {f.size_m.max()}')
b = f[f.hours_from_discovery < 0]
out('found in pictures from before discovery', len(b))
for k, v in b.how_found.value_counts().items(): out('before discovery, how: ' + k, v)
h = -b.hours_from_discovery
out('hours before discovery: median, largest', f'{h.median()} {h.max()}')
out('before discovery by more than 24 h', (h > 24).sum())
out('before discovery, published sighting within 1 h', (b.hours_from_nearest_published_place < 1).sum())
out('all finds, published sighting within 1 h', (f.hours_from_nearest_published_place < 1).sum())
o = f[f.reported_first_by.notna()]
out('reported first by others', len(o)); out('  of these before discovery', (o.hours_from_discovery < 0).sum())
out('before discovery and not reported first by others', b.reported_first_by.isna().sum())
out('orbit sharper: median, largest', f'{f.orbit_sharper.median()} {f.orbit_sharper.max()}')
g = f.orbit_sharper >= 1.2
out('orbit sharper at least 1.2 times', g.sum()); out('orbit sharper less than 1.2 times', (~g).sum()); out('orbit sharper at least 5 times', (f.orbit_sharper >= 5).sum())
out("NASA possible impacts of the finds", f.nasa_dates.sum()); out('  of the 68 (in dates.csv)', f[g].nasa_dates.sum()); out('  of the other 44 (not worked out)', f[~g].nasa_dates.sum())
out('rows of dates.csv', len(d))
for k, v in d.verdict.value_counts().items(): out('verdict: ' + k, v)
out('stays, including those not worked out', f.nasa_dates.sum() - (d.verdict != 'stays').sum())
for v in ('looks ruled out', 'probably ruled out'):
    q = d[d.verdict == v]; c = q.asteroid.value_counts()
    out(v + ': asteroids', len(c)); out(v + ': per asteroid', dict(c))
    out(v + ': smallest sigma, NASA orbit / own orbit', f'{q.sigma_with_nasa_orbit.min()} {q.sigma_with_own_orbit.min()}')
    out(v + ': largest sigma, own orbit', q.sigma_with_own_orbit.max())
    out(v + ': hitting orbit found / both sides', f"{(q.hitting_orbit == 'found').sum()} {(q.hitting_orbit == 'both sides').sum()}")
out('rows with own-orbit result', d.sigma_with_own_orbit.notna().sum()); out('  asteroids with own-orbit result', d[d.sigma_with_own_orbit.notna()].asteroid.nunique())
out('rows of dates.csv with nasa_odds not zero', (d.nasa_odds != 0).sum())
import datetime as dt
for a in f[f.dates_ruled_out + f.dates_probably_out > 0].asteroid:
    x = f[f.asteroid == a].iloc[0]
    out('table 1: ' + a, f'size {x.size_m} m, NASA {x.nasa_dates}, ruled {x.dates_ruled_out}, probably {x.dates_probably_out}, odds {x.nasa_odds:.1e}, pictures {x.pictures}, {x.how_found}, sharper {x.orbit_sharper}, years {x.first_year}-{x.last_year}')
for a in ('2023 XM14',):
    q = d[d.asteroid == a].iloc[0]; x = f[f.asteroid == a].iloc[0]
    out(a + ': date, sigma NASA, sigma own', f'{q.date} {q.sigma_with_nasa_orbit} {q.sigma_with_own_orbit}')
    out(a + ': discovered, hours before', f'{x.discovered} {-x.hours_from_discovery}')
    out(a + ': places', p[p.asteroid == a][['time_utc', 'mag', 'snr']].values.tolist())
for a, pre in (('2023 FX13', ('2071', '2077')), ('2024 RW13', ('2093',)), ('2023 HM4', ('2118',))):
    for _, q in d[(d.asteroid == a) & d.date.str.startswith(pre)].iterrows(): out(a + ': entry', f'{q.date[:10]} {q.verdict}')

print()
q = d[d.sigma_with_own_orbit.notna()]; print(f"{'Figure 3: entries with both, and by verdict':62s} {len(q)} {q.verdict.value_counts().to_dict()}")
q = d[d.asteroid == '2023 XM14'].iloc[0]; out('2023 XM14: sigma, rounded', f'{q.sigma_with_nasa_orbit:.1f} {q.sigma_with_own_orbit:.1f}')
out('substitute hitting orbit, times NASA distance (code dates2)', '0.72 to 1.02, about 0.7 to 1')

# ---- the two tables of the paper, as they stand in paper.md
def one_in(x): v = float(f'{1/x:.2g}'); return f'1 in {v/1e6:g} million' if v >= 1e6 else f'1 in {int(v):,}'
HOW = {'moving': 'moving', 'streak': 'line', 'gone': 'gone'}
def table1():
    q = f[f.dates_ruled_out > 0].sort_values(['dates_ruled_out', 'asteroid'], ascending=[False, True])
    L = ['| Asteroid | Size (m) | NASA’s entries | Look ruled out | Probably out | Stay | NASA’s odds | Pictures | Found as |', '|:-------------|------:|--------:|--------:|---------:|-----:|------------------:|--------:|:---------|']
    for x in q.itertuples():
        L.append(f'| {x.asteroid} | {x.size_m:g} | {x.nasa_dates} | {x.dates_ruled_out} | {x.dates_probably_out} | {x.nasa_dates - x.dates_ruled_out - x.dates_probably_out} | {one_in(x.nasa_odds)} | {x.pictures} | {HOW[x.how_found]} |')
    return '\n'.join(L)
def table2():
    L = ['| Asteroid | Found as | Size (m) | Pictures | Discovered | Hours before | Hours to published | Sharper | Ruled out |', '|:--|:--|--:|--:|:--|--:|--:|--:|--:|']
    for x in b.sort_values('asteroid').itertuples():
        star = '\\*' if isinstance(x.reported_first_by, str) else ''
        L.append(f'| {x.asteroid}{star} | {HOW[x.how_found]} | {x.size_m:g} | {x.pictures} | {x.discovered} | {-x.hours_from_discovery:.1f} | {x.hours_from_nearest_published_place:.1f} | {x.orbit_sharper:.1f} | {x.dates_ruled_out or "–"} |')
    return '\n'.join(L)
print(); print(table1()); print(); print(table2())
q = d[(d.asteroid == '2023 FX13') & d.date.str.contains('^20(?:71|77)-04')]; out('2023 FX13: April dates, NASA odds 1 in', {a: round(1 / b) for a, b in zip(q.date, q.nasa_odds)})
