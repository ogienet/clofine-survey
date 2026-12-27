"""Computes the numbers of the text from the tables. Run it in this folder: python check_numbers.py
The two models of the gas around GD 246 are ../../code/fit_gd246.py and ../../code/moving_star.py; they print their own numbers."""
import csv, math
rd = lambda n: list(csv.DictReader(open(f'../../tables/{n}.csv', encoding='utf-8'))); f = lambda r, k: float(r[k]); no = lambda r: r['number'][8:]
G, Z, A, F, R, P, K, T = rd('glows'), rd('listed_by_ziegenbalg'), rd('averages'), rd('false_glows'), rd('rings'), rd('picture_rings'), rd('knots_behind_gd300'), rd('strongest_stars'); g = {no(r): r for r in G}
ev = {}
for r in G: ev.setdefault(r['evidence'], []).append(no(r))
print(len(G), 'glows;', {k: (len(v), ' '.join(v)) for k, v in ev.items()})
print('links:', {k: [no(r) for r in G if r['star'] and r['link_to_star'].startswith(k)] for k in ('good', 'fair', 'open')}, 'no star:', [no(r) for r in G if not r['star']])
print('on the list of Ziegenbalg:', len(Z), 'from', min(r['on_his_list_since'] for r in Z), 'to', max(r['on_his_list_since'] for r in Z))
am = lambda pc: math.radians(1 / 60) * pc
for k in ('N20', 'N21', 'N22', 'N23', 'N24', 'N25', 'N26', 'N31'):
    r = g[k]; d = 1000 / f(r, 'parallax_mas'); mu = math.hypot(f(r, 'pmra_masyr'), f(r, 'pmdec_masyr'))
    print(k, 'distance %.1f pc = %.0f light-years, %.1f km/s toward %.0f deg; one arcminute = %.4f pc; 5007/4959 expected 2.98' % (d, d * 3.26156, 4.74047 * mu / f(r, 'parallax_mas'), math.degrees(math.atan2(f(r, 'pmra_masyr'), f(r, 'pmdec_masyr'))) % 360, am(d)), '| 4959 expected %.2f' % (f(r, 'h5007_R') / 2.98) if r['h5007_R'] else '')
b = math.radians(f(g['N25'], 'gal_b_deg')); d = 1000 / f(g['N25'], 'parallax_mas'); print('N25: height above the plane %.0f pc, 40 arcminutes = %.0f pc | N22: 20 arcminutes = %.1f pc | N23: 5 arcminutes = %.2f pc' % (d * math.sin(b), 40 * am(d), 20 * am(1000 / f(g['N22'], 'parallax_mas')), 5 * am(1000 / f(g['N23'], 'parallax_mas'))))
D = 1000 / f(g['N24'], 'parallax_mas'); print('N24: 2.16 arcseconds = %.0f AU, 179 arcseconds = %.2f pc | N31: 0.5 arcminutes = %.3f pc' % (2.16 * D, 179 / 60 * am(D), .5 * am(1000 / f(g['N31'], 'parallax_mas'))))
print('GD 246: 33.2 km/s in 10,000 years = %.2f pc = %.1f arcminutes' % (33.2 * 1.0227e-2, 33.2 * 1.0227e-2 / am(1000 / f(g['N20'], 'parallax_mas'))))
r = g['N35']; print('N35: sulfur over hydrogen %.2f' % (f(r, 'picture_SII_R') / f(r, 'picture_Halpha_R')))
a = {r['group']: r for r in A}; s, h = a['hot subdwarfs, sdO'], a['hot subdwarfs, He-sdO']; w = [1 / f(x, 'e_OIII5007_R') ** 2 for x in (s, h)]; print('sdO and He-sdO together: %d stars, %.4f +- %.4f' % (int(s['n_stars']) + int(h['n_stars']), (w[0] * f(s, 'mean_OIII5007_R') + w[1] * f(h, 'mean_OIII5007_R')) / sum(w), sum(w) ** -.5), '| above 90,000 K: %.1f times the error' % (f(a['white dwarfs above 90,000 K'], 'mean_OIII5007_R') / f(a['white dwarfs above 90,000 K'], 'e_OIII5007_R')))
print('false glows:', len(F), 'of these smaller:', sum(r['kind'].startswith('the same') for r in F))
print('N20 rings:', [(r['ring_from_arcmin'] + '-' + r['ring_to_arcmin'], r['OIII5007_R'], r['e_OIII5007_R']) for r in R if r['number'] == 'Clofine-N20'], '| pictures', [(r['ring_from_arcmin'], r['picture_OIII_R'], r['scatter_nearby_R']) for r in P if r['number'] == 'Clofine-N20'][:1])
print('knots:', [(r['knot'], r['OIII5007_R'], r['e_OIII5007_R'], r['Halpha_R'], r['SII_R']) for r in K])
print('PG 0906+597:', [(r['OIII5007_within_15arcmin_R'], r['e_OIII5007_R']) for r in T if r['star'] == 'PG 0906+597'])
print('looked at one spot in %.0f' % (3083114 / 3197))
