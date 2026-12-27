"""Makes the PDF of the paper from paper.md and the tables.

    pip install typst pypandoc_binary font-source-sans-pro font-source-serif-pro
    python make_pdf.py

The tables come from ../../tables, the figures from ../../code/figures.

For a new version change the text in paper.md, add a paragraph "Changes in version ..." near its end, and raise VERSION and DAY here."""
import os, sys
sys.path = [x for x in sys.path if os.path.abspath(x or ".") != os.path.dirname(os.path.abspath(__file__))]
import re, csv, glob, datetime
import pypandoc, typst
VERSION = 3; DAY = datetime.date(2026, 12, 27)
TITLE = 'The Clofine Nebula Survey I: faint oxygen glows near hot stars, and a trail behind GD 300'
PRE = '#set document(title: "@TITLE@", author: "Jason Peyton", date: datetime(year: @Y@, month: @M@, day: @D@))\n#set page(paper: "us-letter", margin: (x: 0.75in, top: 0.8in, bottom: 0.85in), footer: context align(center, text(size: 8.5pt, fill: rgb("#777777"))[Clofine Nebula Survey, @DATE@, version @VERSION@ · candidates, not confirmed · #counter(page).display()]))\n#set text(font: "Source Sans Pro", size: 11pt, lang: "en", region: "US", hyphenate: false)\n#set par(justify: false, leading: 0.62em, spacing: 0.95em)\n#show link: it => text(fill: rgb("#1155cc"), it)\n#show heading: set text(font: "Source Serif Pro", weight: "regular")\n#show heading.where(level: 1): it => block(above: 1.55em, below: 0.75em, sticky: true, text(size: 16pt, it.body))\n#show figure.caption: it => block(width: 100%, align(left, text(size: 9.5pt, it.body)))\n#show figure.where(kind: table): set figure.caption(position: top)\n#show figure.where(kind: table): set block(breakable: false)\n#show figure.where(kind: image): set figure(placement: auto)\n#set figure(gap: 0.8em)\n#set table(stroke: (x, y) => (top: if y == 0 { 0.5pt + rgb("#cccccc") }, bottom: 0.5pt + rgb("#d9d9d9")), fill: (x, y) => if y == 0 { rgb("#f2f2f2") }, inset: (x: 4pt, y: 4pt))\n#show table: set text(size: 8.8pt)\n#show table: set par(leading: 0.5em)\n#show table.cell.where(y: 0): strong\n#set list(indent: 0.6em, body-indent: 0.6em, spacing: 0.7em)\n#let horizontalrule = line(length: 100%, stroke: 0.5pt + gray)\n#block(below: 1.0em, text(font: "Source Serif Pro", size: 21pt)[@TITLE@])\n#block(below: 0.45em)[@DATE@ · version @VERSION@ · Jason Peyton · ORCID #link("https://orcid.org/0009-0000-3123-2144")[0009-0000-3123-2144]]\n#block(below: 0.4em)[Clofine Survey, Long Beach, California · ogiebo\\@gmail.com]\n'
here = os.path.dirname(os.path.abspath(__file__)); os.chdir(here)
rd = lambda n: list(csv.DictReader(open(f'../../tables/{n}.csv', encoding='utf-8')))
m = lambda x: str(x).replace('-', '−')
def pm(r, k): return f"{m(r['h'+k+'_R'])} ± {r['e'+k+'_R']}" if r['h'+k+'_R'] else '–'
def hms(d): s = round(float(d) * 240); return f'{s//3600:02d} {s%3600//60:02d} {s%60:02d}'
def dms(d): a = round(abs(float(d)) * 60); return ('−' if float(d) < 0 else '+') + f'{a//60:02d} {a%60:02d}'
def table(head, align, rows, widths=None):
    w = widths or [10] * len(head); return '\n'.join(['| ' + ' | '.join(head) + ' |', '|' + '|'.join((':' if a in 'lc' else '') + '-' * n + (':' if a in 'rc' else '') for a, n in zip(align, w)) + '|'] + ['| ' + ' | '.join(map(str, r)) + ' |' for r in rows])
G, K, F = rd('glows'), rd('known_nebulas'), rd('false_glows'); no = lambda r: r['number'].replace('Clofine-', '')
IN = dict(N1='Ursa Major', N5='Hydra', N14='Lynx')
short = lambda t: t.replace(', by our look at its DESI spectrum', ' (our look)').replace('white dwarf, from its colors', 'white dwarf').replace(' white dwarf with an M dwarf', ' white dwarf + M dwarf').replace('PG 1159 star with an M dwarf', 'PG 1159 star + M dwarf').replace('K4 star with strong ultraviolet light', 'K4 star, strong UV').replace('blue star, no spectrum', 'blue star, no spectrum')
T1 = table(['No.', 'In', 'R.A. (h m s)', 'Dec. (° ′)', 'Size (′)', 'Picture', '5007 Å', '4959 Å', 'Spectra'], 'llllrrrrr', [[no(r), IN.get(no(r), r['name']), hms(r['ra_deg']), dms(r['dec_deg']), f"{r['length_arcmin']} × {r['width_arcmin']}", r['picture_peak_R'], pm(r, '5007'), pm(r, '4959'), r['n_inside'] or '0'] for r in G], (5, 11, 11, 9, 9, 8, 13, 13, 8))
T2 = table(['No.', 'Star', 'Type', 'Temperature (K)', 'Distance (pc)', 'Speed (km/s)', 'Star to glow (′)', 'Angle'], 'lllrrrrr', [[no(r), re.sub(r'(?<=\d)-(?=\d)', '−', r['star']), short(r['star_type']), f"{int(r['star_T_K']):,}" if r['star_T_K'] else '–', f"{int(r['distance_pc']):,}" if r['distance_pc'] else '–', r['speed_across_sky_kms'] or '–', r['offset_arcmin'], ('159.7°' if no(r) == 'N3' else r['angle_from_motion_deg'] + '°') if r['angle_from_motion_deg'] else '–'] for r in G], (4, 27, 24, 10, 9, 8, 9, 6))
first = {'LAMOST J0450-0315': 'amateur candidate, HASH 34308', 'WPS 54': 'Reynolds et al. 2005', 'PG 0046+078': 'HASH 22310, from Frew 2008; Ludan 2026', 'Reynolds 1': 'Reynolds 1987', 'PG 1629+081': 'Ludan 2026', 'LB 2': 'Goodhew 2026; star in HASH from Frew 2008', 'TON 353': 'Ludan 2026; star in HASH from Frew 2008', 'WDJ0809+1924': 'Ludan 2026', 'PG 0906+597': 'PaElPos J 0910.3+5930, AstroBin', 'PG 0109+111': 'Werner et al. 1997'}
T3 = table(['Nebula or star', 'Reported by', 'Picture', '5007 Å', '4959 Å', 'Hα', 'Spectra'], 'llrrrrr', [[m(r['nebula']), first[r['nebula']], r['picture_R'], pm(r, '5007'), pm(r, '4959'), pm(r, 'Ha'), r['n_inside']] for r in K], (16, 34, 8, 13, 13, 13, 8))
A1 = table(['No.', 'Hα', 'Hβ', '[N II] 6583', '[S II] 6716'], 'lrrrr', [[no(r), pm(r, 'Halpha'), pm(r, 'Hbeta'), pm(r, 'NII6583'), pm(r, 'SII6716')] for r in G if r['h5007_R']])
A2 = table(['Place (R.A., Dec., °)', 'Picture', '5007 Å', '4959 Å', 'Hα', 'Spectra'], 'lrrrrr', [[m(r['place']), r['picture_R'], pm(r, '5007'), pm(r, '4959'), pm(r, 'Ha'), r['n_inside']] for r in F])
text = open('paper.md', encoding='utf-8').read().replace('%20', ' ')
for k, t in (('@TABLE1@', T1), ('@TABLE2@', T2), ('@TABLE3@', T3), ('@TABLEA1@', A1), ('@TABLEA2@', A2)): assert text.count(k) == 1, k; text = text.replace(k, t)
assert '@' not in re.sub(r'\S+@gmail\.com', '', text), 'a table is missing'
if len(sys.argv) > 1: open(sys.argv[1], 'w', encoding='utf-8').write(text)       # the full text with its tables, for checks
date = f'{DAY:%B} {DAY.day}, {DAY.year}'
pre = PRE.replace('@TITLE@', TITLE).replace('@DATE@', date).replace('@VERSION@', str(VERSION)).replace('@Y@', str(DAY.year)).replace('@M@', str(DAY.month)).replace('@D@', str(DAY.day))
b = pypandoc.convert_text(text, 'typst', format='markdown+pipe_tables+implicit_figures+link_attributes+superscript-smart', extra_args=['--wrap=none'])
b = b.replace('%20', ' ')
i = b.index('= References'); b = b[:i] + '#set text(size: 9.5pt)\n#set list(spacing: 0.5em)\n' + b[i:]
k = b.index('= Appendix'); b = b[:k] + '#pagebreak(weak: true)\n' + b[k:]
t = b.index('= Thanks'); b = b[:t] + '#set text(size: 9.5pt)\n' + b[t:]
open('paper.typ', 'w', encoding='utf-8').write(pre + '\n' + b)
fonts = sorted({os.path.dirname(x) for s in sys.path if s.endswith(('site-packages', 'dist-packages')) for x in glob.glob(s + '/**/*.ttf', recursive=True)})
out = os.path.join('..', 'The Clofine Nebula Survey I - faint oxygen glows near hot stars, and a trail behind GD 300.pdf'); typst.compile('paper.typ', output=out, root=os.path.join(here, '..', '..'), font_paths=fonts); os.remove('paper.typ')
print(out, os.path.getsize(out))
