"""Makes the PDF of the paper from paper.md and the tables.

    pip install typst pypandoc_binary font-source-sans-pro font-source-serif-pro
    python make_pdf.py

The tables come from ../../tables, the figures from ../../figures.

For a new version change the text in paper.md, add a paragraph "Changes in version ..." near its end, and raise VERSION and DAY here."""
import os, sys
sys.path = [x for x in sys.path if os.path.abspath(x or ".") != os.path.dirname(os.path.abspath(__file__))]
import re, csv, glob, datetime
import pypandoc, typst
VERSION = 1; DAY = datetime.date(2026, 12, 27)
TITLE = 'The Clofine Nebula Survey II: oxygen light around the white dwarf GD 246, a nebula at a probable triple star, and 20 more faint glows'
PRE = '#set document(title: "@TITLE@", author: "Jason Peyton", date: datetime(year: @Y@, month: @M@, day: @D@))\n#set page(paper: "us-letter", margin: (x: 0.75in, top: 0.8in, bottom: 0.85in), footer: context align(center, text(size: 8.5pt, fill: rgb("#777777"))[Clofine Nebula Survey II, @DATE@, version @VERSION@ · candidates, not confirmed · #counter(page).display()]))\n#set text(font: "Source Sans Pro", size: 11pt, lang: "en", region: "US", hyphenate: false)\n#set par(justify: false, leading: 0.62em, spacing: 0.95em)\n#show link: it => text(fill: rgb("#1155cc"), it)\n#show heading: set text(font: "Source Serif Pro", weight: "regular")\n#show heading.where(level: 1): it => block(above: 1.55em, below: 0.75em, sticky: true, text(size: 16pt, it.body))\n#show figure.caption: it => block(width: 100%, align(left, text(size: 9.5pt, it.body)))\n#show figure.where(kind: table): set figure.caption(position: top)\n#show figure.where(kind: table): set block(breakable: false)\n#show figure.where(kind: image): set figure(placement: auto)\n#show figure.where(kind: table): set figure(placement: auto)\n#set figure(gap: 0.8em)\n#set table(stroke: (x, y) => (top: if y == 0 { 0.5pt + rgb("#cccccc") }, bottom: 0.5pt + rgb("#d9d9d9")), fill: (x, y) => if y == 0 { rgb("#f2f2f2") }, inset: (x: 4pt, y: 4pt))\n#show table: set text(size: 8.6pt)\n#show table: set par(leading: 0.5em)\n#show table.cell.where(y: 0): strong\n#set list(indent: 0.6em, body-indent: 0.6em, spacing: 0.7em)\n#let horizontalrule = line(length: 100%, stroke: 0.5pt + gray)\n#block(below: 1.0em, text(font: "Source Serif Pro", size: 21pt)[@TITLE@])\n#block(below: 0.45em)[@DATE@ · version @VERSION@ · Jason Peyton · ORCID #link("https://orcid.org/0009-0000-3123-2144")[0009-0000-3123-2144]]\n#block(below: 0.4em)[Clofine Survey, Long Beach, California · ogiebo\\@gmail.com]\n'
here = os.path.dirname(os.path.abspath(__file__)); os.chdir(here)
rd = lambda n: list(csv.DictReader(open(f'../../tables/{n}.csv', encoding='utf-8')))
m = lambda x: str(x).replace('-', '−')
def pm(r, k, e=None, n=2): e = e or 'e_' + k; return f"{m(f'{float(r[k]):.{n}f}')} ± {float(r[e]):.{n}f}" if r[k] else '–'
def hms(d): s = round(float(d) * 240); return f'{s//3600:02d} {s%3600//60:02d} {s%60:02d}'
def dms(d): a = round(abs(float(d)) * 60); return ('−' if float(d) < 0 else '+') + f'{a//60:02d} {a%60:02d}'
trim = lambda x: x[:-2] if x.endswith('.0') else x
size = lambda r: trim(r['length_arcmin']) if r['length_arcmin'] == r['width_arcmin'] else f"{trim(r['length_arcmin'])} × {trim(r['width_arcmin'])}"
def table(head, align, rows, widths=None):
    w = widths or [10] * len(head); return '\n'.join(['| ' + ' | '.join(head) + ' |', '|' + '|'.join((':' if a in 'lc' else '') + '-' * n + (':' if a in 'rc' else '') for a, n in zip(align, w)) + '|'] + ['| ' + ' | '.join(map(str, r)) + ' |' for r in rows])
G, Z = rd('glows'), rd('listed_by_ziegenbalg'); no = lambda r: r['number'].replace('Clofine-', '')
seen = {'picture': 'P', 'picture and spectra': 'P, S', 'spectra, weak in the picture': 'S, p', 'picture, weak in the spectra': 'P, s'}
T1 = table(['No.', 'In', 'R.A. (h m s)', 'Dec. (° ′)', 'Size (′)', '[O III] 5007', 'Hα', '[S II]', 'Seen in'], 'lllllrrrl', [[no(r), r['constellation'], hms(r['ra_deg']), dms(r['dec_deg']), size(r), pm(r, 'picture_OIII_R'), pm(r, 'picture_Halpha_R'), pm(r, 'picture_SII_R'), seen[r['evidence']]] for r in G], (4, 12, 9, 8, 9, 12, 12, 12, 6))
kind = lambda r: r['star_type'].replace('white dwarf, DO after its Gaia spectrum', 'white dwarf, DO').replace('F star with far too much ultraviolet light, so probably with a hidden hot companion', 'F star, far too much UV').replace('hot subdwarf, probably with a cool companion', 'hot subdwarf, cool companion?').replace('hot subdwarf B with a main-sequence companion', 'hot subdwarf B + normal star').replace('a reddened A star, or a star with a hidden hot companion', 'too much UV for its color').replace('faint blue star, no spectrum', 'blue star, no spectrum')
def temp(r): return f"{int(r['star_T_K']):,}" if r['star_T_K'] else '–'
def dist(r): d = float(r['distance_pc'] or 0); return '–' if not d else f"about {round(d, -2):,.0f}" if float(r['parallax_mas']) / float(r['e_parallax_mas']) < 10 else f"{d:,.0f}"
star = lambda r: re.sub(r'(?<=\d)-(?=\d)', '−', r['star'].split(' (')[0])
T2 = table(['No.', 'Star', 'Type', 'Temperature (K)', 'Distance (pc)', 'Speed (km/s)', 'From middle (′)', 'Link'], 'lllrrrrl', [[no(r), star(r), kind(r), temp(r), dist(r), r['speed_across_sky_kms'] or '–', trim(r['star_to_middle_arcmin']), r['link_to_star'].split(':')[0].capitalize()] for r in G if r['star']], (4, 25, 24, 11, 9, 8, 8, 6))
T3 = table(['No.', 'Within (′)', 'Spectra', '[O III] 5007', '[O III] 4959', 'Hα', 'Hβ', '[N II] 6583', '[S II] 6716', '[O II] 3727'], 'lrrrrrrrrr', [[no(r), r['spectra_within_arcmin'], r['n_spectra']] + [pm(r, 'h' + k + '_R', 'e' + k + '_R') for k in ('5007', '4959', 'Halpha', 'Hbeta', 'NII6583', 'SII6716', 'OII3727')] for r in G if r['n_spectra']], (4, 7, 8, 12, 12, 12, 12, 12, 12, 12))
A1 = table(['His entry', 'On his list since', 'In', 'R.A. (h m s)', 'Dec. (° ′)', 'Size (′)', '[O III] 5007', 'Hα', '[S II]', 'Star'], 'llllllrrrl', [[r['list_entry'].replace(' (', ' <br>('), r['on_his_list_since'], r['constellation'], hms(r['ra_deg']), dms(r['dec_deg']), size(r), pm(r, 'picture_OIII_R'), pm(r, 'picture_Halpha_R'), pm(r, 'picture_SII_R'), re.sub(r'(?<=\d)-(?=\d)', '−', r['star'].replace(' (our addition)', '')) or '–'] for r in Z], (11, 9, 9, 8, 6, 8, 10, 10, 10, 21))
A1 = A1.replace(' <br>(', ' (')
text = open('paper.md', encoding='utf-8').read().replace('%20', ' ')
for k, t in (('@TABLE1@', T1), ('@TABLE2@', T2), ('@TABLE3@', T3), ('@TABLEA1@', A1)): assert text.count(k) == 1, k; text = text.replace(k, t)
assert '@' not in re.sub(r'\S+@gmail\.com', '', text), 'a table is missing'
if len(sys.argv) > 1: open(sys.argv[1], 'w', encoding='utf-8').write(text)       # the full text with its tables, for checks
date = f'{DAY:%B} {DAY.day}, {DAY.year}'
pre = PRE.replace('@TITLE@', TITLE).replace('@DATE@', date).replace('@VERSION@', str(VERSION)).replace('@Y@', str(DAY.year)).replace('@M@', str(DAY.month)).replace('@D@', str(DAY.day))
b = pypandoc.convert_text(text, 'typst', format='markdown+pipe_tables+implicit_figures+link_attributes+superscript-smart', extra_args=['--wrap=none'])
b = b.replace('%20', ' ')
i = b.index('= References'); b = b[:i] + '#set text(size: 9.5pt)\n#set list(spacing: 0.5em)\n' + b[i:]
k = b.index('= Appendix'); b = b[:k] + '#show figure.where(kind: table): set figure(placement: none)\n' + b[k:]
t = b.index('= Thanks'); b = b[:t] + '#set text(size: 9.5pt)\n' + b[t:]
open('paper.typ', 'w', encoding='utf-8').write(pre + '\n' + b)
fonts = sorted({os.path.dirname(x) for s in sys.path if s.endswith(('site-packages', 'dist-packages')) for x in glob.glob(s + '/**/*.ttf', recursive=True)})
out = os.path.join('..', 'The Clofine Nebula Survey II - oxygen light around the white dwarf GD 246, a nebula at a probable triple star, and 20 more faint glows.pdf'); typst.compile('paper.typ', output=out, root=os.path.join(here, '..', '..'), font_paths=fonts); os.remove('paper.typ')
print(out, os.path.getsize(out))
