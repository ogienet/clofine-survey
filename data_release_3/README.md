# Clofine Survey, Data Release 3: the Clofine Nebula Survey II

December 27, 2026. Jason Peyton, ORCID 0009-0000-3123-2144, ogiebo@gmail.com.

Twenty-two more faint glows, Clofine-N20 to Clofine-N41. Five of them (N20 to N23 and N25) were found as oxygen light around hot stars in public DESI and Sloan spectra of other objects, one of them around the white dwarf GD 246, only 75 parsecs away. The other 17 come from a search of all pictures of the Northern Sky Narrowband Survey. **Every glow is a candidate. No professional astronomer has reviewed any of it yet.** An AI model, Claude by Anthropic, ran the search, wrote the programs and drafted the texts. Jason Peyton, an amateur astronomer, started the survey, asked for this search and set its goals.

The paper, *The Clofine Nebula Survey II: oxygen light around the white dwarf GD 246, a nebula at a probable triple star, and 20 more faint glows*, is on [alphaXiv](https://www.alphaxiv.org/abs/2612.clofine-nebula-survey-ii-oxygen-light-gd-246) and in the folder `paper`.

## The 22 glows

| Number | Constellation | Middle: RA, Dec (degrees, J2000) | Size | Seen in | Star that may light it | How well the star is tied to it |
|---|---|---|---|---|---|---|
| N20 | Pegasus | 348.091, +10.784 | 40′ | Spectra, weak in the picture | GD 246, 75 parsecs | Good |
| N21 | Pisces | 350.995, +1.674 | 50′ | Spectra, weak in the picture | PHL 497, 173 parsecs | Fair |
| N22 | Corona Borealis | 240.650, +38.331 | 40′ | Picture and spectra | WDJ160236.09+381950.48, 1,060 parsecs | Good |
| N23 | Ophiuchus | 260.015, +11.334 | 10′ | Spectra, weak in the picture | WDJ172003.54+112002.93, 650 parsecs | Fair |
| N24 | Lynx | 127.120, +57.157 | 4.6′ × 3.6′ | Picture and spectra | A probable triple star, 924 parsecs | Fair |
| N25 | Ophiuchus | 253.680, +3.330 | 40′ × 36′ | Picture and spectra | GALEX J16546+0318, 2.3 kiloparsecs | Good |
| N26 | Orion | 78.255, +11.810 | 16′ | Picture | WDJ051304.75+114717.26, 140 parsecs | Fair |
| N27 | Aquila | 303.750, +3.300 | 20′ × 18′ | Picture | Gaia DR3 4244212086918832256 | Fair |
| N28 | Lyra | 275.640, +43.220 | 28′ × 18′ | Picture, with weak spectra | SDSS J182242.83+432038.8, 1,100 parsecs | Open |
| N29 | Cygnus | 299.330, +53.510 | 7′ × 5.6′ | Picture | O11J195728+533203, 920 parsecs | Fair |
| N30 | Orion | 91.802, +6.611 | 2.4′ | Picture | Gaia DR3 3322017668559344768 | Fair |
| N31 | Aquila | 284.757, +17.299 | 3.5′ × 1.2′ | Picture | SDSS J185859.95+171811.5, 356 parsecs | Fair |
| N32 | Ophiuchus | 256.580, -14.400 | 34′ × 24′ | Picture | None found | Open |
| N33 | Auriga | 88.816, +50.714 | 2′ | Picture | Gaia DR3 211631214976867200, 995 parsecs | Fair |
| N34 | Andromeda | 37.110, +47.310 | 20′ × 14′ | Picture | Gaia DR3 354177541694231936 | Open |
| N35 | Perseus | 54.432, +39.424 | 6′ × 3.4′ | Picture | None found | Open |
| N36 | Camelopardalis | 62.000, +67.910 | 20′ × 16′ | Picture | None found | Open |
| N37 | Vulpecula | 316.050, +26.270 | 40′ × 34′ | Picture | None found | Open |
| N38 | Vulpecula | 315.755, +27.030 | 17′ × 5.2′ | Picture | None found | Open |
| N39 | Vulpecula | 321.880, +24.580 | 30′ | Picture | Gaia DR3 1798407432240789376, about 1,500 parsecs | Open |
| N40 | Aquila | 299.355, -7.500 | 12′ | Picture | None found | Open |
| N41 | Taurus | 70.210, +19.360 | 22′ × 16′ | Picture | None found | Open |

*Good*: the light is brightest at the star and fades in rings around it. *Fair*: the star is in or near the middle, or, for N31, the arc stands across its way. *Open*: there is no such sign.

Things to look at first:

- **N20, GD 246.** Oxygen light in rings around a well-studied hot white dwarf, perhaps a little wider behind the star than ahead of it. A star that crosses gas at rest with 0.7 hydrogen atoms per cubic centimeter and 13,000 K at 33 kilometers per second gives the same light (`code/moving_star.py`).
- **N24, Lynx.** A small nebula in oxygen, hydrogen, nitrogen and sulfur light at a probable triple star, which has far too much ultraviolet light for its F and G stars.
- **N31, Aquila.** An arc of hydrogen light with a sharp edge, half an arcminute ahead of a hot subdwarf that crosses the sky at 61 kilometers per second.
- **N32, Ophiuchus.** Half a degree long: oxygen light in the middle, a rim of hydrogen and sulfur light on one side. We found no hot star in it.

## Who else, and who was first

**Stefan Ziegenbalg** took the pictures and keeps a list of the nebulas in them that he found in no catalog, at [simg.de/catalog](https://simg.de/catalog/). We compared every glow with it on December 27, 2026. Ten of the glows that we found and measured were on it. They have no number of ours and are in `listed_by_ziegenbalg.csv` with our measures. Please cite him for these. The two knots of light behind GD 300 that the paper describes are part of his H163.6.

**PG 0906+597** has oxygen light in the spectra, too, but Dana Patchick, David Elmore and M. J. Post had found that nebula in pictures before us ([PaElPos J0910.3+5930](https://app.astrobin.com/i/wlvnla)).

**GD 246** is in the HASH database of planetary nebulas as a candidate (number 22496, from a list by David Frew). We found no report of a nebula there. **N22** lies 22 arcminutes from PaGo 1, a nebula found by Dana Patchick and Peter Goodhew in 2020, which has another star.

**Corrections, December 27, 2026.** The first version of this page said that the light of GD 246 is about equally bright on all sides, and that the spots came from three sets of pictures. Both were wrong and are corrected above. How the glows N20 to N23 are seen, and the link of N21, were changed after we measured their rings in the pictures. The lines of N21, N22 and N25 are now measured with all spectra within 15 arcminutes, not with a random part of them.

If you know an earlier report of any glow in our list, please open an issue or write to us. We will add the credit.

## How they were found

**In spectra.** DESI (Data Release 1) and the Sloan Digital Sky Survey (Data Release 17) took spectra of galaxies, stars and quasars all over the sky. We took the light of each object out and averaged what was left within 15 arcminutes of a star, minus the same from 32 to 58 arcminutes. This was done for 911 hot white dwarfs and hot subdwarfs and for 98 places chosen at random. Around the best ones we measured rings.

**In pictures.** A program marked 3.1 million spots that are not stars in twelve sets of pictures: the oxygen, hydrogen and sulfur pictures of the Northern Sky Narrowband Survey (DR0.2), ultraviolet pictures of GALEX, infrared pictures of WISE, the DESI Legacy Surveys and others. A learning program that had seen known nebulas sorted the spots. We looked at about 3,200 of the best. Then we compared what was left with catalogs, with the lists of amateur astronomers, with SkyDex and with the web.

**Errors.** The errors of the spectra in the tables are the errors of the fits. At the 98 random places the results scatter 1.9 times as much, and the highest reaches 3.6 times its error. So please double the errors. The errors of the pictures are the scatter of 20 empty places near each glow. The pictures themselves are good to a factor of about two.

## Files

| File | What is in it |
|---|---|
| `tables/glows.csv` | N20 to N41: place, size, brightness in the pictures and in the spectra, star, distance, motion |
| `tables/rings.csv` | Brightness of seven lines in rings around the stars of N20 to N25 |
| `tables/picture_rings.csv` | The same rings in the oxygen pictures, for the stars of N20 to N23 and N25 |
| `tables/halves_gd246.csv` | Oxygen light in the halves ahead of and behind GD 246, with the model of the moving star |
| `tables/knots_behind_gd300.csv` | The two knots of light behind GD 300 |
| `tables/listed_by_ziegenbalg.csv` | Ten glows that Stefan Ziegenbalg listed before us, with our measures |
| `tables/averages.csv` | Mean oxygen light around 785 hot stars by kind, without known nebulas and our own finds. Weights 1/(e² + 0.05²), with the error e of each star in rayleighs; errors from the scatter of the stars |
| `tables/strongest_stars.csv` | The 13 strongest single stars of the first pass, and why we count some and not others. The first pass took at most 260 spectra, drawn at random, minus those from 32 to 58 arcminutes |
| `tables/false_glows.csv` | 23 round spots of oxygen light that are mirror images of bright stars in the telescopes, not nebulas |
| `figures` | The five figures of the paper |
| `paper` | The paper, its text, and the programs that build it from the tables (`make_pdf.py`) and check its numbers (`check_numbers.py`) |
| `code` | `starstack.py`: light around each star. `ringrun.py`: rings. `stack.py`: line fits. `zone.py`, `fit_gd246.py` and `moving_star.py`: the models of the gas around GD 246, for a star at rest and for a moving star. `np3.py` and `meas3.py`: cutouts and brightness in the pictures. The first three need `spec.py` of Data Release 2 |

In `glows.csv`, names with `picture` are means inside the ellipse of the glow, in rayleighs, `brightest` is the value that 97 percent of its area stays below, and names with `h` and `e` are the brightness and its error in the spectra within `spectra_within_arcmin` of the star or, for N24, of the middle, minus their surroundings (for N20 to N23 and N25 the ring from 42 to 60 arcminutes).

## License

Tables, texts and programs: CC BY 4.0. Figures 2 to 4 are made from pictures of the Northern Sky Narrowband Survey by Stefan Ziegenbalg and are under his license, [CC BY-NC-SA 4.0](https://creativecommons.org/licenses/by-nc-sa/4.0/). Spectra: DESI Data Release 1 and SDSS Data Release 17, read through SPARCL of NSF NOIRLab. Stars: Gaia Data Release 3, GALEX.
