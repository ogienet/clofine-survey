# Clofine Survey, Data Release 3 (first part, December 27, 2026)

Four more faint oxygen glows, this time straight around four hot white dwarfs. The paper, *The Clofine Nebula Survey II*, is being written. This first part is here so that others can use and check the finds now.

| Number | Star | RA, Dec (J2000) | Distance | How wide |
|---|---|---|---|---|
| Clofine-N20 | GD 246 (WD 2309+105) | 348.0907, +10.7844 | 75 parsecs (245 light-years) | seen out to 20′ from the star |
| Clofine-N21 | PHL 497 (WD 2321+013) | 350.9949, +1.6741 | 173 parsecs | seen out to about 25′ |
| Clofine-N22 | WDJ160236.09+381950.48 | 240.6503, +38.3307 | about 1,060 parsecs | seen out to 20′ |
| Clofine-N23 | WDJ172003.54+112002.93 | 260.0147, +11.3341 | about 650 parsecs | seen out to about 5′ |

**How they were found.** DESI (Data Release 1) and the Sloan Digital Sky Survey (Data Release 17) took spectra of galaxies, stars and quasars all around these white dwarfs. We took the light of each object out and averaged what was left, ring by ring around the white dwarf, minus the average of a ring farther out (42 to 60 arcminutes). In all four the green line of doubly ionized oxygen at 5007 Å is there near the star and fades farther out. Around PHL 497 the innermost 5 arcminutes show little of it (0.05 ± 0.08 rayleighs), and we do not know why. `tables/rings_first_four.csv` has the brightness of seven lines in each ring, in rayleighs, with the errors of the fits. The real scatter is somewhat larger than these errors. How much larger is being measured at random places right now.

**What they probably are.** Gas between the stars that the white dwarf ionizes. Such zones around hot white dwarfs have been calculated many times. We do not know of a report that shows the light of these four. An old planetary nebula is not excluded.

**Who else.** GD 246 is in the HASH database of planetary nebulas as a candidate (number 22496, from a list by David Frew), but we found no report of a nebula there. Clofine-N22 lies 22 arcminutes from PaGo 1, a nebula found by Dana Patchick and Peter Goodhew in 2020, which has another star. If you know an earlier report of any of the four, please open an issue.

All four are candidates. No professional astronomer has reviewed the work yet. Jason Peyton, an amateur astronomer, started the Clofine Survey, asked for this search and set its goals. Claude, an AI model made by Anthropic, did the measuring and wrote this text.

Data: DESI Data Release 1 and SDSS Data Release 17, read through SPARCL of NSF NOIRLab. Distances: Gaia. Licence of the table and the text: CC BY 4.0.
