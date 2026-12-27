# Clofine Survey, Data Release 2: the Clofine Nebula Survey I

December 26, 2026. Credits last changed on December 27, 2026 (version 3 of the paper). Jason Peyton, ORCID 0009-0000-3123-2144, ogiebo@gmail.com.

Nineteen faint glows of doubly ionized oxygen near hot stars, among them a trail of glowing gas behind the fast hot subdwarf GD 300. Fifteen show in the pictures of the Northern Sky Narrowband Survey and in public DESI and Sloan spectra of other targets. For two more the spectra give a hint, and two rest on the pictures alone. **Every glow is a candidate. No professional astronomer has reviewed any of it yet.** An AI model, Claude by Anthropic, ran the search, wrote the programs and drafted the paper. Jason Peyton, an amateur astronomer, started the survey and set its goals.

**Stefan Ziegenbalg found eight of the 19 before us.** He took the pictures, and he keeps a list of the nebulas in them that he found in no catalog, at [simg.de/catalog](https://simg.de/catalog/). It holds N1 (his O163.8, with GD 300 as a possible source) and N12 (H130.9) since October 24, 2024, and N2 (O179.5), N3 (O187.1), N4 (O092.7), N10 (O110.1), N16 (O204.5) and N18 (O084.4) since May 22, 2025. We did not know of the list when we published versions 1 and 2 of the paper. Please cite him for these eight.

**Others came first for the comparison nebulas.** Ten known nebulas that we measured for comparison are in `known_nebulas.csv`, each with the people who reported it. Please cite them for these, not us. Josh Ludan had measured the oxygen light around 1,163 hot stars in the same pictures before us (SkyDex, December 23, 2026).

**Hendrik found two of them, too.** Hendrik (Ginandstocks on SkyDex) found the trail of GD 300 (N1) and the glow around KUV 03459+0037 (N3) on his own and [posted both](https://skydex.org/nine-nebulae-around-stars-hendrik) on December 27, 2026, at 7:28 UT, within minutes of the first version of our paper. Please cite him, too, for these two.

## How to cite

- Paper: Peyton, J. 2026, [The Clofine Nebula Survey I: faint oxygen glows near hot stars, and a trail behind GD 300](https://www.alphaxiv.org/abs/2612.clofine-nebula-survey-i-oxygen-glows-trail-gd-300), alphaXiv.
- Data: Peyton, J. 2026, Clofine Survey, Data Release 2. https://github.com/ogienet/clofine-survey
- Pictures: Ziegenbalg, S. 2025, Northern Sky Narrowband Survey DR0.2, RNAAS, 9, 227.

## What is in here

| Folder | Holds |
|---|---|
| `paper` | The paper as a PDF. `source` has its text, `check_numbers.py` (computes the numbers of the text from the tables) and `make_pdf.py` |
| `tables` | The six tables below |
| `figures` | The four figures of the paper |
| `code` | `spec.py`: fetches the spectra near a place and measures the light left over in each line. `match.py`: tests whether that light follows the shape of a glow. `stack.py`: mean spectrum of a glow. These three run on their own (numpy, scipy, sparclclient). They were tidied up for this release, and the formulas are the ones used. `figures`: programs of the figures. `search`: programs of the search in the pictures, written for one running set-up, for reading rather than running |

Angles are in degrees (J2000) unless the name says otherwise. Brightness is in rayleighs (R). Errors are as fitted. For 5007 Å the real scatter is 1.2 times larger, for Hα and [N II] about twice.

## Tables

**`glows.csv`**, 19 rows, one per glow.

| Column | Meaning |
|---|---|
| `number`, `name` | Clofine-N1 to N19 |
| `ra_deg`, `dec_deg` | Center of the glow |
| `length_arcmin`, `width_arcmin` | Full widths at half height of the fitted shape |
| `picture_peak_R` | Peak in the NSNS picture |
| `h5007_R`, `e5007_R` | Height of the same shape in the spectra, 5007 Å line, and its error. The other lines follow in the same way |
| `n_inside` | Spectra within half height of the glow |
| `evidence` | `picture and spectra`, `picture, hint in the spectra` or `picture only` |
| `star`, `gaia_dr3`, `star_ra_deg`, `star_dec_deg`, `star_type`, `star_T_K`, `type_from` | The star that may light the gas, and where its type comes from |
| `parallax_mas`, `pmra_masyr`, `pmdec_masyr`, `distance_pc`, `speed_across_sky_kms` | From Gaia DR3 |
| `offset_arcmin`, `angle_from_motion_deg` | From the star to the glow. 0 degrees is ahead of the star, 180 behind it |
| `also_found_by` | Who else found the glow, and who was first |

**`known_nebulas.csv`**, 10 rows: known nebulas measured in the same way, with `reported_first_by`.

**`false_glows.csv`**, 6 rows: patches in the oxygen pictures that leave nothing in the spectra.

**`shapes.csv`**, 35 rows: the shapes fitted in the pictures, as `match.py` wants them.

**`random_places.csv`**: how often the test gave which height over error at 99 random places (587 tests).

**`fast_stars.csv`**, 125 rows: the fast blue stars behind which we looked for trails, with the light found there.

## License

Texts, tables and programs: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Figure 1 (panel a) and Figure 2 are made from pictures of the Northern Sky Narrowband Survey by Stefan Ziegenbalg and are under his license, [CC BY-NC-SA 4.0](https://creativecommons.org/licenses/by-nc-sa/4.0/).
