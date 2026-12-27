# The Clofine Survey: lost asteroids and faint nebulas

The Clofine Survey looks at things close to home. This repository holds two of its searches, each with tables, figures, paper and programs: lost near-Earth asteroids of NASA's impact-risk list in archival pictures of the Dark Energy Camera, and faint glows of gas near hot stars in the pictures of the Northern Sky Narrowband Survey.

**Every find is a candidate. No professional astronomer has reviewed any of it yet.** Nothing has been sent to the Minor Planet Center. The papers have not been peer reviewed.

**Others were first for some of the finds.** Craig Vander Galien sent five of the asteroids (2021 LL6, 2021 XC2, 2023 TQ3, 2023 XT20 and 2024 GO) to the Minor Planet Center on December 15 and 16, 2026, before we started (Zenodo record 25270138). The column `reported_first_by` names him. Please cite him for these, not us. Stefan Ziegenbalg, who took the pictures of the Northern Sky Narrowband Survey, had eight of our first 19 glows on his own list of uncataloged objects ([simg.de/catalog](https://simg.de/catalog/)) since 2024 and 2025, the trail behind GD 300 among them. The column `also_found_by` names him. Please cite him for these eight. The ten known nebulas that we measured for comparison are listed with the people who reported them in `data_release_2/tables/known_nebulas.csv`.

**Who did what.** Jason Peyton, an amateur astronomer, started the Clofine Survey and set its goals. Claude, an AI model made by Anthropic, ran the search, looked at the pictures, wrote the programs and drafted the texts. If you find a mistake, please write to Jason Peyton, ogiebo@gmail.com (ORCID [0009-0000-3123-2144](https://orcid.org/0009-0000-3123-2144)).

## The rounds

| Round | Data release | What it covers | Result |
| --- | --- | --- | --- |
| [The Clofine Survey I](https://www.alphaxiv.org/abs/2612.clofine-survey-i-lost-asteroids-impact-risk-list) | [1](data_release_1) | 196 asteroids of NASA's risk list of December 24, 2026 | 112 found, 59 in pictures from before their discovery. 69 possible impacts of 7 asteroids look ruled out in our two calculations |
| [The Clofine Nebula Survey I](https://www.alphaxiv.org/abs/2612.clofine-nebula-survey-i-oxygen-glows-trail-gd-300) | [2](data_release_2) | Glows of doubly ionized oxygen in the Northern Sky Narrowband Survey, tested with DESI and Sloan spectra | 19 glows near hot stars, 15 of them seen in pictures and spectra. One is a trail behind the fast star GD 300. Stefan Ziegenbalg had listed eight of the 19 before us, this one among them. Hendrik found the trail and one more of the glows independently |
| [The Clofine Nebula Survey II](https://www.alphaxiv.org/abs/2612.clofine-nebula-survey-ii-oxygen-light-gd-246) | [3](data_release_3) | All pictures of the Northern Sky Narrowband Survey, and the light around 911 hot stars in DESI and Sloan spectra | 22 more glows, N20 to N41. Among them are oxygen light around the white dwarf GD 246, a small nebula at a probable triple star and an arc ahead of a fast star. Ten more that we found were already on Stefan Ziegenbalg's list and are credited to him |

Only NASA (CNEOS, Sentry) and ESA (NEOCC) can take an impact off their lists.

## Releases

| Release | Date | Changes |
| --- | --- | --- |
| Data Release 1 | December 26, 2026 | First version |
| Data Release 2 | December 26, 2026 | The Clofine Nebula Survey I |
| Data Release 3 | December 27, 2026 | The Clofine Nebula Survey II |

## Sources

NASA/JPL CNEOS Sentry and Small-Body Database; the Minor Planet Center; the Astro Data Archive at NSF NOIRLab (Dark Energy Camera); Gaia; the Northern Sky Narrowband Survey by Stefan Ziegenbalg; DESI and the Sloan Digital Sky Survey through SPARCL; GALEX. The papers carry the acknowledgments that these projects ask for.

## License

[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) for the lists, fits, figures, texts and programs. You may use and share them if you credit the Clofine Survey (Jason Peyton) and link to the paper. The measurements come from public archives and services, which ask for their own credit. Two figures of Data Release 2 and three of Data Release 3 are made from pictures of the Northern Sky Narrowband Survey and are under its license, CC BY-NC-SA 4.0.
