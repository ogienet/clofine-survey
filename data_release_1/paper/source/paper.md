# Abstract

We looked for 196 lost near-Earth asteroids of NASA’s impact-risk list in archival pictures of the Dark Energy Camera. We found 112 of them, 59 in pictures taken before their discovery. The places are candidates. We added them to two orbit calculations and asked, for each of NASA’s possible impacts, how far the path to a hit lies from what the pictures show. By this measure 69 possible impacts of 7 asteroids look ruled out. Among them is the only listed impact of 2023 XM14, about 68 meters wide, which rests on two faint dots. Another 7, of 4 asteroids, are probably ruled out. Only NASA and ESA can take an impact off their lists. Nothing has been sent to the Minor Planet Center yet. An AI model ran the search and drafted this paper, and no professional astronomer has reviewed the work yet.

# 1. Why it matters

NASA’s Sentry system lists asteroids whose orbits are not yet known well enough to exclude a future hit. Its list of December 24, 2026 has 2,282 objects. Most of the odds are tiny. Many of these asteroids are small, were seen for a short time and then grew too faint. They are often called lost. A lost asteroid need not be seen again for its orbit to improve. A picture taken earlier, in which it went unnoticed, can do the same work. Such a find is called a precovery.

Others have done this for a long time. ESA’s NEO Coordination Centre has reported precoveries of risk-list objects (ESA NEOCC 2019). Vaduvescu et al. (2020) searched pictures of the same camera we used, measured 54 such asteroids, struck off about 4,000 orbits that hit, and brought 27 asteroids off at least one of the two risk lists. Solano et al. (2013) ran a citizen-science project of the Spanish Virtual Observatory that found near-Earth asteroids in pictures of the Sloan Digital Sky Survey. Saifollahi et al. (2023) studied how the archives of wide-field surveys can be mined for such objects. Kiker et al. (2023) describe ADAM, a precovery service, and Li et al. (2025) an automatic prediscovery pipeline. Our work is one more search of this kind. It makes no claim of a new method.

The sizes of the asteroids we found run from 2.8 to 81 meters, with a median of 13 meters.

# 2. The list and the pictures

**The list.** We took the orbits and their errors from the Small-Body Database of the Jet Propulsion Laboratory (JPL), for asteroids on NASA’s risk list of December 24, 2026. The Dark Energy Camera sits on the 4-meter Blanco telescope at Cerro Tololo in Chile (station W84). Its pictures are kept in the Astro Data Archive of NSF NOIRLab. We used pictures that were public on December 24, 2026.

**Which pictures.** For each asteroid we drew 500 random orbits that fit the observations and laid them over the whole log of the camera. A picture counts if the asteroid could be in it, bright enough and not smeared too thin. This gave 196 asteroids and 523 pictures. The pictures that hold the places we measured were taken between August 2019 and September 2026.

**Reading them.** The camera has many chips. We fetched only the chip that was needed, through the archive’s cut-out service. The position of each picture on the sky comes from Gaia stars.

# 3. Method

**Finding.** The asteroid must lie on or near a line that its orbit allows. We searched along this line with a filter shaped like the trail that the asteroid would leave during the exposure. Three kinds of evidence count:

- **Moving:** the same orbit fits dots or trails in two or more pictures (60 asteroids).
- **Line:** a streak of the right length and direction (37 asteroids).
- **Gone:** a dot that is missing in a picture of the same spot from another night (15 asteroids).

For each place we fitted position, brightness and, where it applies, the streak. We measured 270 places of the 112 asteroids and used 264. Three were dropped because something is there on another night, one for lying at the very edge of a chip, one for a faint star and one because it does not fit the orbit. The median of the quoted position errors is 0.26 arcseconds. The places range from magnitude 16.5 to 24.8. Twenty-five of the places we used are fainter than 3.5 times the noise, the faintest at 2.1. All of them belong to asteroids that we also see in another picture. (The released table has 13 more places, of the two asteroids that had already been published from the same nights.)

**Two orbit calculations.** The first starts from JPL’s orbit and its errors and adds our places. The second is our own fit to all sightings that the Minor Planet Center (MPC) has published, plus ours. We ran it for 18 asteroids: every one for which the first put an impact at more than 4.5 times our error, and some others. Their entries number 204. Both follow the asteroid with the pull of the Sun, the planets, the Moon and Pluto (JPL ephemeris DE440), the Sun’s relativity and the Earth’s flattening.

**Possible impacts.** Sentry lists each possible impact separately, and several can fall on the same day. For each one there is an orbit that hits. We compare that orbit with the orbit that our places allow, along the quantity that decides the date, which is mostly the size of the orbit. The distance between them, in units of our own error, is the measure we trust. An impact *looks ruled out* only if this distance is at least 5 with the first calculation and at least 4 with the second. Those we call *probably ruled out* reach 5 or more in the first but only 3 to 4 in the second. All others *stay*, also those without a second calculation, and those that NASA itself puts 5 or more of its own errors away.

We could not always compute the orbit that hits. We then took it to lie on either side of NASA’s best orbit, at 0.72 to 1.02 times the distance that NASA quotes, and used the place nearest to our result. Of the 69 impacts that look ruled out, 24 rest on a computed hitting orbit and 45 on this substitute. All 45 belong to 2021 VB. We tested the substitute afterwards. The 63 hitting orbits that we did compute lie at 0.69 to 1.03 times NASA’s distance. With a range of 0.65 to 1.05 all 45 still look ruled out, but two of the seven that we call probably ruled out would stay: the one of 2024 GO and one of the two of 2024 RW13.

We worked out impacts only for the 68 asteroids whose orbit our places made at least 1.2 times sharper. For the other 44 all entries stay.

We do not print impact odds of our own. In tests they were off by a factor of 3 to 4, and sometimes much more.

# 4. Checks and false alarms

**Wrong places.** We ran the same search for 184 of the asteroids at places where they could not be. Not one of these tries gave a match in two or more pictures. At the right places the same automatic search gave such a match for 78. Our list is stricter: after all checks 60 count as moving. (The 0 and the 78 come from the survey’s working notes, not from the released tables.) This test speaks for matches in several pictures. It says much less about a single dot or streak.

**Another night.** A star stays put and an asteroid does not. We looked at 125 of the 270 places in pictures of another night. At 102 the spot was empty, at 20 the answer was unclear, and at 3 something was there. Those 3 are not used. The other 145 places were not checked this way.

**Another measurer.** Craig Vander Galien sent five of the 112 asteroids to the MPC on December 15 and 16, 2026, before our survey started (Zenodo record 25270138). These are 2021 LL6, 2021 XC2, 2023 TQ3, 2023 XT20 and 2024 GO. The credit for reporting them first is his. We found all five before reading his list. In 10 pictures that both of us measured, the places agree within 0.4 arcseconds. A search of SkyDex, an open index of space finds, for all 112 names showed overlap with his entry only. (Source: the survey’s working notes.)

**Traps we met.**

- A picture from a sequence whose sightings are already published is not a new place. Two finds were dropped for this reason before the count of 112.
- Within 35 pixels of the edge of a chip a position is off by some tenths of an arcsecond, and within 12 pixels it is useless.
- A faint star can lie under the asteroid, as at one place of 2024 CZ3. A picture from another night shows it.
- The two orbit calculations can disagree. Then nothing counts as ruled out.
- A measured streak tends to be a little short, typically by 1 percent, and in a quarter of the cases by more than 3 percent.
- 2021 XK3 has only one good picture. It counts as a line, not as moving.

# 5. Results

Of the 196 asteroids, 112 were found, 48 left something faint that we do not count, 34 did not show up, and 2 had already been published from the same telescope and nights. The 112 asteroids appear in 264 pictures: 50 in one, 23 in two and 39 in three or more.

Table: **Table 1.** The 7 asteroids with possible impacts that look ruled out. Sizes and odds are NASA’s, as of December 24, 2026. NASA’s odds are for all listed impacts of the asteroid together, before our places.

| Asteroid | Size (m) | NASA’s entries | Look ruled out | Probably out | Stay | NASA’s odds | Pictures | Found as |
|:-------------|------:|--------:|--------:|---------:|-----:|------------------:|--------:|:---------|
| 2021 VB | 23 | 59 | 59 | 0 | 0 | 1 in 36,000 | 8 | moving |
| 2023 FX13 | 26 | 13 | 4 | 0 | 9 | 1 in 56,000 | 5 | moving |
| 2021 XK3 | 12 | 4 | 2 | 0 | 2 | 1 in 770,000 | 1 | line |
| 2022 RJ2 | 14 | 4 | 1 | 0 | 3 | 1 in 1.5 million | 4 | moving |
| 2023 XM14 | 68 | 1 | 1 | 0 | 0 | 1 in 5.6 million | 2 | moving |
| 2024 CZ3 | 35 | 3 | 1 | 0 | 2 | 1 in 770,000 | 3 | moving |
| 2025 KJ | 11 | 7 | 1 | 0 | 6 | 1 in 590,000 | 5 | moving |

For 59 of them our earliest picture is older than the discovery (Figure 1, Table 2). The median lead is 51.9 hours, and 50 of the 59 lead by more than a day. The longest lead is 5,216.5 hours. “Before discovery” does not by itself mean that nobody had a sighting from that time. Table 2 therefore gives the gap to the nearest published sighting. For 4 of the 59 it is under one hour. Five of the 59 were reported first by Vander Galien.

![**Figure 1.** How long before their discovery the 59 asteroids appear in the pictures.](../../figures/Figure%201%20before%20discovery.png){width=75%}

Our places made the orbits sharper by a median factor of 1.25 and at most 9.7 (Figure 2). The gain is at least 1.2 for 68 asteroids and at least 5 for 5.

![**Figure 2.** How much sharper the orbits of the 112 asteroids became.](../../figures/Figure%202%20sharper%20orbits.png){width=75%}

# 6. What changes for the risk dates

The 68 asteroids for which we worked out impacts have 1,052 entries on NASA’s list. The other 44 have 745 more. Of all 1,797, we judge that 69 look ruled out, 7 are probably ruled out and 1,721 stay. Nothing changes on any official list until NASA or ESA have their own look at measurements sent to the MPC.

![**Figure 3.** The two calculations for the 204 entries that have both. Each point is one possible impact. The lines mark the limits of 5 and 4. Values below 0.04 are drawn at 0.04.](../../figures/Figure%203%20two%20calculations.png){width=64%}

- **2021 VB** (23 m): all 59 listed impacts look ruled out. It appears in 8 pictures.
- **2023 XM14** (68 m): its only listed impact, October 30, 2105, looks ruled out, at 10.0 and 8.3 times our error. We found it as a faint dot in two pictures of October 4, 2023, about ten weeks before its discovery. The signal is 6.2 and 4.1 times the noise. A picture from another night shows nothing at the spot with the weaker signal. At the other one the answer is unclear. A second, independent measurement of both pictures is needed before anyone relies on them.
- **2023 FX13** (26 m): 4 of 13 look ruled out. This asteroid is not settled. A sharper orbit moves away from some dates and closer to others, and our two calculations disagree on which of two April dates, in 2071 or 2077, becomes likelier. NASA puts them at about 1 in 1.2 million and 1 in 64,000.
- **2021 XK3** (12 m): 2 of 4. **2024 CZ3** (35 m): 1 of 3. **2022 RJ2** (14 m): 1 of 4. **2025 KJ** (11 m): 1 of 7.
- **Probably ruled out:** the only listed impact of 2023 HM4 (May 7, 2118), 3 entries of 2023 KT2, 2 of 2024 RW13 and 1 of 2024 GO.
- **2024 RW13** (13 m) keeps its likeliest day, September 10, 2093. We have only one picture of it.

For 2022 RJ2 the gap to the nearest published sighting is only 63 seconds. On September 5, 2022, another telescope at Cerro Tololo (station 807) measured it just before the first of our three pictures of that night. The two are different pictures, so nothing counts twice. Carried forward by 63 seconds, the published place agrees with ours within 0.2 arcseconds in each direction.

# 7. Limits

- Every find is a candidate. No professional astronomer has reviewed the work yet.
- The same AI that searched also judged the pictures and computed the orbits. The two calculations share our measured places, so they cannot catch a wrong place.
- Our orbit model leaves out the pull of other asteroids and forces other than gravity. Over decades these can matter, above all for small bodies.
- Our own impact odds are unreliable, so we give none.
- Some results rest on one picture, 50 of the 112 finds among them. So do 2021 XK3’s impacts that look ruled out.
- Where the hitting orbit is a substitute (45 of the 69, all of 2021 VB), the verdict is weaker than a full solution would be.
- The search is not complete. An asteroid that we did not find may still be in the pictures.

The next steps are a second measurement of 2023 XM14, pictures from other archives for 2023 FX13 and 2024 RW13, and then, if Jason Peyton decides so, a report of the places to the MPC.

# 8. Data and code

Clofine Survey Data Release 1 goes with this paper. It is at [github.com/ogienet/clofine-survey](https://github.com/ogienet/clofine-survey) and holds the tables of the finds, the measured places, the verdicts, all 196 asteroids searched and NASA’s list as it stood, the figures, the text of this paper, and the programs. The programs include the orbit code, which runs by itself, and the functions of the search and of the verdicts, which were written for one running notebook and need that setting. The numbers of the results are printed by `paper/source/check_numbers.py` from the tables. The settings of the search, the test at wrong places, the test of the substitute orbits and the numbers under “Traps we met” come from the search itself. The comparison for 2022 RJ2 uses the sightings that the MPC lists. The licence is CC BY 4.0.

# 9. How AI was used

Jason Peyton, an amateur astronomer, started the Clofine Survey, asked for this search and set its goals. Claude, an AI model made by Anthropic, ran the search, looked at the pictures, did the measuring, wrote the programs, made the figures and drafted this text. No professional astronomer has reviewed the work yet, and it needs that review before anyone relies on it.

# Thanks

We thank the observing programs whose pictures we used. Their exposures are named in the table of places. We thank NASA/JPL for Sentry and the Small-Body Database, the Minor Planet Center and the observers who sent it their sightings, the Gaia team, and Craig Vander Galien, whose places we could compare with ours.

This research draws upon DECam data as distributed by the Astro Data Archive at NSF NOIRLab. NOIRLab is managed by the Association of Universities for Research in Astronomy (AURA) under a cooperative agreement with the U.S. National Science Foundation.

This project used data obtained with the Dark Energy Camera (DECam), which was constructed by the Dark Energy Survey (DES) collaboration. Funding for the DES Projects has been provided by the US Department of Energy, the US National Science Foundation, the Ministry of Science and Education of Spain, the Science and Technology Facilities Council of the United Kingdom, the Higher Education Funding Council for England, the National Center for Supercomputing Applications at the University of Illinois at Urbana-Champaign, the Kavli Institute for Cosmological Physics at the University of Chicago, Center for Cosmology and Astro-Particle Physics at the Ohio State University, the Mitchell Institute for Fundamental Physics and Astronomy at Texas A&M University, Financiadora de Estudos e Projetos, Fundação Carlos Chagas Filho de Amparo à Pesquisa do Estado do Rio de Janeiro, Conselho Nacional de Desenvolvimento Científico e Tecnológico and the Ministério da Ciência, Tecnologia e Inovação, the Deutsche Forschungsgemeinschaft and the Collaborating Institutions in the Dark Energy Survey. The Collaborating Institutions are Argonne National Laboratory, the University of California at Santa Cruz, the University of Cambridge, Centro de Investigaciones Enérgeticas, Medioambientales y Tecnológicas–Madrid, the University of Chicago, University College London, the DES-Brazil Consortium, the University of Edinburgh, the Eidgenössische Technische Hochschule (ETH) Zürich, Fermi National Accelerator Laboratory, the University of Illinois at Urbana-Champaign, the Institut de Ciències de l’Espai (IEEC/CSIC), the Institut de Física d’Altes Energies, Lawrence Berkeley National Laboratory, the Ludwig-Maximilians Universität München and the associated Excellence Cluster Universe, the University of Michigan, NSF NOIRLab, the University of Nottingham, the Ohio State University, the OzDES Membership Consortium, the University of Pennsylvania, the University of Portsmouth, SLAC National Accelerator Laboratory, Stanford University, the University of Sussex, and Texas A&M University.

Based on observations at NSF Cerro Tololo Inter-American Observatory, a program of NOIRLab, which is managed by the Association of Universities for Research in Astronomy (AURA) under a cooperative agreement with the U.S. National Science Foundation.

# References

- ESA NEOCC 2019, The power of precoveries. [neo.ssa.esa.int](https://neo.ssa.esa.int/-/the-power-of-precoveries)
- Kiker, K., Tellis, N., Moeyens, J., et al. 2023, The Asteroid Discovery, Analysis, and Mapping (ADAM) Precovery Service, Bulletin of the AAS, 55, 2. [baas.aas.org](https://baas.aas.org/pub/2023n2i105p41)
- Li, S., Geringer-Sameth, A., & Golovich, N. 2025, An automated probabilistic asteroid prediscovery pipeline. [arXiv:2510.07588](https://arxiv.org/abs/2510.07588)
- Saifollahi, T., Verdoes Kleijn, G., Williams, R., et al. 2023, Mining archival data from wide-field astronomical surveys in search of near-Earth objects. [arXiv:2303.03164](https://arxiv.org/abs/2303.03164)
- Solano, E., Rodrigo, C., Pulido, R., & Carry, B. 2013, Precovery of near-Earth asteroids by a citizen-science project of the Spanish Virtual Observatory. [arXiv:1302.5375](https://arxiv.org/abs/1302.5375)
- Vaduvescu, O., Curelaru, L., Popescu, M., Danila, B., & Ciobanu, D. 2020, Dozens of virtual impactor orbits eliminated by the EURONEAR VIMP DECam data mining project. [arXiv:2009.00807](https://arxiv.org/abs/2009.00807)

# Appendix: found before discovery

Table: **Table 2.** The 59 asteroids found in pictures from before their discovery. All are candidates. A star marks the five that Craig Vander Galien reported first. “Found as” is explained in Section 3. “Hours before” counts from our earliest picture to the discovery, and “Hours to published” from our pictures to the nearest published sighting. “Sharper” is how many times sharper the orbit became, and “Ruled out” the number of impacts that look ruled out.

| Asteroid | Found as | Size (m) | Pictures | Discovered | Hours before | Hours to published | Sharper | Ruled out |
|:--|:--|--:|--:|:--|--:|--:|--:|--:|
| 2019 SC | moving | 12 | 5 | 2019-09-18 | 555.2 | 52.2 | 1.3 | – |
| 2019 TA | line | 4.3 | 1 | 2019-10-01 | 29.2 | 29.2 | 1.2 | – |
| 2019 TF1 | line | 11 | 1 | 2019-10-03 | 25.8 | 25.8 | 2.3 | – |
| 2019 TX | line | 6.3 | 1 | 2019-10-03 | 76.6 | 76.6 | 1.8 | – |
| 2019 YA3 | gone | 17 | 1 | 2019-12-24 | 338.0 | 237.4 | 2.2 | – |
| 2020 FD | moving | 9.9 | 5 | 2020-03-16 | 28.4 | 5.8 | 1.5 | – |
| 2020 VA5 | line | 12 | 1 | 2020-11-14 | 27.0 | 20.3 | 1.1 | – |
| 2020 XX3 | moving | 6.8 | 2 | 2020-12-10 | 409.6 | 409.6 | 1.1 | – |
| 2021 CC7 | moving | 3.9 | 4 | 2021-02-12 | 252.2 | 204.3 | 1.8 | – |
| 2021 CF1 | line | 21 | 1 | 2021-02-05 | 48.0 | 48.0 | 1.7 | – |
| 2021 DR | line | 9.5 | 1 | 2021-02-18 | 51.9 | 27.0 | 1.0 | – |
| 2021 EO2 | moving | 9.2 | 2 | 2021-03-07 | 313.7 | 18.3 | 2.1 | – |
| 2021 EW1 | line | 7.6 | 1 | 2021-03-07 | 28.3 | 28.3 | 1.6 | – |
| 2021 GG1 | gone | 16 | 1 | 2021-04-04 | 239.9 | 239.9 | 1.3 | – |
| 2021 LL6\* | moving | 15 | 3 | 2021-06-13 | 173.0 | 2.8 | 1.5 | – |
| 2021 RL14 | moving | 11 | 4 | 2021-09-13 | 2.3 | 1.0 | 1.5 | – |
| 2021 ST | gone | 22 | 1 | 2021-09-24 | 197.9 | 197.9 | 1.0 | – |
| 2021 US1 | moving | 9.7 | 4 | 2021-10-26 | 286.5 | 217.5 | 1.9 | – |
| 2021 XC2\* | gone | 3.8 | 2 | 2021-12-03 | 47.9 | 47.8 | 1.5 | – |
| 2021 XK3 | line | 12 | 1 | 2021-12-05 | 24.1 | 24.1 | 2.3 | 2 |
| 2022 RJ2 | moving | 14 | 4 | 2022-09-03 | 125.7 | 0.0 | 1.9 | 1 |
| 2022 SJ28 | moving | 19 | 4 | 2022-09-28 | 676.2 | 245.3 | 5.5 | – |
| 2023 HM4 | moving | 9.9 | 4 | 2023-04-23 | 5216.5 | 42.2 | 3.1 | – |
| 2023 HY | moving | 7.3 | 4 | 2023-04-16 | 26.2 | 22.0 | 1.1 | – |
| 2023 JK4 | line | 33 | 1 | 2023-05-13 | 27.4 | 2.6 | 1.5 | – |
| 2023 KT2 | line | 8.1 | 1 | 2023-05-22 | 72.9 | 72.9 | 1.9 | – |
| 2023 LE2 | moving | 3.3 | 2 | 2023-06-15 | 4.4 | 1.2 | 1.1 | – |
| 2023 NQ1 | line | 81 | 1 | 2023-07-14 | 26.3 | 26.3 | 1.3 | – |
| 2023 QJ5 | moving | 13 | 3 | 2023-08-23 | 43.9 | 43.8 | 2.4 | – |
| 2023 TQ3\* | moving | 26 | 2 | 2023-10-08 | 100.8 | 29.4 | 1.1 | – |
| 2023 VF4 | moving | 23 | 2 | 2023-11-08 | 0.9 | 0.9 | 1.0 | – |
| 2023 VV1 | moving | 5.5 | 2 | 2023-11-05 | 363.2 | 48.5 | 1.4 | – |
| 2023 VZ | moving | 14 | 2 | 2023-11-03 | 28.6 | 28.5 | 1.2 | – |
| 2023 XE3 | moving | 11 | 3 | 2023-12-06 | 97.5 | 74.6 | 1.3 | – |
| 2023 XM14 | moving | 68 | 2 | 2023-12-14 | 1705.9 | 1703.5 | 5.7 | 1 |
| 2023 XT20\* | moving | 24 | 3 | 2023-12-04 | 25.7 | 1.3 | 1.1 | – |
| 2024 AL3 | gone | 62 | 1 | 2024-01-10 | 234.1 | 234.1 | 1.2 | – |
| 2024 AM | line | 9.4 | 1 | 2024-01-03 | 25.1 | 25.1 | 1.1 | – |
| 2024 EH | gone | 12 | 1 | 2024-03-02 | 0.6 | 0.6 | 1.0 | – |
| 2024 GO\* | moving | 17 | 2 | 2024-04-04 | 25.7 | 25.7 | 8.6 | – |
| 2024 QL1 | moving | 11 | 2 | 2024-08-28 | 42.7 | 6.0 | 1.2 | – |
| 2024 RA16 | gone | 5.8 | 1 | 2024-09-04 | 244.8 | 244.8 | 2.2 | – |
| 2024 RG7 | line | 41 | 1 | 2024-09-06 | 265.5 | 265.5 | 1.2 | – |
| 2024 RN2 | line | 11 | 1 | 2024-09-04 | 4.8 | 4.8 | 1.1 | – |
| 2024 RQ10 | line | 9.2 | 1 | 2024-09-09 | 76.7 | 76.7 | 1.3 | – |
| 2024 SQ | line | 23 | 1 | 2024-09-24 | 1.6 | 1.6 | 1.1 | – |
| 2024 YP | moving | 13 | 6 | 2024-12-20 | 25.9 | 0.6 | 4.1 | – |
| 2025 DM2 | moving | 11 | 6 | 2025-02-20 | 99.1 | 2.6 | 2.0 | – |
| 2025 HL1 | line | 10 | 1 | 2025-04-21 | 97.3 | 97.3 | 1.5 | – |
| 2025 KJ | moving | 11 | 5 | 2025-05-19 | 50.6 | 23.5 | 2.2 | 1 |
| 2025 SK22 | line | 18 | 1 | 2025-09-29 | 7.6 | 7.6 | 1.8 | – |
| 2025 WQ8 | line | 16 | 1 | 2025-11-28 | 103.5 | 51.8 | 1.3 | – |
| 2026 DD7 | line | 9.5 | 1 | 2026-02-23 | 2.6 | 2.6 | 1.1 | – |
| 2026 GD | moving | 16 | 3 | 2026-04-06 | 478.7 | 239.0 | 1.0 | – |
| 2026 HK1 | gone | 3.9 | 1 | 2026-04-18 | 52.2 | 52.2 | 1.0 | – |
| 2026 HU2 | moving | 51 | 4 | 2026-04-21 | 101.2 | 29.2 | 2.9 | – |
| 2026 JW2 | moving | 5 | 2 | 2026-05-12 | 3.8 | 3.7 | 1.1 | – |
| 2026 KA | line | 18 | 1 | 2026-05-16 | 28.7 | 19.7 | 1.0 | – |
| 2026 RW3 | line | 10 | 1 | 2026-09-08 | 65.1 | 65.1 | 1.1 | – |