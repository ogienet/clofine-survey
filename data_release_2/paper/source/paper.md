# Abstract

We looked for faint nebulas in the pictures of the Northern Sky Narrowband Survey, above all in the green light of doubly ionized oxygen. We tested the glows with public spectra of other targets in the same patch of sky, taken by DESI and the Sloan Digital Sky Survey. Where gas glows, its lines are left over in them. We list 19 glows. Stefan Ziegenbalg, who took the pictures, had eight of them, the most striking one included, on his own list of uncataloged nebulas since 2024 and 2025. We had overlooked that list in versions 1 and 2 of this paper. The credit for finding these eight is his. We did not find the other eleven in any list we searched. Fifteen of the 19 show in the pictures and in the spectra. For two more the spectra give a hint, and two rest on the pictures alone. The most striking one is a trail. It starts at GD 300, a hot subdwarf star that crosses the sky at 342 km/s, and runs about 13 arcminutes back along the way the star came. We think it is gas that the star ionized in passing. Dupree and Raymond described such “fossil Strömgren trails” in 1983. Six bright round patches in the oxygen pictures left nothing in the spectra and are false. Hendrik also found two of the 19 independently, the trail and the glow around the white dwarf KUV 03459+0037, and posted them on the same night. All 19 glows are candidates. We cannot tell which are interstellar gas and which are old nebulas thrown off by their stars. An AI model ran the search and drafted this paper, and no professional astronomer has reviewed the work yet.

# 1. Why it matters

Some small stars are far hotter than the Sun: young white dwarfs and hot subdwarfs. Their ultraviolet light strips electrons from the gas around them, and the gas glows. Sometimes the star threw this gas off itself. Then the glow is a planetary nebula. Sometimes the star only passes through a cloud and lights it up. Examples of this second kind are the nebulas of PHL 932, PG 0108+101 and PG 0109+111 (Frew et al. 2010), Fr 2-30 (Bond et al. 2023) and K 1-6 (Merc et al. 2026). Such glows show how much hard ultraviolet light the stars give off and what the thin gas between the stars is like.

Most of them are very faint, and many were found by amateurs. In 2025 Stefan Ziegenbalg published pictures of the whole northern sky in the light of oxygen, hydrogen and sulfur, the Northern Sky Narrowband Survey (NSNS). His own first results include an oxygen arc 17 degrees long in Gemini, and he keeps a list of the uncataloged nebulas in his pictures (Ziegenbalg 2026). Others have since found nebulas in his pictures, among them Manuel et al. (2026) and Sainty et al. (2026).

Reading nebulas from spectra of other targets is not new either. Hewett et al. (2003) found the largest known planetary nebula in this way, and Yuan and Liu (2013) searched the Sloan spectra for faint ones. Josh Ludan measured the oxygen light around 1,163 hot stars in the NSNS pictures and confirmed five glows with DESI and Sloan spectra. He posted this on December 23, 2026 (Ludan 2026). A day later Craig Vander Galien posted two more glows from DESI spectra (Vander Galien 2026). Our work is one more search of this kind.

# 2. Pictures and spectra

**Pictures.** We used the NSNS pictures (data release 0.2) in the [O III] line at 5007 Å, in Hα and in the [S II] lines. They cover the sky north of declination −16°. We worked at 52 arcseconds a pixel and took the stars out. Brightness is given in rayleighs. One rayleigh in the 5007 Å line is 7.4 × 10^−18^ erg s^−1^ cm^−2^ arcsec^−2^, or 29.1 magnitudes per square arcsecond on the scale used for planetary nebulas. Our glows peak between 0.3 and 1.5 rayleighs in the pictures.

**Spectra.** DESI (Data Release 1) and the Sloan Digital Sky Survey (Data Release 17) took spectra of galaxies, stars and quasars through thousands of small fibers. We fetched those near each glow through the SPARCL service of NSF NOIRLab. The object in the fiber does not matter to us. We take out its light and measure what is left at the wavelength of each line.

# 3. Method

**Finding.** We searched in two ways. First, a program marked patches of oxygen light a few arcminutes to a degree wide all over the NSNS pictures and left out stars, galaxies and known nebulas. Second, we measured the oxygen light around 6,177 known hot stars: 1,520 white dwarfs above 35,000 K (Gentile Fusillo et al. 2021) and 4,657 hot subdwarfs (Culpan et al. 2022). We did the same for 7,746 blue stars of the Gaia satellite from the second list. We looked at the best ones by eye. For 1,041 patches we asked for spectra, and 576 had some.

**Testing.** For each promising glow we first fitted a simple shape to the picture: a smooth hill with an oval outline. We then asked how high a hill of just this shape stands in the spectra. The fit has one constant for each survey, a slope across the field and the height of the hill. The height is the brightness of the line at the peak of the glow. A glow counts as seen in the spectra if this height is at least 4.5 times its error and at least 10 spectra lie in the bright half of the glow.

**False alarms.** We ran the same test at 99 random places with six shapes each. Of the 587 tests that had enough spectra, the highest reached 3.0 times its error in the 5007 Å line (Figure 3b). The results scatter 1.17 times as much as the errors say. In Hα and [N II] they scatter almost twice as much, because stars and galaxies have these lines themselves. Errors of those lines should be read as twice as large.

**The second oxygen line.** Nature fixes the ratio of the two oxygen lines at 4959 and 5007 Å to 1 : 2.98 (Storey & Zeippen 2000). That is 0.336. Our 15 glows together give 0.35 ± 0.03, as expected.

**Beware of round patches.** Six patches, 5 to 15 arcminutes wide and 0.8 to 1.3 rayleighs bright in the oxygen picture, leave nothing in the spectra (Figure 3a, Table A2). One of them lies 3 arcminutes from a hot white dwarf, WDJ170508.82+212019.29. So a hot star nearby proves little. They may be reflections in the camera. A small round patch in one set of oxygen pictures should not be called a nebula before other data show it, too.

![**Figure 1.** The trail behind GD 300. (a) Oxygen light in the NSNS picture. The circle marks the star, the arrow its motion, the dashed line the way it came. North is up, east is left. (b) The 5007 Å line in DESI and Sloan spectra of other targets, averaged in cells of 5 arcminutes. (c) The same along the way of the star. (d) Mean spectrum of the trail minus its surroundings. Picture data of (a): NSNS, Stefan Ziegenbalg, CC BY-NC-SA 4.0.](../../figures/Figure%201%20trail%20of%20GD%20300.png){width=100%}

# 4. A trail behind GD 300

GD 300 is a hot subdwarf of type He-sdO with a temperature of about 50,400 K (Culpan et al. 2022). Gaia puts it 587 parsecs away. It moves 0.123 arcseconds a year, which is 342 km/s across the sky.

The NSNS picture shows a band of oxygen light that starts at the star and runs to the northeast. The star moves to the southwest. The spectra show the same band (Figure 1). Along the way of the star the 5007 Å line has 1.41 ± 0.12, 1.15 ± 0.14 and 1.08 ± 0.15 rayleighs at 0 to 5, 5 to 10 and 10 to 15 arcminutes behind the star. At 15 to 20 arcminutes it has 0.17 ± 0.14. Light also reaches up to 5 arcminutes ahead of the star (0.55 ± 0.13), as it should if the glowing strip is about 8 arcminutes wide. At 5 to 10 arcminutes ahead there is none (0.06 ± 0.15).

We then left the direction free. The best trail runs toward position angle 36° to 37°, with an error of 3°. The way back of the star is at 37.6°. The trail is 13 ± 2 arcminutes long and 7 to 9 arcminutes wide, which is 2.2 by about 1.3 parsecs. (Table 1 gives the size of a plain oval fitted to the picture, which is larger.) The star needed 6,300 years for this length. In the mean of 42 spectra from the trail we also see 4959 Å, and more weakly Hα, Hβ, [O II] and [S II]. The gas moves at −10.5 ± 2.9 km/s along our line of sight, as slow as ordinary interstellar gas.

A star that moves fast through thin gas ionizes it and is gone before the gas has recovered. Dupree and Raymond (1983) proposed that hot white dwarfs leave such “fossil Strömgren trails”, and McCullough and Benjamin (2001) argued that some should be visible. Could GD 300 have done it? If it shines like a black body and has half the mass of the Sun, it gives off about 6 × 10^45^ ionizing photons a second. The faint Hα light means very roughly 0.8 atoms per cubic centimeter. In 6,300 years the star gave off some 15 times more ionizing photons than the trail has atoms. At this density doubly ionized oxygen needs about 15,000 years to recombine (Nahar 1999), so the trail should still glow. That it ends after 13 arcminutes may mean that the star entered this patch of gas about 6,000 years ago.

The width is harder to explain. Only 3 percent of the photons of such a black body are hard enough to make doubly ionized oxygen. Still, if nothing else absorbed them, they could do so out to about 3 parsecs on each side of the way, and the glow is only 1.3 parsecs wide in all. The star may give off fewer hard photons than a black body, or the gas may be patchy. Hydrogen should be ionized in a strip about 5 parsecs, or half a degree, wide. Our data are too noisy to show whether it is.

It is not the first trail of its kind. Frew et al. (2010) saw a tail of hydrogen light 18 arcminutes long behind the hot subdwarf PHL 932, opposite to its motion, and explained it in the same way. Two planetary nebulas have trails, too: HFG1 (Boumis et al. 2009) and the one of Sainty et al. (2026). The trail of GD 300 is the first of a hot subdwarf that we know of in the light of doubly ionized oxygen. Its star is also much faster than PHL 932. Ziegenbalg (2026) listed the glow in October 2024 and named GD 300 as its possible source, although the star is not in its center. Hendrik (2026) found the trail at the same time as we did (Section 7).

Such trails seem to be rare, or rarely bright enough. We looked for the 5007 Å line behind 125 fast blue stars, most of them moving at 100 to 250 km/s across the sky. The strip was 20 arcminutes long and 8 wide. Only GD 300 has a clear trail. Two others show light because they stand in round nebulas that were known before, NGC 6210 and Fr 2-10. For 121 of the 125 we can exclude a trail as bright as that of GD 300.

![**Figure 2.** The 19 glows in the oxygen pictures of the NSNS. Each picture has its own scale. Picture data: NSNS, Stefan Ziegenbalg, CC BY-NC-SA 4.0.](../../figures/Figure%202%20the%20nineteen%20glows.png){width=100%}

# 5. The other glows

Table 1 lists the glows and Table 2 the stars that may light them. Figure 2 shows them all. In the mean spectrum of the 15 glows that show in the spectra, the lines of a thin, hot gas stand out: [O II], Hβ, [O III], Hα, [N II] and [S II] (Figure 4a).

Table: **Table 1.** The glows. Ziegenbalg (2026) had listed eight of them before us: N1 (his O163.8), N2 (O179.5), N3 (O187.1), N4 (O092.7), N10 (O110.1), N12 (H130.9), N16 (O204.5) and N18 (O084.4). Hendrik (2026) found N1 and N3 independently. Places are the centers, for J2000. Size is the full width at half height. “Picture” is the peak in the NSNS picture and “5007 Å” and “4959 Å” the height of the same shape in the spectra, all in rayleighs. “Spectra” counts those in the bright half of the glow. Errors are as fitted. For the real scatter multiply them by 1.2 (5007 Å) and 1.3 (4959 Å).

@TABLE1@

Table: **Table 2.** The stars. The angle is that between the motion of the star and the direction from the star to the glow: 0° is ahead, 180° behind. Distances are from Gaia parallaxes.

@TABLE2@

Some of them deserve a word.

- **N14, a second trail?** PG 0823+546 is another fast hot subdwarf, at 245 km/s. A wide, weak glow lies behind it. With the direction left free, the spectra put it toward position angle 315° ± 15°. The way back of the star is at 308°. The glow is broad and faint. In the search with a narrow strip described above, it gives only 0.17 ± 0.09 rayleighs. So we are not sure that it is a trail.
- **N8, a hidden hot star.** The star at the center is orange, of type K4, and turns once a day. Such a star cannot ionize oxygen. But it is bright in the ultraviolet pictures of the GALEX satellite, so a hot companion probably hides beside it. A small class of such pairs is known, named after the nebula Abell 35 (Bhattacharjee et al. 2026; Werner et al. 2020).
- **N5, a halo.** The glow surrounds Pa 156, a possible planetary nebula 5 arcminutes wide, and is about seven times as wide.
- **N6.** Rauch (1999) looked for hydrogen light around PG 2131+066 and found none. This fits. We see the glow in oxygen, and hardly in Hα.
- **N7.** Here hydrogen (4.2 rayleighs) is brighter than oxygen (0.6). The star has only 45,000 K. The glow lies half a degree from the Cat’s Eye Nebula, NGC 6543, but we see no link.
- **N4, N9 and N10.** The stars are 14, 14 and 9 arcminutes from the centers, outside the bright half of the glow. The link between star and glow is a guess.
- **N16 to N19.** N16 has only six spectra in its bright half. N19 reaches only 3.7 times its error. For N17 and N18 there are no useful spectra at all. They are wider than the six false patches, but they could still be false.

![**Figure 3.** The test. (a) Peak of each glow in the picture against the height of the same shape in the spectra. (b) That height in units of its error for our finds, for known nebulas, for false glows and for random places. The gray band spans −3 to 3.](../../figures/Figure%203%20pictures%20against%20spectra.png){width=100%}

# 6. What they may be

**Hot stars do stand in glows.** Of 430 white dwarfs hotter than 50,000 K, 35 (8.1 percent) stand in oxygen light of more than 5 times the noise. Of 4,505 hot subdwarfs 86 (1.9 percent) do, and of 4,371 random places 45 (1.0 percent). These numbers include known nebulas.

**Where the glows lie.** A nebula thrown off by a star should start out centered on it. Of the 18 stars with a measured motion, 7 have their glow within 20° of straight behind them (Figure 4b). Chance would give 2. The odds for 7 or more are about 1 in 460. We do not count this as proof. For N10 and N11 we picked the star with the motion in mind. Without them it is 5 of 16, with odds of 1 in 39. A test that does not depend on the choice of 20° (the V test) gives odds of 1 in 60 for all 18 and only 1 in 17 without these two. If the lag is real, the stars may have lit up the gas in passing. But the stars of N7, N10 and N11 would have needed some 30,000 to 200,000 years to get from the centers of their glows to where they are now. Doubly ionized oxygen lasts that long only in very thin gas. Old planetary nebulas can be held back by the gas around them and trail their stars, too.

**Size.** With the Gaia distances the glows are 2 to 21 parsecs long. The larger ones would be huge for planetary nebulas. We think that most of the glows are interstellar gas. A glow around a very hot white dwarf can still be an old planetary nebula. Its speed and make-up would have to be measured.

![**Figure 4.** (a) Mean spectrum of the 15 glows with spectra, minus their surroundings. (b) Angle between the motion of each star and the direction to its glow. Dark: within 20° of straight behind.](../../figures/Figure%204%20mean%20spectrum%20and%20directions.png){width=100%}

# 7. Who was first

**Eight of our glows were on Stefan Ziegenbalg’s list.** Besides his pictures, he publishes a list of the nebulas in them that he found in no catalog (Ziegenbalg 2026). We had not compared our glows with it before versions 1 and 2. It holds eight of the 19. He entered N1 and N12 on October 24, 2024, and N2, N3, N4, N10, N16 and N18 on May 22, 2025. For N1 he names GD 300 as a possible source, for N3 the white dwarf KUV 03459+0037, for N16 the white dwarf UCAC4 524-042847 and for N18 the hot subdwarf GALEX J19244+5305. These are the stars that we name, too. N12 is a filament of hydrogen light on his list, and we saw oxygen light in the same place. N4 is part of a larger glow on his list. So he found these eight first. What we add are the spectra and, for N1, the direction, the length and the speed that make it a trail. We should have made this comparison before we published.

Our search found many known nebulas again. We measured ten of them in the same way (Table 3). The credit for them belongs to those named there. One lesson is worth telling. LB 2 was on our own list until a last web search. Peter Goodhew had photographed its nebula for more than 100 hours in April and May 2026 and shows it on his website. The star is in the HASH database, but the nebula was in no list that we had.

Two of the eight were found twice more in one night. On December 27, 2026, at 7:28 UT, within minutes of the first version of this paper, an entry by Hendrik appeared on SkyDex (Hendrik 2026). It holds the trail of GD 300 and the glow around KUV 03459+0037. He had found both on his own, in the same pictures, and had tested them with Sloan spectra of other targets as we did. He sees the 5007 Å line of the trail at 8.3 times its error, and we see it at 12.7 times with the DESI spectra added. He gives the glow around KUV 03459+0037 a width of about 20 arcminutes. Ours is 23 by 20. He gives the trail a length of about 22 arcminutes, and we can follow it for 13 in the spectra. That two people came upon the same trail on their own makes it more likely to be real.

We also compared our glows with the HASH database of planetary nebulas (Parker et al. 2016), the lists of planetarynebulae.net, catalogs of emission regions, supernova remnants and galaxies, and the open index SkyDex (December 27, 2026). HASH has entries for six of our stars, none of them with a nebula. It lists KUV 03459+0037, PG 2131+066 and FBS 1215+628 as white dwarfs. PG 0823+546 and PG 1123+189 are candidates there, from a list of about 200 hot stars in the thesis of Frew (2008), and so is the star of N11 (HASH 33889), all without a real size. Pa 156, inside N5, was named above.

Table: **Table 3.** Known nebulas, measured in the same way. Brightness is in rayleighs.

@TABLE3@

# 8. Limits

- Every glow is a candidate. No professional astronomer has reviewed the work yet.
- SIMBAD, the main index of the literature on stars, was out of service while we worked. Amateurs often show new nebulas only as pictures on the web. So more of our glows may be known to someone.
- The brightness of the NSNS pictures is good to a factor of about two. The shapes are at the limit of what the pictures show.
- The stars are our best guess. For most glows no test proves that the star lights the gas.
- Two types in Table 2 (N5 and N11) come from our own look at DESI spectra. The temperatures of N12 and N19 come from colors and are uncertain.
- N17 and N18 rest on the pictures alone, and N16 and N19 nearly so.
- The search is not complete. The fine pictures of the NSNS still wait for a systematic look.

The best next step is a deep picture with a small telescope and an oxygen filter. The trail of GD 300 needs many hours. The brightest targets are N2, N3 and N18.

# 9. Data and code

Clofine Survey Data Release 2 goes with this paper. It is at [github.com/ogienet/clofine-survey](https://github.com/ogienet/clofine-survey) and holds the tables of the glows, the known nebulas, the false glows, the fitted shapes, the random places and the 125 fast stars, the figures, the text of this paper, and the programs. `check_numbers.py` computes the numbers of the results from the tables. The spectra are public and can be fetched with the programs. The numbers on GD 300 in Section 4 and the free direction of N14 come from the search itself. Our text, tables and programs are under the licence CC BY 4.0. Figures 1a and 2 are made from NSNS pictures by Stefan Ziegenbalg and keep his licence, CC BY-NC-SA 4.0.

# 10. How AI was used

Jason Peyton, an amateur astronomer, started the Clofine Survey, asked for this search and set its goals. Claude, an AI model made by Anthropic, ran the search, looked at the pictures, did the measuring, wrote the programs, made the figures and drafted this text. No professional astronomer has reviewed the work yet, and it needs that review before anyone relies on it.

# Changes

**Version 4**, December 27, 2026: the sentences on how we overlooked his list say it more exactly (abstract, Section 7).

**Version 3**, December 27, 2026: Stefan Ziegenbalg gets the credit for eight of the 19 glows, which were on his list before our search (abstract, Sections 1, 4 and 7, Table 1). No number has changed.

**Version 2**, December 27, 2026: Hendrik gets credit for two of the 19 glows, which he found independently (abstract, Table 1, Sections 4 and 7). No number has changed.

# Thanks

We thank Stefan Ziegenbalg, whose survey made this work possible and who found eight of these glows before us, and the amateur astronomers who find and photograph faint nebulas. We thank Josh Ludan, Craig Vander Galien and Hendrik for sharing their own finds in the open.

The NSNS pictures were read as HiPS maps from the CDS, Strasbourg. This research has used the VizieR catalog access tool of the CDS, data from the ESA mission Gaia, processed by the Gaia Data Processing and Analysis Consortium (DPAC), and data of the NASA satellite GALEX.

This research uses services or data provided by the SPectra Analysis and Retrievable Catalog Lab (SPARCL) and the Astro Data Lab, which are both part of the Community Science and Data Center (CSDC) Program of NSF NOIRLab. NOIRLab is operated by the Association of Universities for Research in Astronomy (AURA), Inc. under a cooperative agreement with the U.S. National Science Foundation.

This research used data obtained with the Dark Energy Spectroscopic Instrument (DESI). DESI construction and operations is managed by the Lawrence Berkeley National Laboratory. This material is based upon work supported by the U.S. Department of Energy, Office of Science, Office of High-Energy Physics, under Contract No. DE-AC02-05CH11231, and by the National Energy Research Scientific Computing Center, a DOE Office of Science User Facility under the same contract. Additional support for DESI was provided by the U.S. National Science Foundation, Division of Astronomical Sciences under Contract No. AST-0950945 to the NSF’s National Optical-Infrared Astronomy Research Laboratory; the Science and Technology Facilities Council of the United Kingdom; the Gordon and Betty Moore Foundation; the Heising-Simons Foundation; the French Alternative Energies and Atomic Energy Commission; the National Council of Humanities, Science and Technology of Mexico; the Ministry of Science and Innovation of Spain, and by the DESI Member Institutions. The DESI collaboration is honored to be permitted to conduct scientific research on I’oligam Du’ag (Kitt Peak), a mountain with particular significance to the Tohono O’odham Nation.

Funding for the Sloan Digital Sky Survey IV has been provided by the Alfred P. Sloan Foundation, the U.S. Department of Energy Office of Science, and the Participating Institutions. SDSS acknowledges support and resources from the Center for High-Performance Computing at the University of Utah. The SDSS web site is www.sdss.org.

# References

- Abdurro’uf, Accetta, K., Aerts, C., et al. 2022, The Seventeenth Data Release of the Sloan Digital Sky Surveys, ApJS, 259, 35
- Bédard, A., Bergeron, P., Brassard, P., & Fontaine, G. 2020, On the Spectral Evolution of Hot White Dwarf Stars. I., ApJ, 901, 93
- Bhattacharjee, S., El-Badry, K., Fuller, J., et al. 2026, Thermally inflated accretors in post-mass transfer binaries: Abell 35 and its class revisited. [arXiv:2603.23756](https://arxiv.org/abs/2603.23756)
- Bond, H. E., Werner, K., Zeimann, G. R., & Talbot, J. 2023, Spectroscopic survey of faint planetary-nebula nuclei. II. The subdwarf O central star of Fr 2-30, MNRAS. [arXiv:2305.16247](https://arxiv.org/abs/2305.16247)
- Boumis, P., Meaburn, J., Lloyd, M., & Akras, S. 2009, A long trail behind the planetary nebula HFG1 (PK 136+05) and its precataclysmic binary central star V664 Cas, MNRAS. [arXiv:0903.2852](https://arxiv.org/abs/0903.2852)
- Culpan, R., Geier, S., Reindl, N., et al. 2022, The population of hot subdwarf stars studied with Gaia. IV., A&A, 662, A40
- DESI Collaboration, Abdul Karim, M., Adame, A. G., et al. 2025, Data Release 1 of the Dark Energy Spectroscopic Instrument. [arXiv:2503.14745](https://arxiv.org/abs/2503.14745)
- Dupree, A. K., & Raymond, J. C. 1983, White dwarfs and the interstellar medium, ApJ, 275, L71. [ADS](https://ui.adsabs.harvard.edu/abs/1983ApJ...275L..71D/abstract)
- Frew, D. J. 2008, Planetary Nebulae in the Solar Neighbourhood: Statistics, Distance Scale and Luminosity Function, PhD thesis, Macquarie University. [ADS](http://ui.adsabs.harvard.edu/abs/2008PhDT.......109F/abstract)
- Frew, D. J., Madsen, G. J., O’Toole, S. J., & Parker, Q. A. 2010, PHL 932: when is a planetary nebula not a planetary nebula?, PASA, 27, 203. [arXiv:0910.2078](https://arxiv.org/abs/0910.2078)
- Gaia Collaboration, Vallenari, A., Brown, A. G. A., et al. 2023, Gaia Data Release 3. Summary of the content and survey properties, A&A, 674, A1
- Gentile Fusillo, N. P., Tremblay, P.-E., Cukanovaite, E., et al. 2021, A catalogue of white dwarfs in Gaia EDR3, MNRAS, 508, 3877
- Gianninas, A., Bergeron, P., & Ruiz, M. T. 2011, A Spectroscopic Survey and Analysis of Bright, Hydrogen-rich White Dwarfs, ApJ, 743, 138
- Goodhew, P. 2026, LB 2. [imagingdeepspace.com](https://www.imagingdeepspace.com/lb2)
- Hendrik (Ginandstocks on SkyDex) 2026, Nebula around a fast, dusty star in Pavo, and gas or dust around eight more stars, SkyDex, December 27, 2026. [skydex.org](https://skydex.org/nine-nebulae-around-stars-hendrik)
- Hewett, P. C., Irwin, M. J., Skillman, E. D., et al. 2003, Serendipity and the SDSS: Discovery of the Largest Known Planetary Nebula on the Sky, ApJ. [arXiv:astro-ph/0311087](https://arxiv.org/abs/astro-ph/0311087)
- Kepler, S. O., Pelisoli, I., Koester, D., et al. 2016, New white dwarf stars in the Sloan Digital Sky Survey Data Release 12, MNRAS, 455, 3413
- Ludan, J. 2026, Five very hot stars in faint oxygen glows (PG 0046+078 and four more), SkyDex, December 23, 2026. [skydex.org](https://skydex.org/five-hot-stars-oxygen-glows)
- Manuel, J. A., Jones, D., Santander-García, M., & Reindl, N. 2026, Ancient ‘ghost’ planetary nebulae discovered with amateur telescopes, A&A. [arXiv:2604.20280](https://arxiv.org/abs/2604.20280)
- McCullough, P. R., & Benjamin, R. A. 2001, A Straight and Narrow Ionized Filament, AJ. [arXiv:astro-ph/0105370](https://arxiv.org/abs/astro-ph/0105370)
- Merc, J., Jones, D., Escorza, A., et al. 2026, K 1-6 is a photoionised ISM nebula shaped by a fast-moving hot white dwarf in a triple system. [arXiv:2607.12850](https://arxiv.org/abs/2607.12850)
- Nahar, S. N. 1999, Electron-Ion Recombination Rate Coefficients, Photoionization Cross Sections, and Ionization Fractions for Astrophysically Abundant Elements. II. Oxygen Ions, ApJS, 120, 131
- PaElPos J 0910.3+5930: Newly discovered evolved planetary nebula candidate in Ursa Major. [AstroBin](https://app.astrobin.com/i/wlvnla)
- Parker, Q. A., Bojičić, I. S., & Frew, D. J. 2016, HASH: the Hong Kong/AAO/Strasbourg Hα planetary nebula database, J. Phys. Conf. Ser., 728, 032008 (list as of August 2026, VizieR V/163)
- Rauch, T. 1999, Narrow-band imaging and a search for planetary nebulae, A&AS, 135, 487
- Reed, M., Kawaler, S. D., & O’Brien, M. S. 2000, PG 2131+066: A Test of Pre-White Dwarf Asteroseismology. [arXiv:astro-ph/0007427](https://arxiv.org/abs/astro-ph/0007427)
- Reindl, N., Islami, R., Werner, K., et al. 2023, The Bright Blue Side of the Night Sky: Spectroscopic Survey of Bright and Hot (Pre-)White Dwarfs, A&A. [arXiv:2307.03721](https://arxiv.org/abs/2307.03721)
- Reynolds, R. J. 1987, ApJ, 315, 234
- Reynolds, R. J., Chaudhary, V., Madsen, G. J., & Haffner, L. M. 2005, Unresolved Hα Enhancements at High Galactic Latitude in the WHAM Sky Survey Maps, AJ, 129, 927. [arXiv:astro-ph/0411120](https://arxiv.org/abs/astro-ph/0411120)
- Sainty, Y., et al. 2026, An Apparent 27′ Diameter Planetary Nebula with a 14′ Long Emission Trail. [arXiv:2612.34184](https://arxiv.org/abs/2612.34184)
- Storey, P. J., & Zeippen, C. J. 2000, Theoretical values for the [O III] 5007/4959 line-intensity ratio and homologous cases, MNRAS, 312, 813
- Vander Galien, C. 2026, Two oxygen glows near a white dwarf and V1084 Her, SkyDex, December 24, 2026. [skydex.org](https://skydex.org/two-oxygen-glows)
- Werner, K., Bagschik, K., Rauch, T., & Napiwotzki, R. 1997, A Search for Planetary Nebulae around Hot White Dwarfs, IAU Symposium 180, 393
- Werner, K., Reindl, N., Löbling, L., et al. 2020, An extremely hot white dwarf with a rapidly rotating K-type subgiant companion: UCAC2 46706450, A&A. [arXiv:2009.02968](https://arxiv.org/abs/2009.02968)
- Yuan, H., & Liu, X. 2013, Hunting for Extremely Faint Planetary Nebulae in the SDSS Spectroscopic Database, MNRAS. [arXiv:1308.5068](https://arxiv.org/abs/1308.5068)
- Ziegenbalg, S. 2026, Uncataloged objects (tables of Hα-bright and [O III]-bright regions, as of December 27, 2026). [simg.de/catalog](https://simg.de/catalog/)
- Ziegenbalg, S. 2025, Northern Sky Narrowband Survey DR0.2: First [O III] and [S II] Results, RNAAS, 9, 227. [doi:10.3847/2515-5172/adfec7](https://iopscience.iop.org/article/10.3847/2515-5172/adfec7)

# Appendix: other lines and false glows

Table: **Table A1.** Heights of the glows in other lines, in rayleighs, with errors as fitted. Double the errors of Hα and [N II] for the real scatter.

@TABLEA1@

Table: **Table A2.** Patches in the oxygen pictures that leave nothing in the spectra, in rayleighs.

@TABLEA2@
