# Clofine Survey, Data Release 1

Version 1, December 26, 2026. Jason Peyton, ORCID 0009-0000-3123-2144, ogiebo@gmail.com.

196 lost asteroids of NASA's impact-risk list were searched for in archival Dark Energy Camera pictures. **Every find is a candidate. No professional astronomer has reviewed any of it yet.** Nothing has been sent to the Minor Planet Center. An AI model, Claude by Anthropic, ran the search, wrote the programs and drafted the paper. Jason Peyton, an amateur astronomer, started the survey and set its goals.

*Looks ruled out* is our own estimate. Only NASA and ESA can take an impact off their lists.

## How to cite

- Paper: Peyton, J. 2026, [The Clofine Survey I: lost asteroids of the impact-risk list in archival Dark Energy Camera pictures](https://www.alphaxiv.org/abs/2612.clofine-survey-i-lost-asteroids-impact-risk-list), alphaXiv.
- Data: Peyton, J. 2026, Clofine Survey, Data Release 1. https://github.com/ogienet/clofine-survey

## What is in here

| Folder | Holds |
|---|---|
| `paper` | The paper as a PDF. `source` has its text, `check_numbers.py` (computes the numbers of the text from the tables) and `make_pdf.py` |
| `tables` | The five tables below |
| `figures` | The three figures of the paper |
| `code` | `orb.py`: orbits with the planets, places on the sky, brightness, orbit fit; it runs on its own once given the JPL ephemeris DE440. `functions.py`: the functions of the search. `verdicts.py`: how the orbits that hit were computed and the verdicts given. Both were written for one running notebook, expect its tables and do not run on their own. `figures.py`: the figures |

Angles are in degrees (J2000) unless the name says arcseconds. Times are UTC.

## Tables

**`finds.csv`**, 112 rows, one per asteroid found.

| Column | Meaning |
|---|---|
| `asteroid` | Official designation |
| `how_found` | `moving` (same orbit in two or more pictures), `streak` (a line of the right length and direction) or `gone` (a dot missing on another night) |
| `size_m` | Diameter in meters, from NASA's list |
| `orbit_sharper` | How many times sharper the orbit became with our places |
| `nasa_dates` | Number of NASA's listed possible impacts |
| `first_year`, `last_year` | Years of the first and last of them |
| `nasa_odds` | NASA's impact probability for all of them together |
| `dates_ruled_out` | Possible impacts that look ruled out |
| `dates_probably_out` | Possible impacts probably ruled out |
| `discovered` | Date of discovery |
| `hours_from_discovery` | Time of our earliest picture less the time of discovery, in hours; negative means before |
| `hours_from_nearest_published_place` | Hours between our pictures and the nearest published sighting |
| `reported_first_by` | Who sent the find in before us, if known |
| `pictures` | Number of pictures that show it |

**`places.csv`**, 283 rows, one per measured place: 270 of the 112 asteroids found, and 13 of the two that had already been published from the same nights (2019 QZ98 and 2020 CQ1).

| Column | Meaning |
|---|---|
| `asteroid` | Designation |
| `time_utc` | Time of the picture |
| `ra_deg`, `dec_deg` | Measured position |
| `err_arcsec` | Estimated error of the position |
| `mag`, `band` | Brightness and filter |
| `exposure_s` | Exposure time in seconds |
| `exposure_id` | Name of the exposure in the NOIRLab archive |
| `chip` | Chip of the camera |
| `snr` | Signal over noise |
| `streak_arcsec`, `streak_pa_deg` | Length of the trail and its direction, north through east |
| `off_nasa_ra_arcsec`, `off_nasa_dec_arcsec` | Measured less predicted from NASA's orbit |
| `used` | Whether the place went into the orbit |
| `note` | Why it was not used |
| `same_spot_another_night` | `gone`, `unclear`, `there` or `not checked` |

**`dates.csv`**, 1,052 rows, one per possible impact of the 68 asteroids whose orbit became at least 1.2 times sharper.

| Column | Meaning |
|---|---|
| `asteroid` | Designation |
| `date` | NASA's date, with the fraction of the day |
| `nasa_odds` | NASA's impact probability for this entry |
| `nasa_sigma` | NASA's distance of the hitting orbit from its best orbit, in NASA's errors |
| `hitting_orbit` | `found`: we computed the orbit that hits. `both sides`: we did not, and placed it on either side of NASA's best orbit, at 0.72 to 1.02 times NASA's distance |
| `weak_direction_sigma` | Where the computed hitting orbit lies along the least known direction, with sign; only for `found` |
| `sigma_with_nasa_orbit` | Distance to the hitting orbit in units of our error, NASA's orbit plus our places |
| `sigma_with_own_orbit` | The same with our own fit to all published sightings; empty where not computed |
| `verdict` | `looks ruled out`, `probably ruled out` or `stays` |

**`searched.csv`**, 196 rows.

| Column | Meaning |
|---|---|
| `asteroid` | Designation |
| `result` | `found`, `unsure: something faint, not counted`, `not found` or `already published` |
| `pictures_searched` | Number of pictures looked at |

**`nasa_risk_list_2026-12-24.csv`**, 2,282 rows: NASA's Sentry list as it stood, with NASA's own column names.

| Column | Meaning |
|---|---|
| `des`, `fullname`, `id` | Designation, full name, NASA's internal code |
| `last_obs`, `last_obs_jd` | Last observation, as date and Julian date |
| `v_inf` | Speed relative to the Earth, far away, in km/s |
| `h` | Absolute magnitude |
| `diameter` | Estimated diameter in kilometers |
| `range` | Years of the possible impacts |
| `n_imp` | Number of possible impacts |
| `ip` | Impact probability, all together |
| `ps_cum`, `ps_max` | Palermo scale, cumulative and highest |
| `ts_max` | Highest Torino scale |
