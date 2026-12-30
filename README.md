# gps-velocity-uncertainty

A GPS station's up or down speed comes with an uncertainty. People carry such speeds on into the future, for example to work out sea level at a coast. This repository asks whether the uncertainty is still true in later years, and whether a station's early years can warn you when it won't be.

I work out the speed and its uncertainty from 2008 to 2015 and compare them with the speed from 2016 to 2025. The speeds come from MIDAS, the method behind the speed tables of the Nevada Geodetic Laboratory. The rules were written before the data was downloaded and frozen before the test ([RULES.md](RULES.md)). They were set on 444 stations and tested once on 562 stations in other regions.

## Result

![Share of stations whose later speed is inside the 95% range, for three rules](results/inside_95.png)

How often the later speed was inside the 95% range. The brackets are 95% intervals.

| 95% range | All 562 stations | The third flagged by its early years | The others |
|---|---|---|---|
| As published | 92.3% (88.0 to 95.4) | 86.6% (77.6 to 93.2) | 95.2% (91.2 to 97.8) |
| Same widening for all | 95.7% (92.7 to 97.8) | 90.9% (83.9 to 95.9) | 98.1% (95.9 to 99.6) |
| Widening from the early years | 94.7% (90.8 to 97.5) | 95.7% (91.9 to 98.6) | 94.1% (88.6 to 97.6) |

- **The published uncertainty is nearly right.** It holds 92% instead of 95%, and its 68% range holds 71%. What it misses are a few large changes.
- **The early years do carry a warning.** Stations that move fast, or whose speed differs a lot from year to year, are outside the published range more often: 13% against 5%. Of the 43 misses, 25 are in the flagged third.
- **Using that warning doesn't make a better forecast.** I had decided beforehand that it must beat making every range wider by the same amount. It didn't: the log score is 0.002 better, with an interval from -0.053 to 0.059. The other 18 misses weren't flagged, and there a range that stayed narrow counts against the rule.
- **Knowing about ice and earthquakes added nothing** to the early years.
- **In practice:** a 95% range about 1.3 times as wide as the published one held 95.7%.

All numbers are in [score.txt](results/score.txt).

## Where it misses

![Map of the 562 test stations with the ones outside the published range marked](results/map.png)

![Heights of four stations with the speed of 2008 to 2015 carried on](results/four_misses.png)

In these four the ground really did change speed. I read the reasons off the plots and the places, I didn't test them.

- **Madera, California:** sinking went from 26 to 63 mm a year. The USGS puts the sinking of the San Joaquin Valley down to [groundwater pumping](https://www.usgs.gov/centers/ca-water/science/land-subsidence-san-joaquin-valley).
- **Mauna Loa, Hawaii:** the summit rose from 2014 on and dropped in the [eruption of 2022](https://www.usgs.gov/volcanoes/mauna-loa/november-27-december-10-2022).
- **North-east Japan:** the coast dropped in the 2011 earthquake and has been rising since.
- **Greenland:** four of the six test stations there, in the south and east, rise more slowly than before and are outside.

The full list is in [misses.txt](results/misses.txt).

## What it doesn't show

It is one method, one split year and only long, nearly complete records. Most stations are in the United States, Europe and Japan; with one station per 5 degree cell the published range holds 89.8% (83.2 to 95.2). Neighbors change together, so the intervals come from whole regions and are wide.

Three of the misses in Japan weren't flagged because their year-to-year spread couldn't be worked out and got the middle value. In a next version that should be a warning by itself. It would need other data, because these years have now been seen.

## How it works

For every station I take the daily heights and the laboratory's list of steps (new antennas, earthquakes). My own version of MIDAS takes the median of many slopes over one year that don't cross a step. It gives the same speed and uncertainty as the laboratory's table for all 99 stations I compared ([numbers](results/check_table.txt)).

Each rule then says how much the speed may change between the two periods. The "same for all" rule makes every range wider by about the same factor. The "early years" rule makes it wider where the speed was large or differed a lot from year to year. Both are fitted on the building stations with cross-validation over whole regions ([comparison](results/build_choice.txt)).

## The small test before

With 99 other stations I tried three kinds of uncertainty. A straight-line fit with independent daily errors held the later speed at 14% of the stations, a flicker noise model at 82% and MIDAS at 91% ([numbers](results/small_test.txt), [four examples](results/four_stations.png)). The flicker model lost some because of jumps that aren't in the step list, which an analyst would find by eye, so it isn't a fair picture of careful noise analysis. That is why the study uses MIDAS.

## Run it

```bash
pip install -r requirements.txt
```

The measured speeds are in the repository, so the scoring and the figures run without a download:

```bash
rm results/score.txt
python score.py test
python misses.py
python figure.py
```

To measure the speeds again, get the lists (22 MB) and the station files (1.6 GB) first:

```bash
python get_data.py lists
python get_data.py study
python measure.py build
python build.py
python measure.py test
```

The laboratory keeps updating its files, so new downloads can give slightly different numbers. Mine are from 30 December 2026. `stations.py` made the list of stations and the split. The warnings about empty slices come from stations with a step more than once a year.

The small test runs with `python get_data.py stations`, `python check.py table`, `python check.py made_up` and `python small_test.py`. `check_rules.py` tries the rules on made-up stations with a known answer, and `python -m pytest` checks MIDAS, the split and that the frozen files haven't changed.

## Data

- Daily positions, step list and speed table: [Nevada Geodetic Laboratory](https://geodesy.unr.edu/), University of Nevada, Reno. G. Blewitt, W. C. Hammond, C. Kreemer, *Harnessing the GPS data explosion for interdisciplinary science*, Eos 99, 2018, [doi:10.1029/2018EO104623](https://doi.org/10.1029/2018EO104623). Some stations also have a citation of their own, given on the laboratory's page for the station.
- Land outlines on the map: [Natural Earth](https://www.naturalearthdata.com/), public domain

## Related work

- G. Blewitt, C. Kreemer, W. C. Hammond, J. Gazeaux, *MIDAS robust trend estimator for accurate GPS station velocities without step detection*, JGR Solid Earth 121, 2016, [doi:10.1002/2015JB012552](https://doi.org/10.1002/2015JB012552). The method.
- J. Langbein, *Methods for rapidly estimating velocity precision from GNSS time series in the presence of temporal correlation*, JGR Solid Earth, 2020, [doi:10.1029/2019JB019132](https://doi.org/10.1029/2019JB019132). Compares four quick ways to get the uncertainty. Two widely used ones come out too large or too small depending on the kind of noise.
- J. Oelsmann et al., *Regional variations in relative sea-level changes influenced by nonlinear vertical land motion*, Nature Geoscience 17, 2024, [doi:10.1038/s41561-023-01357-2](https://doi.org/10.1038/s41561-023-01357-2). Shows that land doesn't move at a constant speed and what that means for sea level.
- S. Dangendorf et al., *Variable contributions of vertical land motion to sea-level change inferred at tide gauges*, Nature Geoscience, 2026, [doi:10.1038/s41561-026-02005-1](https://doi.org/10.1038/s41561-026-02005-1). Straight-line projections can be off by several mm a year at tide gauges.
