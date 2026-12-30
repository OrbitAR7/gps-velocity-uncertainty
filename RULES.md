# Rules of the study

Written on 30 December 2026, before the station files of the study were downloaded. This page is a tidied copy of that plan. What was decided later, on the building stations, is at the end and marked as such.

One thing I had already seen: the later years of 99 other stations, from the small test in this repository. Those stations are not in the study, and no station within 100 km of them is in the test.

## Question

A GPS station's up speed comes with an uncertainty. If both are worked out from 2008 to 2015 and left alone, is the uncertainty still true for 2016 to 2025? And can the years 2008 to 2015 alone tell at which stations it won't be?

## Stations

- From the station list of the Nevada Geodetic Laboratory: first day by 1 January 2008, last day on or after 1 December 2025, positions on at least 85% of the days.
- One station in each 1 degree cell (cells keep their width in km towards the poles), the one with the most days. That gives 1,015.
- A station is dropped if it has less than 70% of the days in either window.

## Building and test stations

Whole blocks of 10 degrees are drawn at random, so neighbors don't end up on both sides. Blocks go to the building part until it holds 40% of the stations, and the rest is the test. A test station closer than 100 km to one of the small test moves to the building part. The list is in [data/study.txt](data/study.txt): 446 to build, 569 to test.

No script reads the later years of the test stations before the rules are frozen. `score.py` checks that and runs once.

## What is compared

The change is the MIDAS speed of 2016 to 2025 minus the MIDAS speed of 2008 to 2015. Every rule gives a spread for that change:

    spread² = a² (s1² + s2²) + tau²

`s1` and `s2` are the stated uncertainties of the two speeds. `tau` is how much the true speed of the station is expected to change.

- **As published:** a = 1, tau = 0, normal distribution. Nothing is fitted.
- **Same widening for all:** a and one tau for every station.
- **Early years:** tau depends on things measured in 2008 to 2015 only.
- **Early years and place:** the same, and also whether the station is in an area with ice loss and whether an earthquake of magnitude 7 or more was listed for it by the end of 2015.

The last three use Student's t distribution, because a few places change a lot. The second rule is the fair rival of the third: a wider range for everybody also catches more.

Things measured in the early years: the stated uncertainty, the difference between the speeds of 2008 to 2011 and 2012 to 2015, how much the speed differs from year to year, the size of the speed, and the number of known steps. Cross-validation over blocks of the building part decides which ones stay.

## What counts as true

- The main number is the share of stations inside the 95% range, for all stations and for the third with the largest expected change against the rest. The interval comes from resampling blocks.
- The early years help if their rule has a better log score than the same widening for all, and the 95% interval of the difference doesn't include zero.
- The early-years rule is reliable if it has 92% to 98% inside for all stations and at least 90% in the third with the largest expected change.

If one of these fails, that is the result.

## Decided on the building stations, before the test

- Two stations had too few days, so 444 were used.
- The early-years rule uses how much the speed differs from year to year and the size of the speed. Adding the number of steps was 0.0003 better in log score, so I took the simpler one.
- In cross-validation its log score was 0.044 better than the same widening for all (-0.002 to 0.099), so the outcome of the test was open.
- Where a measure can't be worked out, it gets the median of the building part.

Then the settings, the code and the station list were frozen.

## Changed after the freeze

The first scoring run gave missing values ([its output](results/score_first_run.txt)). Seven test stations in Japan have a listed step more than once a year from 2008 to 2015, so MIDAS gives them no early speed and no uncertainty. There is nothing to test for them, and the script had counted them as outside. They were taken out, which changed one line in `score.py`. The settings, the rules, the measuring code and the station list are the frozen ones. The hashes in [frozen.txt](frozen.txt) are from after this change; `score.py` had `3e719c4be99103b407bfdc5cbd3f2bb2d93aec84af921483658b855970f566e5` before.
