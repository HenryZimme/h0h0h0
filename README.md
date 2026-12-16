# h0h0h0

Version 1.0.0. This is the code and data for Zimmerman, *H0H0H0: How the Hubble Space Telescope Key Project's Cadence Stayed Off Madore & Freedman's Naughty List* (RNAAS, submitted).

The HST Key Project got H0 from Cepheids, and Madore & Freedman (2005, MF05) say the monitoring visits followed a power-law spacing rule, flown shortest gap first and "strictly followed." Papers record the cadence that was planned, and the archive records the one HST actually flew, so I pulled every exposure for two of the Key Project programs (GO 2227 and GO 5397) out of MAST and checked the list twice.

In short: the gaps match the MF05 rule in all ten monitoring blocks I recovered, the order doesn't in eight of them (the long gaps go first), and by MF05's own uniformity index the reordering costs about nothing. The paper has the caveats, and there are a few.

## What's under the tree?

```
h0h0h0/
├── scripts/
│   ├── build_schedules.py     # raw mast rows -> data/schedules.csv (the 10 blocks)
│   ├── paper_numbers.py       # recomputes every number in the paper
│   ├── mf05_schedule.py       # mf05 appendix a spacing rule + known-answer test
│   ├── compare_m81.py         # freedman+94 tables 4-5 vs mast, program 2227 [mast]
│   ├── m81_schedule.py        # freedman+94 printed epochs -> visit log
│   ├── kp5397_schedules.py    # program 5397 frames + per-target summary [mast]
│   └── mast_query.py          # generic mast coordinate query [mast]
├── data/
│   ├── schedules.csv          # one row per epoch: block, instrument, epoch, mjd, t_rel_d, n_frames, obs_ids
│   ├── paper_numbers.txt      # output of paper_numbers.py
│   ├── mf05_tables_1_2.csv    # mf05 tables 1-2 (N = 3-20), transcribed
│   ├── mf05_known_answer_test.txt
│   ├── m81/                   # the 56 paper frames matched one-to-one to mast, + the visit log
│   ├── kp5397/                # program 5397 raw frames (obs_id, target, filter, t_min, exptime) + summary
│   └── n3351/                 # full mast rows for ngc 3351
├── tests/                     # known-answer tests + a regression lock on the outputs
├── CITATION.cff
├── codemeta.json
├── LICENSE                    # MIT, code
└── LICENSE-DATA               # CC BY 4.0, data
```

## Making a list, checking it twice

```
pip install -r requirements.txt
python scripts/mf05_schedule.py > data/mf05_known_answer_test.txt
python scripts/build_schedules.py
python scripts/paper_numbers.py > data/paper_numbers.txt
```

- `mf05_schedule.py`: rebuilds MF05's Tables 1-2 from their algorithm. 17 of 18 rows match to <= 0.009 d; the N = 12 row is labeled 0.960 but its numbers come from 0.950 (a printing error).
- `build_schedules.py`: groups the raw MAST rows into epochs and writes `data/schedules.csv`.
- `paper_numbers.py`: recomputes every number the paper states, one section per paper claim. The random-schedule test uses a fixed seed (20261213).

All three run offline in a few seconds from the MAST extracts in `data/`. From a clean copy of this repo they regenerate `schedules.csv` and `paper_numbers.txt` byte for byte (Python 3.13). The scripts marked [mast] re-query mast.stsci.edu and need a connection; query by coordinates or `proposal_id`, since the name resolver can be flaky.

To run the tests:

```
pip install -r requirements-dev.txt
python -m pytest -q tests/
```

- `tests/test_kat_*.py`: known-answer tests, where the answer comes from somewhere other than this code: closed forms and hand-worked cases for the spacing rule and U^2, MF05's printed Tables 1-2, the epoch counts Freedman+94 print for M81, and astropy's MJD/JD conventions. They also check that the exponent fit recovers exponents injected into synthetic schedules.
- `tests/test_regression.py`: *not* known-answer tests. It reruns the scripts and fails if any committed output moves, which means any number in the paper moved.

## Choices you should know about

- Times are MJD of exposure start (MAST `t_min`). Freedman et al. (1994) label the date column of Tables 4-5 "JD + 2,400,000", but it holds MJD; read it as JD and every epoch is 12 h early.
- An epoch is the F555W exposures that start within 0.05 d (WF/PC-1) or 0.5 d (WFPC2) of the epoch's first frame. Same-visit exposures are 0.01-0.09 d apart. The 0.5 d window also merges two pairs of separate visits, into epochs spanning 0.19 d in NGC 5457 f1 and 0.33 d in NGC 7331.
- Four F555W exposures are 0.5 s guide-star failures: u2781x01t (NGC 7331) and u2780j01t-j03t (NGC 925). The design tests use the scheduled times, failures included, since the scheduler chose those times. `paper_numbers.py` also reports the realized schedule w/ the failures dropped (NGC 925 then has 12 epochs instead of 13).
- M81 uses the major-axis field (NGC3031-FIELD), split into Cycles 1 and 2. The GO 5397 blocks use their first observing season only.

## Naughty or nice?

| Check | Result |
|---|---|
| Freedman+94 frames found in MAST (program 2227) | 56 / 56, one-to-one |
| ...that agree within the table's rounding | 50 / 56 (six F785LP frames off by 1.5-7.9 min, unexplained) |
| MF05 Tables 1-2 reproduced | 17 / 18 rows |
| Sorted gaps vs the MF05 rule, best-fit exponent | 0.91-0.97, rms 0.20-0.58 d |
| Blocks beating 2,000 random schedules at p < 0.05 | 8 / 10 (p = 0.05 and 0.08 for the other two) |
| Blocks flown shortest gap first | 2 / 10 (one of them w/ its two shortest gaps swapped) |
| Executed-order gap scatter / sorted-gap rms | 4.2-11.0 (median 6.9) |
| Change in mean U^2 from reordering, P = 10-80 d | <= 0.005 |

Every number in the paper is recomputed in `data/paper_numbers.txt`.

## Data

| Input | Source | Version used |
| :---- | :---- | :---- |
| HST exposure metadata, programs GO 2227 and GO 5397 | MAST, via `astroquery.mast` | queried 2026 December 13 |
| Freedman et al. 1994 Tables 4-5 epochs | ApJ 427, 628 | transcribed epoch times only |
| Madore & Freedman 2005 Tables 1-2 | ApJ 630, 1054 | transcribed |

Only the transcribed numbers are here; Freedman+94 and MF05 themselves aren't redistributed.

## Citation

Cite the paper and this code. `CITATION.cff` has both. Releases are archived on Zenodo with their own DOI.

## License

Code: MIT (`LICENSE`). Data: CC BY 4.0 (`LICENSE-DATA`).
