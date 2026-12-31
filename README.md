# historical-comet-orbit-survey

**Paper:** Testing historical comet records against back-integrated orbits of 257 comets: a strict grading scheme and the look-elsewhere problem
**Target journal:** Icarus

This repository holds the data and code behind a survey that tests 2,334 historical records of comets and guest stars (about 1045 BC to AD 1881; 706 events) against the back-integrated orbits of 257 comets. For each event the perihelion date of every candidate comet is scanned with the orbital orientation fixed or taken from an N-body osculating solution, and the comet is required to lie in the recorded asterism or lunar mansion, to be bright enough and to be above the horizon. The results are graded STRONG, PLAUSIBLE, WEAK or NO FIT, and the number of catalogued comets that fit each event completely is used as an empirical look-elsewhere measure. The repository contains the full catalogue workbook, the per-era match outputs, the orbit libraries and predicted return windows, the orbit-test modules, the validation against published returns of 1P/Halley and other comets, and the scripts that produce every table and figure of the paper.

## Source catalogue

Castleberry, C. 2027, Historical comet and guest-star records and orbit-test code, Zenodo, doi:10.5281/zenodo.25843919 (GitHub: ConnorCastleberry/ancient-comet-records)

## Directory layout

```
code/            astro.py, mansions.py, match.py, ephem.py, nbody.py      orbit-test library (calendar, ephemeris, N-body, record matching)
                 build_elements.py, build_elements_historic.py,
                 add_literature_historic.py, predict_returns.py,
                 predict_historic.py                                      build the orbit libraries and predicted return windows
                 validate.py                                              validation of match.py and nbody.py against published returns
                 make_figures.py                                          paper tables and figures
                 uniform_obs.py                                           uniform encoding of every event from the catalogue + vectorised scan
                 placebo_null.py                                          Monte Carlo false-alarm (placebo) calibration (Sec. 6.1)
                 altitude_pre1500.py                                      uniform dark-sky altitude check of STRONG/PLAUSIBLE events before 1501 (Sec. 3, 4, 7.3)
                 altitude_fullrange.py                                    altitude check at every T of the fitted range (Sec. 5.1)
                 grades.py                                                the grading rule (rule_grades: the paper's grades) and the review notes
                 sensitivity_tolerance.py                                 tolerance, M1, orientation and non-gravitational sensitivity (Sec. 7.3)
                 build_strong_cases.py, strong_rivals.py                  decision records of the STRONG events and of the downgraded 1106 event (data/strong_cases/) and a scan of the
                                                                          review encodings against every library comet (Sec. 4)
                 altitude_credit.py, threshold_sensitivity.py             altitude test of pre-1500 STRONG-eligible fits; rule counts under other thresholds (Sec. 4)
                 linked_orbit_1402.py                                     one integrated C/1743 X1 orbit through 1402, 1032 and 676 (Sec. 4)
                 published_orbits.py                                      fitted vs published orbits of historical comets (Sec. 6.1, Table 6)
                 recovery_known_returns.py                                recovery of established periodic returns (Sec. 7.1, Table 7)
                 era_runs/                                                per-era scan drivers (provenance only, not runnable here)
data/
  comet_records_master.csv, .xlsx   the 2,334-record catalogue (xlsx sheets: Findings, All records, Events, Candidates, Known links, Sources, Coverage matrix, README)
  matches/                          the 15 per-era match files (5,175 rows; the 5,107 rows of the "Candidates" sheet are the rows used in the paper)
  elements.csv, elements_historic.csv     orbit library (218 + 39 = 257 comets)
  predicted_returns.csv, predicted_returns_historic.csv     previous perihelion windows (Kepler and N-body)
  raw/                              JPL SBDB query output from which the element files are built
  validation.md                     validation summary plus machine output of validate.py
  derived/                          tables written by make_figures.py and validate.py
  strong_cases/                     one folder per STRONG event (case.yaml, observations.csv, rivals.csv, README.md),
                                    review_annotations/ (records of the expert reviews of 676, 1106, 1402, 1500, 1607) and
                                    review_sources/ (copies of the review notes and scripts, provenance only; not runnable here)
  ephem_de406/                      DE406 coefficient arrays
figures/         fig1_grades_by_era.png, fig2_lookelsewhere.png, fig3_placebo.png
```

## Requirements

Tested with Python 3.13, numpy 2.5.5, matplotlib 3.11.2, pyerfa 2.0.1.5 (and the further packages listed below). Packages imported: numpy, pandas, openpyxl, matplotlib, pyerfa, rebound. Install with `pip install -r requirements.txt`. pandas and openpyxl are used by `make_figures.py` (it reads the xlsx workbook); rebound by `nbody.py` (`validate.py`, `predict_returns.py`, `predict_historic.py`). Tested with pandas 3.1.2, openpyxl 3.1.5, rebound 5.2.4.

`data/ephem_de406/` holds the Chebyshev coefficient arrays of the JPL DE406 ephemeris (from the PyPI package `de406`), which `code/ephem.py` reads (set the environment variable `DE406_DIR` to use a copy elsewhere). If the arrays are not found, `astro.py` silently falls back to a low-precision solar theory (about 0.01 deg), so keep the directory in place.

## Reproducing the paper

All commands are run from the repository root. Scripts import their sibling modules in `code/`, so call them as `python3 code/<script>.py` (not with `-I`).

| Paper item | Command | Output | Run time |
|---|---|---|---|
| Table 1 (grades by period), Table 3 (graded outcomes), Table 4 and the promiscuous-comet list (look-elsewhere), Figures 1-3, headline counts | `python3 code/make_figures.py` (needs altitude_pre1500.csv from altitude_pre1500.py; Fig. 3 needs placebo_summary.csv from placebo_null.py) | data/derived/table_grades_by_era.csv, table_graded_outcomes.csv, event_grades.csv, table_lookelsewhere.csv, table_promiscuous_comets.csv; figures/fig1_grades_by_era.png, fig2_lookelsewhere.png, fig3_placebo.png; counts on stdout | 4 s |
| Validation of the matching code and the N-body integration (Halley 837 and 1066, Swift-Tuttle, Tempel-Tuttle, Ikeya-Zhang, synthetic case) | `python3 code/validate.py > data/derived/validation_output.txt` | data/derived/validation_output.txt (identical to the machine-output section of data/validation.md) | 8 s |
| Table 2 (the eight STRONG events) | `python3 -c "import pandas as pd; e=pd.read_csv('data/derived/event_grades.csv'); print(e[e.grade=='STRONG'].to_string())"` (after make_figures.py) | eight rows on stdout | 1 s |
| Table 5 and Fig. 3 (placebo / false-alarm calibration: 82 comet events with >= 3 positional observations (SN 1181, SN 1604 and the 1592 guest star excluded), 1,000 position-randomised (N1) and 1,000 track-rotated (N3) trials per event, 16 date-shifted trials (N2) and 60 Sun-relative trials (N5: dates shifted 30-330 d, track rotated by the Sun's RA change); candidates = all non-periodic library comets, SBDB + historic) | `python3 code/placebo_null.py --n1 1000 --n2 16 --n5 60 --procs 4` | data/derived/placebo_events.csv, placebo_summary.csv, placebo_summary.txt | 14 min on 4 cores |
| Sec. 4 and 6.1, Table 6: the 18 real PLAUSIBLE-level fits and every match row of events with a published orbit compared with that orbit (JPL SBDB replies cached in data/raw/sbdb_published/); run before make_figures.py | `python3 code/published_orbits.py` (after placebo_null.py) | data/derived/published_orbit_comparison.csv, row_orbit_check.csv | 1 s |
| Sec. 4, altitude test of the pre-1500 fits that meet every other STRONG criterion (run before make_figures.py; reads data/derived/positional_counts.csv) | `python3 code/altitude_credit.py` | data/derived/altitude_credit.csv | 1 min |
| Sec. 4, rule counts under other thresholds | `python3 code/threshold_sensitivity.py` | data/derived/threshold_sensitivity.csv | 10 s |
| Sec. 4, rivals of the review encodings with the 60% minimum and with every rival at the attributed comet's M1 | `python3 code/strong_rivals.py --sensitivity` | data/strong_cases/rivals_sensitivity.csv | 10 min |
| Sec. 4, one integrated orbit of C/1743 X1 through 1402, 1032 and 676 | `python3 code/linked_orbit_1402.py` | data/strong_cases/linked_orbit_1402.csv | 10 s |
| Sec. 5.1 and 7.1, Table 7 (recovery of established periodic returns; known returns vs other events; duplicates) | `python3 code/recovery_known_returns.py` (after make_figures.py) | data/derived/table_recovery_known_returns.csv, table_known_vs_new.csv | 1 s |
| Sec. 6.1, candidates restricted to the 218 SBDB comets | `python3 code/placebo_null.py --n1 1000 --n2 16 --procs 4 --cands modern --tag _modern` | data/derived/placebo_*_modern.* | 4 min on 4 cores |
| Sec. 6.1, position tolerance 6 deg instead of 3 | `python3 code/placebo_null.py --n1 400 --n2 4 --slop 6 --tag _slop6` | data/derived/placebo_*_slop6.* | 3 min on 4 cores |
| Sec. 3-4 and 7.3, uniform dark-sky altitude rule for the STRONG and PLAUSIBLE events before 1501 (run before make_figures.py) | `python3 code/altitude_pre1500.py` | data/derived/altitude_pre1500.csv, .txt (and periodic_passages.json, the N-body passages of 1P, 55P, 12P, computed on the first run) | 10 s (plus about 1 min for the first N-body run) |
| Sec. 3 and 5.1, altitude rule over the fitted T range for the events failing at the graded T | `python3 code/altitude_fullrange.py > data/derived/altitude_fullrange.out` | data/derived/altitude_fullrange.out | under 1 min |
| Sec. 7.3, Table 8 (elongation, magnitude limit, M1, position tolerance), orientation +-2.5 deg and non-gravitational estimate | `python3 code/sensitivity_tolerance.py` (after altitude_pre1500.py) | data/derived/sensitivity_tolerance.csv, sensitivity_orientation.csv, sensitivity_summary.txt | 2 s |
| Table 2 and Sec. 4, decision records of the eight STRONG events (data/strong_cases/E*/) and the review annotations (data/strong_cases/review_annotations/); rival orbits for the review encodings (after make_figures.py and published_orbits.py) | `python3 code/strong_rivals.py && python3 code/build_strong_cases.py` | data/strong_cases/ | 15 s |
| Orbit library (Sec. 2): 218 comets from the JPL SBDB query, plus 39 historic and literature orbits | `python3 code/build_elements.py && python3 code/build_elements_historic.py && python3 code/add_literature_historic.py` | data/elements.csv, data/elements_historic.csv (rewritten byte-identically) | under 1 s |

Expected output of `make_figures.py` (paper grades = rule grades since revision 10). Records: STRONG 38, PLAUSIBLE 67, WEAK 536, NO FIT 624, REJECTED 118 (116 fits rejected by the rule, plus the SN 1604 record and the SN 1181 duplicate), NOT TESTED 951 (950 in the period bins of Table 1, plus one record without a year; 874 without a match row and, since revision 15, 77 whose match rows have no scanned observation). Events (data/derived/event_grades.csv, column `grade`): STRONG 8, PLAUSIBLE 18, WEAK 324, NO FIT 189, REJECTED 21, NOT TESTED 146. The rule (`code/grades.py: rule_grades`) counts only true positional observations (hand-coded, data/derived/positional_counts.csv), credits the dark-sky altitude check to pre-1500 fits that pass it (data/derived/altitude_credit.csv, from `code/altitude_credit.py`), applies the uniform altitude rule for events before 1501 (E0054, E0264, E0352, E0422 to WEAK; `code/altitude_pre1500.py`), and rejects match rows whose comet differs from the published orbit of the historical comet by more than 45 deg in pole or perihelion direction (data/derived/row_orbit_check.csv, from `code/published_orbits.py`; since revision 12 every encoding is paired automatically with the SBDB orbits whose perihelion lies from 60 days before its first to 30 days after its last dated sighting, or whose designation half-month lies within 30 days of its first sighting: data/derived/published_orbit_pairings.csv, 27 orbits and 90 encodings, from the cached query data/raw/sbdb_published/sbdb_query_tp_before_1720.json). Six record ids attached to encodings of other apparitions are dropped from those encodings (`STRAY_RECORD_IDS` in code/grades.py). The verdicts of the expert reviews (the workbook's "Strict classification", with the 1106 note of `REVIEW_EXCEPTIONS`) are kept as notes in column `reviewed_grade` (4 STRONG, 44 PLAUSIBLE, 323 WEAK, 247 NO FIT); they are not grades. `rule_grades(fixed=False)` reproduces the earlier rule (1/39/329/248). Look-elsewhere (Table 4; one encoding per event, never pooled: the re-dated encoding where there is one, otherwise the one with most observations, ties to the encoding covering most records, then file order (data/derived/table_lookelsewhere_encodings.csv); distinct physical comets, i.e. returns, historic orbits and fragments of one comet counted once): 225 events with one usable position, median 10 comets fitting completely (3 counting only comets with a catalogued M1; 43 events then have no fit), 24 events (11%) with a unique fit; 2 observations 57 events, median 3, 17 unique; 3 observations 12 events, median 3, 4 unique. data/derived/table_lookelsewhere.csv also gives the earlier row-count medians (15, 5, 4.5, 2, 1) for comparison. 

## Notes

- `predict_returns.py` and `predict_historic.py` (N-body integration with clones of every comet; they produce `data/predicted_returns*.csv`) were not re-run for this repository; the shipped CSV files are the ones used in the paper. They write to `data/` and take a long time (run time not measured).
- The per-era scan drivers that produced `data/matches/*.csv` (one script per period, each with its hand-coded observations) are included as provenance in `code/era_runs/` (not runnable here: they use the paths of the source project). The scan itself is implemented in `code/match.py` (see `validate.py` for worked examples of its use). The limits in `match.py` (m < 4, 3 deg added to mansions and asterisms, elongation 15 deg) are code defaults only: the era runs set limits per run and often per sighting (manuscript Sec. 3 and Appendix A, Table A.1). `code/check_stated_limits.py` re-scans six STRONG events with the defaults (1366 and 1607 then fall below their runs' minimum counts) and `code/check_brightness_limit.py` drops the fit rows fainter than magnitude 4 (no STRONG or PLAUSIBLE change; 11 WEAK events lose their fits). For the STRONG events the encodings, the review scripts and the 1600-1700 driver are given in `data/strong_cases/` (provenance copies, with the paths of the source project).
- `match.py` treats a missing M1 as 6 and keeps M1 = 0 (earlier versions replaced M1 = 0 by 6 through `x or 6.0`). The only library comet with M1 = 0 is C/1811 F1 (historic orbit); its only return in the survey period (-982 to -880) was re-tested with M1 = 0 against the pre-100 BC events with the era-run encoding, and no fit results, as with M1 = 6, so no match output changes.
- `validate.py` reproduces the machine output of `data/validation.md` exactly.
- The placebo, altitude and sensitivity scripts do not use the hand-coded observations of the per-era drivers. They re-encode every event uniformly from `data/comet_records_master.csv` (`code/uniform_obs.py`: one observation per dated record that names a recognised mansion or asterism; first position named; capital of the culture as site), so that real and randomised events are treated identically. This encoding is stricter than the hand encoding (a median of 2 rather than 10 distinct comets fits a single-position event), so its chance rates probably underestimate those of the hand-encoded grades; they are not formal bounds. Random seeds are fixed (`--seed`, default 20261219), and the outputs are reproducible.
- Expected output of `placebo_null.py` (82 events, all library comets): N3 per-event chance of a fit to >= 3 positions 0.090 (3 obs 0.070, 4-5 obs 0.172, 6-10 obs 0.036), unique complete fit 0.033; expected chance events 7.4 (real 18) and 2.7 (real 7). N5 (Sun-relative, 30-330 d): 0.200, unique 0.051; expected 16.4 (real 18) and 4.2 (real 7); N5b (90-270 d) 16.4 and 3.9. The `--cands modern` and `--slop 6` runs shipped (placebo_*_modern.*, placebo_*_slop6.*) are from the earlier 85-event sample (`--keep-noncomets`): 0.075, unique 0.024, 6.4 (real 18) and 2.1 (real 8); and 0.122, 10.3 (real 23). The sky region of each mansion or asterism is computed at the epoch of each observation (an earlier version cached it per century at the first epoch requested, which made results depend on the order of evaluation).

## Release copy of the catalogue (Zenodo v1.0)

`data/release/comet_records_release.csv` and `.xlsx`, built by `python3 code/build_release.py`, are the catalogue as deposited at Zenodo (doi:10.5281/zenodo.25843919). They carry the grade of the orbit-test rule for each record and event, keep the earlier expert-review verdicts as notes, and apply the corrections listed in `data/release/ERRATA.md`. The master files in `data/` are unchanged so that the analysis reproduces exactly.

## Licence

Code: MIT (LICENSE). Data, tables and figures: CC BY 4.0 (LICENSE-DATA.md).
