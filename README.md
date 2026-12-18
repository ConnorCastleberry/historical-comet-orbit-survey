# historical-comet-orbit-survey

**Paper:** Testing 2,334 historical comet records against back-integrated orbits of 257 comets: a strict grading scheme and the look-elsewhere problem
**Target journal:** Icarus

This repository holds the data and code behind a survey that tests 2,334 historical records of comets and guest stars (about 1045 BC to AD 1881; 706 events) against the back-integrated orbits of 257 comets. For each event the perihelion date of every candidate comet is scanned with the orbital orientation fixed or taken from an N-body osculating solution, and the comet is required to lie in the recorded asterism or lunar mansion, to be bright enough and to be above the horizon. The results are graded STRONG, PLAUSIBLE, WEAK or NO FIT, and the number of catalogued comets that fit each event completely is used as an empirical look-elsewhere measure. The repository contains the full catalogue workbook, the per-era match outputs, the orbit libraries and predicted return windows, the orbit-test modules, the validation against published returns of 1P/Halley and other comets, and the scripts that produce every table and figure of the paper.

## Source catalogue

Castleberry, C. 2027, Historical comet and guest-star records and orbit-test code, Zenodo, doi:10.5281/zenodo.XXXXXXX (GitHub: ConnorCastleberry/ancient-comet-records)

## Directory layout

```
code/            astro.py, mansions.py, match.py, ephem.py, nbody.py      orbit-test library (calendar, ephemeris, N-body, record matching)
                 build_elements.py, build_elements_historic.py,
                 add_literature_historic.py, predict_returns.py,
                 predict_historic.py                                      build the orbit libraries and predicted return windows
                 validate.py                                              validation of match.py and nbody.py against published returns
                 make_figures.py                                          paper tables and figures
data/
  comet_records_master.csv, .xlsx   the 2,334-record catalogue (xlsx sheets: Findings, All records, Events, Candidates, Known links, Sources, Coverage matrix, README)
  matches/                          the 15 per-era match files (5,175 rows; the 5,107 rows of the "Candidates" sheet are the rows used in the paper)
  elements.csv, elements_historic.csv     orbit library (218 + 39 = 257 comets)
  predicted_returns.csv, predicted_returns_historic.csv     previous perihelion windows (Kepler and N-body)
  raw/                              JPL SBDB query output from which the element files are built
  validation.md                     validation summary plus machine output of validate.py
  derived/                          tables written by make_figures.py and validate.py
  ephem_de406/                      DE406 coefficient arrays
figures/         fig1_grades_by_era.png, fig2_lookelsewhere.png
```

## Requirements

Tested with Python 3.13, numpy 2.5.5, matplotlib 3.11.2, pyerfa 2.0.1.5 (and the further packages listed below). Packages imported: numpy, pandas, openpyxl, matplotlib, pyerfa, rebound. Install with `pip install -r requirements.txt`. pandas and openpyxl are used by `make_figures.py` (it reads the xlsx workbook); rebound by `nbody.py` (`validate.py`, `predict_returns.py`, `predict_historic.py`). Tested with pandas 3.1.2, openpyxl 3.1.5, rebound 5.2.4.

`data/ephem_de406/` holds the Chebyshev coefficient arrays of the JPL DE406 ephemeris (from the PyPI package `de406`), which `code/ephem.py` reads (set the environment variable `DE406_DIR` to use a copy elsewhere). If the arrays are not found, `astro.py` silently falls back to a low-precision solar theory (about 0.01 deg), so keep the directory in place.

## Reproducing the paper

All commands are run from the repository root. Scripts import their sibling modules in `code/`, so call them as `python3 code/<script>.py` (not with `-I`).

| Paper item | Command | Output | Run time |
|---|---|---|---|
| Table 1 (grades by period), Table 3 (graded outcomes), Table 4 and the promiscuous-comet list (look-elsewhere), Figures 1 and 2, headline counts | `python3 code/make_figures.py` | data/derived/table_grades_by_era.csv, table_graded_outcomes.csv, table_lookelsewhere.csv, table_promiscuous_comets.csv; figures/fig1_grades_by_era.png, fig2_lookelsewhere.png; counts on stdout | 4 s |
| Validation of the matching code and the N-body integration (Halley 837 and 1066, Swift-Tuttle, Tempel-Tuttle, Ikeya-Zhang, synthetic case) | `python3 code/validate.py > data/derived/validation_output.txt` | data/derived/validation_output.txt (identical to the machine-output section of data/validation.md) | 8 s |
| Table 2 (the five STRONG events): rows of the Events sheet of the workbook | `python3 -c "import pandas as pd; e=pd.read_excel('data/comet_records_master.xlsx','Events'); print(e[e['Strict classification'].astype(str).str.startswith('STRONG')].iloc[:, :3].to_string())"` | five rows on stdout | 2 s |
| Orbit library (Sec. 2): 218 comets from the JPL SBDB query, plus 39 historic and literature orbits | `python3 code/build_elements.py && python3 code/build_elements_historic.py && python3 code/add_literature_historic.py` | data/elements.csv, data/elements_historic.csv (rewritten byte-identically) | under 1 s |

Expected output of `make_figures.py` (record level): STRONG 47, PLAUSIBLE 194, WEAK 558, NO FIT 681, REJECTED 11, NOT TESTED 843 (842 in the period bins of Table 1, plus one record without a year);
event level: STRONG 5, PLAUSIBLE 47, WEAK 319, NO FIT 247. Look-elsewhere (Table 4): 234 events with one usable position, median 15 catalogued comets fitting completely, 10 events (4%) with a unique fit.

## Notes

- `predict_returns.py` and `predict_historic.py` (N-body integration with clones of every comet; they produce `data/predicted_returns*.csv`) were not re-run for this repository; the shipped CSV files are the ones used in the paper. They write to `data/` and take a long time (run time not measured).
- The per-era scan drivers that produced `data/matches/*.csv` (one script per period, each with its hand-coded observations) are not included; the match outputs are. The scan itself is implemented in `code/match.py` (see `validate.py` for worked examples of its use).
- `validate.py` reproduces the machine output of `data/validation.md` exactly.
