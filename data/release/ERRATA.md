# Errata applied in the release copy (v1.0)

The master files (`data/comet_records_master.csv/.xlsx`, `data/matches/*.csv`) are kept as they were when the analysis was run, so that every script reproduces the published numbers. The release copy (`data/release/comet_records_release.csv/.xlsx`, built by `code/build_release.py`) corrects the following.

| Record | Field | Correction |
|---|---|---|
| M01166 (deep-encyclopedias-422, Wenxian tongkao "1138" guest star) | grade, note | The 185-day guest star is the record of SN 1181 filed under the wrong reign; graded REJECTED (not a separate object). Findings row F20 corrected. |
| M01101 (syriac-007) | Notes | The parallel Arabic notice (west-112, Ibn al-Athir) is under 501 AH (= 1107/8), not 502 AH. |
| M01103 (arabic-017, Ibn 'Idhari) | Observing location | Maghrib (Ifriqiya), not "Baghdad (inferred)": the source is Maghribi. |
| M01302, M01303 (arabic-021/022, al-Yunini and al-Dhahabi) | Notes | The record is the Great Comet of 1264 (C/1264 N1) filed one lunar year late; the original note arguing for a separate comet of 663 AH is kept after the correction. |

Corrections that are made in the code rather than in the files:

- `data/matches/match-1400-1499.csv`, encoding E1402, and `match-fixdates.csv`, FD-1402, list the records persian-ottoman-other-016/017 (of 1474 and 1500), and three other encodings carry stray ids. They are dropped when the grades are computed (`STRAY_RECORD_IDS` in `code/grades.py`).
- `data/matches/match-700-899.csv`, encoding E877, is labelled KNOWN-CONFIRMED (153P). The June 877 record is date-only and its fitted T contradicts the February 877 perihelion of Hasegawa and Nakano (2003); Findings row F15 records the rejection. The label is left in the match file.
- Records whose match rows contain no scanned observation (77 records) are graded NOT TESTED, not NO FIT (revision 15).

The grades in the release are those of the orbit-test rule. The earlier expert-review verdicts are kept in the column "Expert-review note (not a grade)", and the Findings sheet keeps the verdicts of the project's lead reviews; where they differ from the rule grade, the rule grade applies.
