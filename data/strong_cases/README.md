# STRONG events: decision records

One folder per event graded STRONG by the rule or by the original reviews (Table 2 of the paper). The 1106 event (E0431) was downgraded to PLAUSIBLE on 2026-12-30 as a reviewed exception (see its folder); four events are STRONG. `case.yaml` holds the observations as encoded by the fit that gives the grade, the tolerances, the fitted T interval, the rival orbits tested, the altitude result, the rule grade (mechanical rule alone) and the reviewed (published) grade, and the review decision with its reason. `rivals.csv` lists every comet tested by the era run for the event. Copies of the review scripts, their outputs and the review notes are in `review_sources/`.

| Event | Year | Attribution | Rule grade | Reviewed grade |
|---|---|---|---|---|
| [E0285](E0285_676/README.md) | 676 | C/1743 X1 (Great comet, de Cheseaux), n = 3 | PLAUSIBLE | STRONG |
| [E0431](E0431_1106/README.md) | 1106 | Kreutz sungrazer (orbit of C/1843 D1 used for the tests; also C/1882 R1-B, R1-C, C/1965 S1-A), n = 1 | WEAK | PLAUSIBLE |
| [E0535](E0535_1402/README.md) | 1402 | C/1743 X1 (Great comet, de Cheseaux), n = 1 | WEAK | STRONG |
| [E0575](E0575_1500/README.md) | 1500 | C/1861 J1 (Great comet), n = 1 | PLAUSIBLE | STRONG |
| [E0638](E0638_1607/README.md) | 1607 | 1P/Halley, n = 5 | STRONG | STRONG |

Rule grades for all events and records: data/derived/event_grades.csv (columns reviewed_grade, rule_grade) and data/derived/table_rule_vs_reviewed_records.csv; reviewed outcomes with both grades: data/derived/table_graded_outcomes.csv.
