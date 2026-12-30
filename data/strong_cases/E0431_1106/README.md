# E0431: Great Comet of 1106 (X/1106 C1) as a Kreutz sungrazer

**Rule grade:** WEAK. **Reviewed (published) grade:** PLAUSIBLE. **Decision:** DOWNGRADED 2026-12-30: STRONG by the original review -> PLAUSIBLE (reviewed exception; rule grade WEAK).

**Reason.** One positional observation (Kui) plus five dated dusk-west sightings in eleven cultures; the rule requires three positional observations. The original review graded the event strong as a Kreutz sungrazer because the six dusk constraints fix T to two weeks for any Kreutz orientation and the association is established in the literature (Marsden 1967; Hasegawa and Nakano 2001; Sekanina 2025). Scanning the review encoding against every library comet (code/strong_rivals.py) found seven other comets fitting all six sightings, three of them outside the Kreutz group (C/1743 X1, C/1854 R1, C/1911 O1). The fit is therefore consistent with, but does not discriminate for, a Kreutz comet; the author downgraded the reviewed grade to PLAUSIBLE and reports it as an explicit exception to the rule grade (code/grades.py: REVIEW_EXCEPTIONS).

**Records (17).** M01081, M01082, M01083, M01084, M01085, M01086, M01087, M01088, M01089, M01090, M01091, M01092, M01093, M01094, M01095, M01096, M01098

**Orbit.** Kreutz sungrazer (orbit of C/1843 D1 used for the tests; also C/1882 R1-B, R1-C, C/1965 S1-A), return n = 1; N-body osculating elements of each Kreutz member (predicted_returns.csv); all members have nearly the same orientation, so geometry cannot tell them apart; C/1843 D1 n=1: 3-sigma window 1054 .. 1614.

**Observations as encoded** (also observations.csv):

| Date | Site | Constraint | Date tol. (d) | Limits | Record |
|---|---|---|---|---|---|
| 1105-12-25 | Baghdad 33.3N 44.4E | dusk, west | 15 | m < 6 | review label: Baghdad dusk W |
| 1106-02-09 | Kaesong 37.97N 126.55E | dusk, west | 0 | m < 6 | review label: Korea dusk SW |
| 1106-02-10 | Kaifeng 34.8N 114.3E | mansion Kui (奎) +- 8 deg, dusk west | 0 | m < 6 | review label: Song Kui dusk W |
| 1106-02-13 | Armenia/Edessa 37.2N 38.8E | dusk, west | 0 | m < 6 | review label: Armenia dusk SW |
| 1106-02-16 | England 51.5N 1.0W | dusk, west | 0 | m < 6 | review label: England dusk SW |
| 1106-02-06 | Thang Long 21.03N 105.85E | dusk, west | 5 | m < 6 | review label: Dai Viet dusk W |

**Independent positional observations:** 1.

**Fitted T.** minimum 5 of 6 required; 6/6 satisfied for every Kreutz orientation tested: T 1106-01-21 .. 02-03 (best 01-27); secondary T 03-03 .. 03-09 with 5/6. Mechanical row (match-1100-1199.csv E1106): C/1843 D1 6/6, T 1106-01-27, window fraction 3e-5 to 1e-4..

**Mechanical match and rivals.** match-1100-1199.csv E1106: C/1843 D1 n=1-3 and C/1882 R1-B 6/6 (KNOWN-CONFIRMED); C/1911 O1 and C/1939 H1 5/6. All rows: rivals.csv (7 rows).

**Rivals with the review encoding.** review encoding scanned against every library comet (code/strong_rivals.py): other comets fitting all 6 observations: C/1743 X1, C/1854 R1, C/1882 R1-B, C/1911 O1, C/1963 R1, C/1965 S1-A, C/1970 K1; fitting the minimum 5 only: C/1846 J1, C/1855 L1, C/1939 H1, C/1941 B1, C/1976 D1.

**Altitude.** Review: uniform check at T 1106-01-27 with C/1843 D1: pass, >= 10 deg on 5/6 dated sightings (8 deg on 02-09). Uniform rule: pass at T 1106-01-27.0 (C/1843 D1 (Great March comet)): dark altitude >= 10 deg on 5/6 dated sightings; per sighting [1106-02-06:31 1106-02-09:8 1106-02-10*:11 1106-02-13:16 1106-02-15:19 1106-02-16:12].

**Sources.** Review record: leads/kreutz.md (summary table and evidence table, E1106); Table 3 no. 9 (Findings F09). Script: data/strong_cases/review_sources/leads_code_kreutz_lead.py (E1106 observation set).
