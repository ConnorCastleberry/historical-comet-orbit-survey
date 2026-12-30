# E0285: Comet of 676 (C/676 P1) = C/1743 X1 (de Cheseaux), return n = 3

**Rule grade:** PLAUSIBLE. **Reviewed (published) grade:** STRONG. **Decision:** STRONG.

**Reason.** Meets every criterion of the rule once the review's altitude check is included (the 500-699 era run had no altitude filter, so the mechanical row could not be STRONG): >= 3 independent positions, window fraction < 1e-3, literature link (Meyer and Kronk 2025, T 676 Nov 4) confirmed with no rival orbit.

**Records (12).** M00592, M00593, M00594, M00595, M00596, M00597, M00598, M00599, M00600, M00601, M00602, M00603

**Orbit.** C/1743 X1 (Great comet, de Cheseaux), return n = 3; N-body osculating elements of return n = 3 (predicted_returns_historic.csv); M1 0.5; 3-sigma window 189-09-24 .. 1258-08-26 (1069 yr).

**Observations as encoded** (also observations.csv):

| Date | Site | Constraint | Date tol. (d) | Limits | Record |
|---|---|---|---|---|---|
| 0676-08-15 | Rome 41.9N 12.5E | dawn, east (sky=dawn_east) | 15 | m < 3.5 | west-065: Aug 676, east, very bright |
| 0676-09-04 | Chang'an 34.3N 108.9E | mansion Jing (井), +-3 deg | 0 | m < 4 | cn-tang-013: at Dongjing pointing to Beihe |
| 0676-08-25 | Gyeongju 35.8N 129.2E | asterism Beihe (北河), radius + 8 deg | 15 | m < 4 | korea-japan-044: between Beihe and Jishui |
| 0676-10-01 | Chang'an | asterism Wenchang (文昌), radius + 12 deg | 12 | m < 4 | cn-tang-013: moved NE, swept Zhongtai toward Wenchang |
| 0676-10-30 | Chang'an | date only (last seen, 58 d) | 0 | m < 5.5 | cn-tang-013: last seen about 10-31 |

**Independent positional observations:** 3.

**Fitted T.** 5/5 satisfied; T 676-11-04.0 .. 11-06.5 (best 11-06.0); 8.5 d of 1069 yr, window fraction 2.2e-5; secondary solutions at 1071-01 and 282-08 (z 2.4, outside the 1-sigma window).

**Mechanical match and rivals.** match-500-699.csv E500-45: C/1743 X1 n=3, 5/5, T 676-10-15, window fraction 1.4e-4, KNOWN-CONFIRMED; no other comet fits the event (1 row). All rows: rivals.csv (1 rows).

**Rivals with the review encoding.** review encoding scanned against every library comet (code/strong_rivals.py): other comets fitting all 5 observations: none; fitting the minimum 5 only: none.

**Altitude.** Review: review: dark-sky altitude 54-69 deg on the four early sightings (2.4 deg on the last, 'last seen'); uniform check (altitude_pre1500.py) at T 676-11-05: pass, >= 10 deg on 4/4 dated sightings. Uniform rule: pass at T 0676-11-05.0 (C/1743 X1 (Great comet, de Cheseaux)): dark altitude >= 10 deg on 4/4 dated sightings; per sighting [0676-08-15:62 0676-08-15*:67 0676-09-04*:68 0676-09-15:67].

**Sources.** Review record: orbits/historic_leads.md (section 3, C/1743 X1 n=3); Table 3 no. 2 (Findings F02). Script: data/strong_cases/review_sources/orbits_code_historic_events.py (de_cheseaux_676); output data/strong_cases/review_sources/orbits_historic_events.out.
