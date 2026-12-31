# E0535: Great Comet of 1402 (C/1402 D1) = C/1743 X1 (de Cheseaux), return n = 1

**Rule grade:** REJECTED. **Reviewed (published) grade:** STRONG. **Decision:** STRONG by review (rule grade WEAK).

**Reason.** One positional observation (Kui) and four dated directional, daylight or date-only sightings; the rule requires three positional observations. The review tested de Cheseaux's comet record by record (the era run had not included it), found all five sightings satisfied in a 7-d interval of a 354-yr window at z = 0.06 from the N-body prediction, and agreement with the literature T (Meyer and Kronk 2025, T 1402 Mar 25), which is not independent because the period of C/1743 X1 is taken from the same source. The attribution therefore replaces the mechanical match (C/1911 O1).

**Records (10).** M01473, M01474, M01475, M01476, M01477, M01478, M01479, M01480, M01481, M01482

**Orbit.** C/1743 X1 (Great comet, de Cheseaux), return n = 1; N-body osculating elements of return n = 1 (predicted_returns_historic.csv); M1 0.5; 3-sigma window 1231-09-06 .. 1585-04-09 (354 yr).

**Observations as encoded** (also observations.csv):

| Date | Site | Constraint | Date tol. (d) | Limits | Record |
|---|---|---|---|---|---|
| 1402-01-17 | Kyoto 35.0N 135.8E | dusk, west | 0 | m < 4.5 | korea-japan-192: Kyoto, evening, west |
| 1402-02-20 | Seoul 37.6N 127.0E | mansion Kui (奎) +- 10 deg | 0 | m < 4 | korea-japan-193: east of Kui, rays to the east |
| 1402-03-08 | Cairo 30.05N 31.25E | daylight sighting (brightness only) | 4 | m < -2.5 | arabic-026: early Sha'ban, seen in daylight |
| 1402-03-10 | Moscow 55.75N 37.6E | dusk, west | 6 | m < 3 | rus-slavic-026: March, evening, about 12 d |
| 1402-03-15 | Seoul | date only (still seen) | 0 | m < 4 | korea-japan-194/195: still seen to 03-19 |

**Independent positional observations:** 1.

**Fitted T.** 5/5 satisfied; T 1402-03-20.0 .. 03-25.0 (best 03-22.5) and a secondary interval 03-10 .. 03-11; 7 d of 354 yr, window fraction 5.4e-5.

**Mechanical match and rivals.** match-1400-1499.csv E1402 (3 hand-encoded observations) and match-fixdates.csv FD-1402: no comet fits all observations except C/1911 O1 3/3 in FD-1402 (window fraction 1e-4 to 2e-4); C/1743 X1 was not in the candidate list of these runs. All rows: rivals.csv (19 rows).

**Rivals with the review encoding.** review encoding scanned against every library comet (code/strong_rivals.py): other comets fitting all 5 observations: none; fitting the minimum 5 only: none.

**Altitude.** Review: review: 56, 26, 10, 12 deg on the first four sightings and 3 deg on the last (fading into twilight); uniform check at T 1402-03-22.5: pass, >= 10 deg on 5/6 dated sightings. Uniform rule: pass at T 1402-03-22.5 (C/1743 X1 (Great comet, de Cheseaux)): dark altitude >= 10 deg on 5/6 dated sightings; per sighting [1402-01-17:56 1402-02-15:43 1402-02-20*:26 1402-03-08:12 1402-03-15:19 1402-03-19:-4].

**Sources.** Review record: orbits/historic_leads.md (section 3, C/1743 X1 n=1); Table 3 no. 1 (Findings F01). Script: data/strong_cases/review_sources/orbits_code_historic_events.py (de_cheseaux_1402); output data/strong_cases/review_sources/orbits_historic_events.out.
