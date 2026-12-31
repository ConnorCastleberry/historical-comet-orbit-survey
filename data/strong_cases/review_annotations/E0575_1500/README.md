# E0575: Comet of 1500 (C/1500 H1) = C/1861 J1 (Tebbutt), return n = 1

**Rule grade:** PLAUSIBLE. **Reviewed (published) grade:** STRONG. **Decision:** STRONG by review (rule grade PLAUSIBLE).

**Reason.** Three independent positions, all observations satisfied, altitude passed and no rival orbit, but the window fraction (2-5e-3) exceeds 1e-3 because the 3-sigma window of the first previous return is only ten years wide; the review judged the threshold inappropriate for so narrow a window. Literature link: Hasegawa and Nakano 1995; Branham 2014.

**Records (16).** M01713, M01714, M01715, M01716, M01717, M01718, M01719, M01720, M01721, M01722, M01723, M01724, M01725, M01726, M01727, M01728

**Orbit.** C/1861 J1 (Great comet), return n = 1; N-body osculating elements of return n = 1 (q 0.8288, i 85.72, Omega 281.07, omega 330.21); M1 4.0; 3-sigma window 1494-04-02 .. 1504-06-22 (10 yr).

**Observations as encoded** (also observations.csv):

| Date | Site | Constraint | Date tol. (d) | Limits | Record |
|---|---|---|---|---|---|
| 1500-05-08 | Beijing 39.9N 116.4E | box RA 300-358, Dec -20..+10 deg (above Leibizhen), dawn | 0 | m < 5.5 | CN 05-08 above Leibizhen, dawn |
| 1500-05-18 | Seoul 37.6N 127.0E | mansion Shi (室), dawn | 0 | m < 5.5 | KR 05-18 in Yingshi, dawn |
| 1500-06-17 | Seoul | circle RA 265.5 Dec +72.1 radius 8 deg (above Nushi, in Ziwei; J2000) | 0 | m < 5.5 | KR 06-17 above Nushi in Ziwei |
| 1500-07-01 | Seoul | date only (still seen) | 0 | m < 6.5 | KR 07-01 still seen |

**Independent positional observations:** 3.

**Fitted T.** 4/4 satisfied; T 1500-04-17.0 .. 04-24.0 (best 04-22.0); 7.5 d, i.e. window fraction 2.0e-3 of the 3-sigma window (1.0e-2 of the 1-sigma window); mechanical rows: 1400-1499 run 3/4 (wf 3.1e-3), 1500-1599 run 3/3 (wf 5.0e-3).

**Mechanical match and rivals.** match-1400-1499.csv E1500 C/1861 J1 3/4 (wf 3.1e-3); match-1500-1599.csv E1500 C/1861 J1 3/3 (wf 5.0e-3, KNOWN-CONFIRMED); no other comet fits. All rows: rivals.csv (2 rows).

**Rivals with the review encoding.** review encoding scanned against every library comet (code/strong_rivals.py): other comets fitting all 4 observations: none; fitting the minimum 4 only: none.

**Altitude.** Review: review: lead_track altitude at Sun -12 deg (ttw_alt_check.out); uniform check at T 1500-04-22: pass, >= 10 deg on 14/14 dated sightings. Uniform rule: pass at T 1500-04-22.0 (C/1861 J1 (Great comet)): dark altitude >= 10 deg on 14/14 dated sightings; per sighting [1500-05-08*:14 1500-05-08*:14 1500-05-10*:20 1500-05-13*:28 1500-05-18*:44 1500-05-19*:46 1500-05-19:47 1500-05-28*:65 1500-06-10*:61 1500-06-17*:55 1500-06-24*:58 1500-06-30*:60 1500-07-01:58 1500-07-11:63].

**Sources.** Review record: leads/tebbutt_thatcher_wilk.md (Tebbutt n=1); Table 3 no. 3 (Findings F03). Script: data/strong_cases/review_sources/leads_code_ttw_tebbutt1500.py; output data/strong_cases/review_sources/leads_code_ttw_tebbutt1500.out; altitude data/strong_cases/review_sources/leads_code_ttw_alt_check.out.
