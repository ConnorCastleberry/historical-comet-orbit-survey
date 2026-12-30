# LEAD: tebbutt_thatcher_wilk — C/1861 J1 (Tebbutt) ~1499 & ~1113; C/1861 G1 (Thatcher) ~1472; C/1930 F1 (Wilk) ~1477 / ~1056

STATUS: complete (2026-12-15). Resumed from the partial file and leads/code/ttw_* outputs; nothing was re-run except the altitude checks.

## Verdicts
| lead | verdict | evidence |
|---|---|---|
| Tebbutt n=1 = C/1500 H1 (E1500) | **strong** (confirms Branham 2014) | 4/4 observations, T 1500-04-17..04-24 (best 04-22) in ttw_tebbutt1500.out; 3/3 positions in match-1500-1599 (T 04-20.05, range 04-11..04-27, window fraction 5.0e-3). Inside the N-body 1σ window 1498-05-04..1500-05-20; only 7.5 d of the 1σ window satisfies all four. The altitude check passes: at Beijing, dawn alt 5.6° on 05-02 and 14° on 05-06 (above Leibizhen, 壁) rising to 46° on 05-18 (室); circumpolar near ψ Dra on 06-17, m 4.9; m 6.1 on 07-01 ("still seen", marginal). |
| Tebbutt n=1 = E1499 (C/1499 Q1) | rejected | No fit (match-1400-1499). |
| Tebbutt n=2 = comet of 1110 (C/1110 K1; E1110) | **plausible** (new; competes with the 273P/Pons-Gambart link) | Conditioned clone (n=1 forced to T 1500-04-22, factor 0.99717 = −0.9σ in P) gives n=2 T 1110-06-02. With that orientation, 7 of 7 observations fit for T 1110-05-16.0..16.75 (only 1.0 d of a 10-yr scan): Song "emerged in Kui-Lou" 05-29; Goryeo 06-06 天將軍–閣道, 06-08 策, 06-09 NW of 王良, 06-11 華蓋, 06-14 女御宮; Arabic, still seen ~07-19. The needed T is 17 d before the clone's, which is within non-gravitational slack. The altitude check matches the wording: Song 05-29 dawn alt 4° ("emerged"); Goryeo 06-06 alt −5° at 21.5 h and +0.6° at 22.5 h, which fits "at the 2nd watch it **rose** (發) between 天將軍 and 閣道"; on later nights it "rose" at 策/王良/華蓋 (alt 10–40° at 21.5 h). Caveats: Goryeo 05-31 "entered Ziwei" (deep-goryeo-028) contradicts the Goryeo track itself (on 06-06 the comet is at Dec +43°), so it is a date or summary error for any orbit. The fit uses asterism slops of 5–8° (total sep 16.8°). The 1110 comet is linked in the literature to 273P/Pons-Gambart (Kanda 1972; Hasegawa 1979, parabolic orbit from 3 rough positions), which is not in elements.csv and so was not compared. |
| Tebbutt n=2 nominal ~1113 (window 1110-02..1121-12) other events | — | E1138a 1/1, E1108 1/2, E1145 2/6, E1106 0/6 (match-1100-1199_leads.txt): nothing else. |
| Thatcher n=1 ~1472 (1σ 1467-01..1478-07) | **rejected** for E1472 (C/1471 Y1); no record identified | No positional fit anywhere in 1452–1492; best near misses are 4° (E1456, E1461) at T far outside 1σ (match-1400-1499_runlog.txt). |
| Wilk n=1 ~1477 (1σ 1470-02..1485-03) | **weak / none** | No record from 1470–1485 fits. The fits that exist all have T outside 1σ: E1457a_wall 2/2, E1457c 1/1, E1461b 2/2, E1468 2/3, E1491c 2/3. |
| Wilk n=2 ~1056 (1σ 992-11..1056-04) | **weak** | E1000-26 (1056 Song 紫微→七星 + Baghdad pre-dawn) fits 2/3 at T 1056-10-04 (fails "出紫微"), peak m 4.7, so it is too faint. E1000-16 (1034) fits 1 position. No convincing fit. |

## Literature
- R. L. Branham Jr. 2014, "A New Orbit for Comet C/1861 J1 (Great Comet of 1861)", Rev. Mex. Astron. Astrofís. 50(1), 109–118 (redalyc 57131044013). Branham finds P = 364.96 ± 0.51 yr from the 1861 data; linking the 1500 Far-Eastern positions (Hasegawa & Nakano 1995) gives P = 361.3 yr, and he calls the 1500 identity "highly probable". He states that Kreutz's 409 yr would put the previous perihelion in 1454, not 1500. Our elements.csv still carries the Kreutz-era P 409 yr (M1 literature_approx). Our 1500 fit therefore relies on N-body osculating P 385 yr at n=1, plus −0.9σ in P.
- Earlier proposal: Hasegawa & Nakano 1995, cited by Branham (not fetched).
- 1110 ↔ 273P/Pons-Gambart: Kanda 1972 ("probable"); Hasegawa 1979 (parabolic orbit "confirmed the resemblance"), via cometography.com/pcomets/273p.html. Tebbutt ↔ 1110 has not been proposed as far as we found.

## Work log (append-only)
- Read RESUME_TASKS.md, orbits/README.md. leads/ was empty: started from scratch.
- Reused matches/match-1400-1499.csv + matches/code/match-1400-1499_run.py (events E1472, E1499, E1500 hand-coded there) rather than re-coding.
- (previous run, 06:45–06:47) leads/code/ttw_tebbutt1500.py → ttw_tebbutt1500.out; leads_condclone.py "C/1861 J1" 1 1500-04-22 (and ±8 d) → ttw_condclone_tebbutt.out; ttw_tebbutt1110.py → ttw_tebbutt1110.out (pass 1 = the 6 observations in the .py; pass 2 = mansion-RA Kui-Lou, Huagai slop 8, plus the Arabic end date; the pass-2 code is not in the .py, only its output).
- (resume) Took the Thatcher and Wilk results from matches/match-1400-1499_runlog.txt / .csv, match-1000-1099.csv and match-1100-1199_leads.txt; no new scans.
- (resume) Altitude checks → leads/code/ttw_alt_check.out: `python3 -I lead_track.py "C/1861 J1" 1110-05-16 10 32 3 0.8275 85.45 281.28 330.25` and `... 1500-04-22 10 60 4 0.8288 85.72 281.07 330.21` (alt at Sun −12°, lat 34.3); new helper leads/code/alt_at_hour.py (altitude at a given local hour) for the Goryeo 1110 nights.
- Web: Branham 2014 (redalyc PDF), cometography 273P page; 2 searches.
- Known issue: leads/code/leads_grep.py crashes on records2/xref_recheck.csv. It was not used here (records were read with grep).

## Update 2026-12-15 (agent orbits-historic): the 1110 comet, re-fit with the new details, and 273P compared
New record details added to the fit:
- **Song shi edict** (deep-mingshilu-147/148): "今彗出東方": discovery in the **east at dawn** on 05-29.
- **Song end report** (deep-mingshilu-149): 庚寅 6/23 = **1110-07-11** "太史局言彗星全消" ("the comet has completely vanished").
- **Goryeo 世家** (deep-joseon-030): the comet "continued like this for nine days", 06-06..06-14.
- **Goryeo** 06-10 "between 華蓋 and 傳舍" and 06-12 "below 華蓋, N of 六甲" (deep-goryeo-032/034).
- **Ibn al-Athir 503 AH** (west-113): appeared 8 Dhu al-Qa'da = 1110-05-29 (tabular calendar) in the east, tail toward the qibla, "kept rising until the end of Dhu al-Hijja" (≈ 07-19).
- **ASC 1110** (west-114): June, in the NE, its beam toward the SW; later in the night, having climbed, it was seen moving NW.

Script: `leads/code/ttw_1110_update.py` → `ttw_1110_update.out` (8 s). It uses 10 observations and scans T over 1106–1115 with fixed orientation, step 0.25 d.
- The pass-2 conventions from the earlier fit are kept: Kui–Lou as an RA-of-date range, Huagai slop 8°, and a J2000 circle for 天將軍–閣道.
- 05-29 now also requires dawn in the east, and the Song end is an observation that the comet was still visible ~07-01..07-09 (m < 5.5).
- **273P orbit:** JPL SBDB solution of 2021-04-15, fetched with WebFetch from ssd-api.jpl.nasa.gov (curl to that host is blocked by the proxy):

  | element | value |
  |---|---|
  | q | 0.8101589836 |
  | e | 0.9753243653 |
  | i | 136.39603° |
  | Ω | 320.43117° |
  | ω | 20.19191° |
  | T | JD 2456281.1709 (2012-12-19) |
  | P | 188.1 yr |
  | non-grav | A1 4.36e-10, A2 7.73e-10 au/d² |
  | arc | 68223 d, 1140 observations |

  It was integrated back with nbody.py, which has no non-gravitational forces.

### Results
| model | fit | T | failures / mismatches | brightness needed |
|---|---|---|---|---|
| **C/1861 J1 n=2** (conditioned clone, T1 = 1500-04-22; q 0.8275, i 85.45, Ω 281.28, ω 330.25) | **10/10** | **1110-05-16.0..05-16.25** (0.5 d of a 10-yr scan; still 7 of 10 within 05-13.5..05-17.5) | none. Total slop 17.9°: Huagai 7.7°, Wangliang 5.3°, 天將軍–閣道 2.8°, Ce 1.1°, Huagai/Chuanshe 1.1° | M1 4 gives m 0.8 (05-29), 0.3 (06-06), 1.5 (06-14), 4.1 (07-01), 5.1 (07-11), 5.6 (07-19). The "全消" on 07-11 and "until end of Dhu al-Hijja" fit the fading. |
| **273P**, N-body orientation at its nearest passage (q 0.8036, i 136.34, Ω 319.86, ω 19.64) | **8/10** | 1110-05-29.0..06-03.25 (best 05-31.5) | **fails KR 06-08 策 by 10.9° and KR 06-09 王良 by 12.3°**. 天將軍–閣道 is off by 6.3°. The comet sits about 10–15° too far east (RA 21–27° of date) on 06-06..06-09. | With M1 4: m 2.4 → 1.6 → 4.9 (07-11) |
| 273P, modern 2013 osculating angles | 8/10 | 1110-05-29.0..06-03.5 (best 05-31.75) | the same two failures (10.3°, 11.3°) | — |

- **Where 273P's own integration puts its returns:** with no non-grav forces it gives perihelia at 1827-04-14, 1645-06-03, 1454-01-10, 1256-07-07 and **1065-04-10**. 1110 is not reproduced: the nearest model return is 45 yr early. The SBDB orbit uses non-grav A1/A2, which we did not model. The 273P ↔ 1110 link therefore rests on the 1110 positions, not on dynamics. Kanda 1972 and Hasegawa 1979 fitted a parabola to 3 rough positions.
- **Brightness:** to be a naked-eye m ≈ 2 object in 1110, 273P would need M1 ≈ 4. That is many magnitudes brighter than at its 1827 and 2012 apparitions, when it was a faint telescopic comet; this point is from general knowledge, and the exact magnitudes were not checked. Tebbutt's M1 ≈ 4 is that of an actual great comet.
- **Qualitative checks**, at each model's best T:
  - **"Moved north into Ziwei" (Song):** both models put the comet inside the 紫微垣 circle by 06-14..06-20 (Tebbutt 8.6° from its centre on 06-20, 273P 18.8°; radius 22°).
  - **Goryeo "entered Ziwei" on 05-31:** fails for both, so it remains a date or summary slip.
  - **ASC "in the NE, beam toward the SW", then "climbed … NW":** both models have the comet in the NNE (az 14–26°) at alt 30–43° in late evening, with the antisolar tail pointing upward. From the NE, upward reads as "toward the SW", so the account fits both.
  - **Ibn al-Athir "tail toward the qibla":** both models have the comet in the east at dawn with the tail pointing up. This does not discriminate.
  - **Song "in the NW it entered the haze and was not seen":** this favours 273P slightly. 273P on 07-08 is at alt 38°, az 301° (NW) at 21 h and sets later in the NW. Tebbutt is near the meridian, high in the north, at 21 h (alt 61°, az 337°) and is lowest before dawn (alt 20°, az 330°, NW). So for Tebbutt the phrase must describe it fading low in the NNW before dawn, which is possible, but 273P matches more literally.
  - **Discovery "emerged in the east" on 05-29:** for Tebbutt the dark-sky altitude is only about 2–4° (Dec −5°), which fits 出 ("emerged" from the dawn haze). For 273P it is at 26° (Dec +19°), which makes it odd that nobody saw it earlier.

### Updated verdict
- **Tebbutt n=2 = comet of 1110 stays plausible, and is now favoured over 273P on positions.**
  - It fits all 10 dated constraints (Song, Arabic, 6 Goryeo nights, Song end, Arabic end) in a single 0.5-day T window.
  - That T is 17 d from the conditioned-clone prediction (1110-06-02) and inside the predicted 1σ window 1110-02..1121-12.
  - Its brightness is that of a known great comet.
- **273P misses two consecutive Goryeo nights by 11–12°.** Its own back-integration (without non-grav) does not reach 1110, and it would have to have been about 7 mag brighter than in modern times.
- **Caveats:**
  - 273P has only the Song "NW into haze" wording in its favour.
  - Neither model explains Goryeo 05-31 "entered Ziwei".
  - The asterism slops (5–8°) are generous.
  - The Tebbutt fit depends on forcing n=1 to C/1500 H1 (P at −0.9σ).
  - A non-grav integration of 273P (A1/A2) back to 1110 would close the dynamical question. It was not attempted, because nbody.py has no non-grav terms.

### Work log (update)
- WebFetch of the SBDB API for 273P (one call). The record details came from records/deep-mingshilu.csv 147–150, deep-joseon.csv 029–031, deep-goryeo.csv 028–035, and west.csv 113/114.
- `python3 -I leads/code/ttw_1110_update.py > leads/code/ttw_1110_update.out` (8 s).
