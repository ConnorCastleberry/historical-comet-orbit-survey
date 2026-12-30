# orbits-historic: quick-match of historic-comet returns against the record files

STATUS: complete (2026-12-15, resumed run 2). Agent slug: orbits-historic.

## 1. Inputs verified (from the cut-off runs)
- `elements_historic.csv`: 39 comets, 19 columns, all rows complete. It covers SBDB comets with no period in
  elements.csv (q < 2 AU, P 200–10000 yr), plus the literature orbits C/1743 X1 (de Cheseaux; P 354 ± 63 yr from Meyer &
  Kronk 2025) and C/1874 H1 (Coggia; borderline). Excluded and logged in `code/add_literature_historic.py`: C/1910 A1,
  whose previous return falls near −11900. C/2020 F3 is already in elements.csv. C/1861 J1 and C/1858 L1 are also in elements.csv.
- `predicted_returns_historic.csv`: 77 returns, 35 columns, all 39 comets present, so nothing needed recomputing.
  - 9 comets have their first previous return before −3000 (outside DE406): C/1680 V1, C/1822 N1, C/1826 P1, C/1844 Y1, C/1847 C1, C/1874 H1, C/1889 O1, C/1939 V1 and C/1947 X1-B.
  - For C/1931 P1 (Ryves) the N-body search returned "not found", so the screens below use its Kepler T and windows with the catalogue angles.
- Returns screened (naked_eye ∈ {very likely, possible}, after −1500): 27.

## 2. Single-record screen: `historic_matches.csv`
`code/match_historic.py` tests one record at a time: each record dated inside a return's 3σ window ±1 yr, with its first
named mansion or asterism and an optional end date, scanning T from date−300 d to date+120 d. This resumed run made several changes:
- It reads only files that have an `original_text` column, so xref_recheck.csv, orbit_match_search2*.csv and literature_known_ids.csv are skipped.
- It applies `matches/date_fixes.csv` to records with unparseable dates.
- It uses the Kepler fallback for Ryves.
- It adds a **dark-sky altitude check**. match.py's mansion test constrains RA only, so a comet at the right RA but at Dec −60° or +88° can still "match". `max_alt_dark` is the comet's highest altitude while the Sun is below −12°, at T_best, on the record date ±tol, at the culture's capital. `vis_ok` requires at least 5°.

Result: 2054 records were screened, giving 6349 candidate (record, return) pairs. 1546 pairs use a position, and 631 of those fail `vis_ok` (1901 of all pairs fail it).

**This screen does not discriminate.** With a 420-day T range per record, almost any single dated position can be reached.
Ranking by z (|T_best − T_nbody| / half the 1σ width) only orders the candidates. So the leads below come from multi-observation
event tests (`code/historic_events.py` → `historic_events.out`). Each test scans T across the whole 3σ window and reports
the fraction of that window allowed, plus the dark-sky altitude of every observation.

## 3. Leads (verdicts)
| return (pred. T, 1σ) | event / records | fit | dark alt | verdict |
|---|---|---|---|---|
| **C/1743 X1 n=1** (1405-12, 1σ 1347–1464) | **C/1402 D1**: korea-japan-192 (Kyoto 01-17 W evening), korea-japan-193 (Seoul 02-20 E of 奎, tail E), arabic-026 (Cairo daylight, early Sha'ban), rus-slavic-026 (March evening), korea-japan-194/195 (to 03-19) | **5/5, T 1402-03-20.0..03-25.0, best 03-22.5** (7 d of the 354-yr window, fraction 5e-5; z 0.06); m −3.4 at the daylight date | 56°, 26°, 10°, 12°, 3° (last date fading into twilight, which fits "vanished") | **strong**. It confirms Meyer & Kronk 2025 (T 25 Mar 1402), independently. leads/misc_returns.md says "n=1 no record fits", but that is because the match-1400-1499 events were not tested with this orbit. |
| C/1743 X1 n=3 (677-06, 1σ 542–866) | **C/676 P1**: west-065 (Aug, E, dawn), cn-tang-013/014 (09-04 at 東井 toward 北河, then NE toward 中台/文昌, 58 d), korea-japan-044 (北河–積水) | **5/5, T 676-11-04.0..11-06.5** (8.5 d of 1069 yr; z 0.00); Beihe slop 3.8°, Wenchang 6.1° | 54–69° | **strong**. This is the literature link (Meyer & Kronk T 4 Nov 676); misc_returns also lists it as KNOWN-CONFIRMED. |
| C/1743 X1 n=2 (1058-07, 1σ 937–1170) | (a) 1032: cn-song-033 (07-15 NE near the horizon haze, tail, "like Jupiter"; gone 07-27) | 2/2, T 1032-08-07..09-01 (best 08-20; z 0.22); m 1.8 → 0.0 | 18°, 16° | **plausible** (the Meyer & Kronk 1032). The data are directional only. |
| | (b) 1034: cn-song-036/037/038 (09-20 張翼) + korea-japan-072 (09-21 軫→翼/張) | 2/2, T 1034-10-06..10-21 (best 10-13; z 0.20); m −1 | 30°, 28° | **plausible alternative**. It fits as well as 1032, and the records cannot tell the two apart. |
| C/1743 X1 n=4 (299-09, 1σ 12–570) | 336: cn-medieval-051 = deep-encyclopedias-157 = korea-japan-026 (02-16 evening W, at 奎) | 1/1, T 336-03-03..04-19 (best 03-26; z 0.13); m 1.9 | 27° | **weak–plausible** (a single position; Meyer & Kronk 336) |
| C/1743 X1 n=5..8 | (screen only) | many single-record hits with z < 1: −108 南河/北河, −156 尾箕, −524 大辰, and others | — | not testable: the 1σ windows are several centuries wide and the compounding of a 354 ± 63 yr period makes n ≥ 5 meaningless |
| C/1807 R1 n=1 (147-03, 1σ 110–185) | 149: cn-early-104 (10-19 in 天市, tail 5 chi to SE, yellow-white; gone 10-22) + korea-japan-011 (149-09 天市垣) | 2/2, T 149-08-30..10-17 (best 09-23; z 0.07); m 1.6 | 26°, 27° | **plausible** (new). There is only one position, but the tail direction (SE, roughly anti-solar for a comet east of the Sun in October) fits. misc_returns.md also lists E51 (254-12, 2/2), which is less central (z larger). |
| C/1769 P1 n=1 (−332-04, 1σ −515..−149) | −237 (cn-early-023: seen W, then N, "from Dou southward", 80 d) | 3/3 on RA, but **fails visibility**: the "seen in W" date has the comet 17° from the Sun (dark alt −17°), and the "Dou" match is at Dec +88°. This is exactly the RA-only artefact. | −17°, 33°, 87° | **rejected** (it is also Halley's −239/−240 apparition) |
| | −203 (cn-early-025: 孛于大角, set after ~10 d) | 2/2, T −203-07-16..08-02 (best 07-22; z 0.71); m 3.1 | 42°, 45° | **weak–plausible** (one asterism position; m 3 with an assumed M1 of 4) |
| | −156 (cn-early-028: W, base in line with 尾箕, tail toward 虛危, 16 d) | 2/2, T −156-10-28..11-21 (z 0.96) | 5° (marginal), then sets | **weak** |
| C/1931 P1 Ryves n=1 (Kepler 759-01, 1σ 719–799) | 730 五車/畢昴, 738 紫微/北斗, 767 匏瓜, 770 五車→north→三公, 773 參下 | no full fit for any event (767 fits 1/2 only, failing the position by 36°) | — | **none**. The retrograde, q = 0.075 orbit keeps the comet near the Sun. M1 6 (default). |
| C/1965 S1-B n=1 (948-07, 1σ 926–970) | 943-11-05 cn-tang-096 (dawn E, at 角) | 1/1, T 943-10-22..10-29 (z 0.21); m 2.7 | 7° | **weak**. Any Kreutz orbit fits; see leads/kreutz.md (E0943 "not a fragment-specific return"). |
| C/1811 F1 n=1 (−931-05, 1σ −943..−919) | — | the window contains no records (see leads/great1881_567bc.md) | — | none |
| C/1785 E1, C/1857 Q1, C/1854 R1, C/1909 L1, C/1922 W1, C/1873 Q1, C/1893 U1, C/1864 N1 | screen only | dozens of single-record hits per return | — | not testable: 1σ windows span 400–2700 yr and M1 is the default of 6 |

## 4. Notes for other agents
- The dark-sky altitude filter matters most for the circumpolar and far-south mansion matches. In the screen, 631 of the 1546 position-based pairs failed it.
  Era matchers that rely on mansion-only observations should add a check like `dark_max_alt` (in `code/match_historic.py`) or
  leads/code/alt_at_hour.py.
- de Cheseaux (C/1743 X1) is now the best-supported long-period identification in this set: two independent multi-observation
  events (1402 and 676) give T values that agree with Meyer & Kronk 2025 to within about 3 days. The 1032 vs 1034 choice for n=2 is open.

## Work log
- Read RESUME_TASKS.md and orbits/README.md. Checked elements_historic.csv (40 lines) and predicted_returns_historic.csv
  (78 lines): column counts are consistent and every comet is present. Nothing was recomputed.
- Edited `code/match_historic.py`; the backup of the previous version is at /tmp/match_historic.bak and was not kept on the project mount. Then ran
  `python3 match_historic.py --workers 3 --levels "very likely,likely,possible (geometry-dependent)"` (1 min 43 s) → `historic_matches.csv` (6349 rows).
- Wrote `code/historic_events.py` (hand-coded events, record ids in the labels) and ran
  `python3 historic_events.py > ../historic_events.out` (6 min, 1 process).
- Cross-checked against leads/misc_returns.md, kreutz.md and great1881_567bc.md. No web fetches for this part.
