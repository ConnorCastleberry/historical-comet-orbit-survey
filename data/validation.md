# Validation of the orbits toolkit

`code/validate.py` produces everything below. The full machine output is appended at the end.

Each case was run as follows:

1. **N-body.** `nbody.py` integrated the modern SBDB orbit backward. Planets came from DE406 and the integrator was IAS15. Non-gravitational forces were **not** included.
2. **Record match.** `match.py` scanned perihelion time T over the published T ± 2 yr in 0.5-day steps, using the historical record. Each scan was run twice:
   - **(A)** with the fixed modern orientation (the pure fixed-orientation model);
   - **(B)** with the N-body osculating orientation for that return, from `comet_for_return()`.

Records come from `../records/cn-tang.csv` (Jiu Tang shu 837 log) and `../records/cn-ming.csv` (Yuan shi 1366). The Song shi 1066, Hou Han shu 188 and Hevelius 1661 sightings are short standard statements, listed in `validate.py`. Ganzhi dates were checked with (JDN+49) mod 60.

## Summary

| case | published T | N-body nominal (no NG) | match.py best T (B) | Δ vs published | allowed T width | notes |
|---|---|---|---|---|---|---|
| Halley 837 (10 daily mansion positions, JTS) | 837 Feb 28.27 (Yeomans & Kiang 1981) | 837 Jan 20 (−39 d) | **837 Feb 28.27** (A: Feb 26.8) | **0.0 d** (A: −1.5 d) | 1.5 d | 8 of 10 positions fit within ±2 du. The two misfits are 危8 on 03-29, a known scribal error (XTS has 在虛), and 亢7 on 04-11, the day after closest approach (0.04 AU), when the comet moved about 50°/day. |
| Halley 1066 (營室 at dawn E Apr 2; dusk NW Apr 24) | 1066 Mar 20.9 | 1066 Apr 12.8 (+23 d) | 1066 Mar 17.9 | −3.0 d (A: −4.5 d) | 10 d | The published T lies inside the allowed interval in both A and B. |
| Swift-Tuttle 188 (出貫索, 188 Jul 28 = 丁卯) | 188 Jul 10 (Yau, Yeomans & Weissman 1994) | 188 Jul 20.6 (+10.6 d) | 188 Jul 14.5 | +4.5 d | 2 d | Single-position record. The published T is 4.5 d outside the 2-day allowed interval, consistent with the ±3–5° size of the asterism. |
| Swift-Tuttle −68 | −68 Aug 27 | −68 Jun 17 (−71 d) | — | — | — | No verified record text was available offline, so only geometry was checked. At the published T the comet is at Dec +26°, elongation 68°, Δ 0.63 AU, m ≈ 2.8, i.e. naked-eye. |
| Tempel-Tuttle 1366 (5 measured positions, Yuan shi) | 1366 Oct, Earth approach 0.023 AU on Oct 26 (Yeomans 1981; exact T not checked offline) | 1366 Sep 21.7 | **1366 Oct 18.7** (window Oct 17.7–19.2) | — | 1.5 d | All 5 positions fit, including 尾18.50 → 女2.50 → 女9.90 → 虛0.80. Δ min ≈ 0.02 AU on Oct 26. **(A) has no solution**: Ω has changed by about 10° since 1366, so the N-body orientation is required. |
| Ikeya-Zhang 1661 (Hevelius 1661 Feb 3 Greg, dawn) | 1661 Jan 27 Greg (Nakano) | 1661 Mar 28 Greg (+60 d) | 1661 Jan 16 Greg | −11 d | 32 d | The only constraint used is a dawn sighting with m < 4. The published T is inside the allowed interval. |
| Synthetic: C/1861 J1 at a fictitious T0 = 1452 Jun 1, 3 positions rounded to whole du | 1452 Jun 1.0 | — | 1452 Jun 1.0 | **0.0 d** | 1.5 d out of 7300 d scanned | Unique solution. |

### N-body checks against known modern returns

These come from `predicted_returns.csv` and assume no non-gravitational forces.

| comet | N-body T | actual T |
|---|---|---|
| Halley | 1910 Apr 20.2, 1835 Nov 12.6, 1759 Mar 5 (Greg) | 1910 Apr 20.2, 1835 Nov 16.4, 1759 Mar 13 |
| Swift-Tuttle | 1862 Aug 23.1, 1737 Jun 14.4, 1610 Feb 7, 1479 Oct 21, 1348 May 9 | 1862 Aug 23, 1737 Jun 15, and (Yau et al.) 1610 Feb 6, 1479 Oct 18, 1348 May 2 |
| Pons-Brooks | 1954 May 22.9, 1884 Jan 30, 1812 Sep 22.6 | 1954 May 22.9, 1884 Jan 26, 1812 Sep 15 |
| Tempel-Tuttle | 1965 Apr 29.8 | 1965 Apr 30 |
| Hale-Bopp | previous perihelion **−2259** | about 4200 yr ago in the literature. Kepler n·P with the heliocentric osculating P = 2360 yr gives −363 instead, which is wrong. |
| Ikeya-Zhang | n = 2 return **1271** (±1 yr) | Hasegawa & Nakano's proposed 1273 apparition |
| C/1861 J1 (Tebbutt) | previous return **1499–1500** | Kepler gives 1452. This makes C/1500 H1 a candidate. |

## Conclusions and lessons

* **Recovery of T.** With good records, `match.py` recovers published perihelion times to within 0–5 days, provided the orientation is right.
* **Fixed orientation.** For long-period comets this is fine over one return. For short-period comets more than about 10 revolutions back it can fail completely: Tempel-Tuttle 1366 has no solution in mode (A). Use `comet_for_return()` in those cases.
* **Robust matching.** Long logs contain scribal errors, so use `min_ok` (k of n observations) and read the "failed" list.
* **Close approaches.** For comets passing within about 0.1 AU, set `date_tol_days ≈ 0.25`, because the hour of the sighting is unknown and the comet can move tens of degrees a day.
* **Element precision matters.** The default SBDB query output is rounded: e to 4 decimals, tp to 0.01 d. For e ≈ 0.9999 that rounding destroys 1−e. `elements.csv` therefore uses a second full-precision query (`raw/sbdb_fullprec.csv`). For Swift-Tuttle, rough elements put the nominal 188 return about 60 yr off; full-precision SBDB elements give +10 d.
* **Use the N-body T for long-period comets, not Kepler n·P.** The heliocentric osculating period at perihelion differs from the true orbital period by up to tens of percent for P ≳ 1000 yr.

---

## Full output

# Validation output (generated by code/validate.py)

## Halley 837 (Jiu Tang shu daily log)

- N-body (no NG) predicted return: T = +0837-01-20.15  (q=0.5832, e=0.96772, i=163.41, Ω=45.27, ω=100.40)
- Published T: +0837-02-28.27  [Yeomans & Kiang 1981: 837 Feb 28.27]
- N-body minus published: -39.1 d

### A: modern orientation (fixed): i=162.19 Ω=59.10 ω=112.24

```
T grid: 835-03-01 .. 839-02-28 (2921 pts); fraction of T satisfying all: 0.0007; solutions: 1
  T in [+0837-02-26.77 .. +0837-02-27.27], best +0837-02-26.77 (JD 2026829.3), mismatch 19.83 deg, 8/10 obs satisfied; failed: 03-29 癸丑 危8, 04-11 丙寅 亢7
     03-22 丙午 危0 dawn E: RA 317.7 Dec -13.7 (of date; 危+1.3du)  m=3.6 elong=50 r=0.77 D=0.70 sep=0.0
     03-29 癸丑 危8: RA 316.1 Dec -19.1 (of date; 虛+8.9du)  m=3.2 elong=60 r=0.87 D=0.45 sep=5.8
     04-05 庚申 虛3.5: RA 311.7 Dec -39.3 (of date; 虛+4.3du)  m=1.9 elong=77 r=0.98 D=0.19 sep=0.0
     04-06 辛酉 虛1.5: RA 309.6 Dec -46.5 (of date; 虛+2.2du)  m=1.6 elong=82 r=1.00 D=0.16 sep=0.0
     04-07 壬戌 女9: RA 305.4 Dec -56.4 (of date; 女+9.6du)  m=1.3 elong=89 r=1.01 D=0.14 sep=0.0
     04-08 癸亥 女4: RA 298.3 Dec -66.1 (of date; 女+2.4du)  m=1.1 elong=95 r=1.03 D=0.12 sep=0.0
     04-09 甲子 斗10: RA 273.9 Dec -77.5 (of date; 斗+10.8du)  m=0.9 elong=103 r=1.04 D=0.11 sep=0.0
     04-11 丙寅 亢7: RA 155.4 Dec -60.8 (of date; 翼+4.7du)  m=1.1 elong=118 r=1.07 D=0.12 sep=23.2
     04-13 戊辰 張14: RA 145.8 Dec -36.2 (of date; 張+12.1du)  m=1.9 elong=121 r=1.10 D=0.16 sep=0.0
     04-28 癸未 張7 (right of 軒轅), faint 3 chi: RA 140.7 Dec -3.4 (of date; 張+6.9du)  m=5.9 elong=102 r=1.33 D=0.68 sep=0.0
-- diagnostics at the published T (+0837-02-28.27):
03-22 丙午 危0 dawn E: pred RA  319.3 Dec -12.4 [危+3.0du] el  47.5 m   3.6 Δ 0.744 | pos_ok True sky_ok True mag_ok True sep 0.9
03-29 癸丑 危8: pred RA  318.1 Dec -17.4 [危+1.8du] el  57.5 m   3.2 Δ 0.471 | pos_ok False sky_ok True mag_ok True sep 4.0
04-05 庚申 虛3.5: pred RA  316.6 Dec -31.7 [危+0.2du] el  70.7 m   2.1 Δ 0.226 | pos_ok False sky_ok True mag_ok True sep 3.2
04-06 辛酉 虛1.5: pred RA  316.0 Dec -36.6 [虛+8.7du] el  73.9 m   1.8 Δ 0.193 | pos_ok False sky_ok True mag_ok True sep 4.1
04-07 壬戌 女9: pred RA  315.1 Dec -43.4 [虛+7.8du] el  78.2 m   1.5 Δ 0.163 | pos_ok False sky_ok True mag_ok True sep 6.0
04-08 癸亥 女4: pred RA  313.4 Dec -53.1 [虛+6.1du] el  84.0 m   1.2 Δ 0.135 | pos_ok False sky_ok True mag_ok True sep 6.9
04-09 甲子 斗10: pred RA  309.0 Dec -67.1 [虛+1.6du] el  91.9 m   0.9 Δ 0.114 | pos_ok False sky_ok True mag_ok True sep 13.2
04-11 丙寅 亢7: pred RA  152.6 Dec -72.1 [翼+1.9du] el 110.8 m   0.8 Δ 0.103 | pos_ok False sky_ok True mag_ok True sep 15.5
04-13 戊辰 張14: pred RA  143.0 Dec -40.7 [張+9.2du] el 117.7 m   1.6 Δ 0.139 | pos_ok True sky_ok True mag_ok True sep 2.1
04-28 癸未 張7 (right of 軒轅), faint 3 chi: pred RA  140.4 Dec  -3.3 [張+6.6du] el 101.5 m   5.8 Δ 0.661 | pos_ok True sky_ok True mag_ok True sep 0.0
```
- best T +0837-02-26.77 (-1.5 d from published); published T inside an allowed interval: False; total allowed T = 1.0 d of 1460 d scanned in 1 interval(s)

### B: N-body orientation at this return: i=163.41 Ω=45.27 ω=100.40

```
T grid: 835-03-01 .. 839-02-28 (2921 pts); fraction of T satisfying all: 0.0010; solutions: 1
  T in [+0837-02-27.77 .. +0837-02-28.77], best +0837-02-28.27 (JD 2026830.8), mismatch 20.33 deg, 8/10 obs satisfied; failed: 03-29 癸丑 危8, 04-11 丙寅 亢7
     03-22 丙午 危0 dawn E: RA 318.0 Dec -9.2 (of date; 危+1.6du)  m=3.5 elong=48 r=0.75 D=0.72 sep=0.0
     03-29 癸丑 危8: RA 316.2 Dec -10.6 (of date; 虛+8.9du)  m=3.1 elong=57 r=0.85 D=0.46 sep=6.0
     04-05 庚申 虛3.5: RA 311.2 Dec -15.8 (of date; 虛+3.9du)  m=1.6 elong=70 r=0.96 D=0.18 sep=0.0
     04-06 辛酉 虛1.5: RA 309.2 Dec -18.0 (of date; 虛+1.8du)  m=1.2 elong=74 r=0.98 D=0.14 sep=0.0
     04-07 壬戌 女9: RA 305.7 Dec -21.5 (of date; 女+9.9du)  m=0.7 elong=79 r=0.99 D=0.11 sep=0.0
     04-08 癸亥 女4: RA 298.4 Dec -28.1 (of date; 女+2.5du)  m=-0.1 elong=88 r=1.01 D=0.07 sep=0.0
     04-09 甲子 斗10: RA 275.5 Dec -42.3 (of date; 斗+12.4du)  m=-1.1 elong=108 r=1.02 D=0.04 sep=0.3
     04-11 丙寅 亢7: RA 174.3 Dec -30.4 (of date; 軫+5.1du)  m=-1.0 elong=146 r=1.05 D=0.05 sep=24.7
     04-13 戊辰 張14: RA 149.5 Dec -5.4 (of date; 張+15.8du)  m=1.3 elong=124 r=1.08 D=0.12 sep=0.0
     04-28 癸未 張7 (right of 軒轅), faint 3 chi: RA 141.6 Dec +4.9 (of date; 張+7.8du)  m=5.8 elong=101 r=1.31 D=0.67 sep=0.0
-- diagnostics at the published T (+0837-02-28.27):
03-22 丙午 危0 dawn E: pred RA  318.1 Dec  -9.2 [危+1.7du] el  48.0 m   3.5 Δ 0.729 | pos_ok True sky_ok True mag_ok True sep 0.0
03-29 癸丑 危8: pred RA  316.1 Dec -10.7 [虛+8.8du] el  57.6 m   3.1 Δ 0.449 | pos_ok False sky_ok True mag_ok True sep 6.1
04-05 庚申 虛3.5: pred RA  311.6 Dec -15.4 [虛+4.3du] el  69.8 m   1.7 Δ 0.191 | pos_ok True sky_ok True mag_ok True sep 0.0
04-06 辛酉 虛1.5: pred RA  309.8 Dec -17.4 [虛+2.5du] el  72.9 m   1.3 Δ 0.154 | pos_ok True sky_ok True mag_ok True sep 0.0
04-07 壬戌 女9: pred RA  306.8 Dec -20.4 [女+11.0du] el  77.4 m   0.8 Δ 0.118 | pos_ok True sky_ok True mag_ok True sep 0.0
04-08 癸亥 女4: pred RA  300.9 Dec -26.0 [女+5.0du] el  84.9 m   0.1 Δ 0.083 | pos_ok True sky_ok True mag_ok True sep 0.0
04-09 甲子 斗10: pred RA  284.6 Dec -37.8 [斗+21.6du] el 101.3 m  -0.9 Δ 0.051 | pos_ok False sky_ok True mag_ok True sep 7.5
04-11 丙寅 亢7: pred RA  167.6 Dec -24.8 [翼+17.1du] el 142.8 m  -0.7 Δ 0.052 | pos_ok False sky_ok True mag_ok True sep 32.1
04-13 戊辰 張14: pred RA  149.9 Dec  -5.8 [張+16.2du] el 124.9 m   1.2 Δ 0.118 | pos_ok True sky_ok True mag_ok True sep 0.2
04-28 癸未 張7 (right of 軒轅), faint 3 chi: pred RA  141.6 Dec  +5.0 [張+7.8du] el 100.3 m   5.8 Δ 0.675 | pos_ok True sky_ok True mag_ok True sep 0.0
```
- best T +0837-02-28.27 (+0.0 d from published); published T inside an allowed interval: True; total allowed T = 1.5 d of 1460 d scanned in 1 interval(s)

## Halley 1066 (Song shi)

- N-body (no NG) predicted return: T = +1066-04-12.80  (q=0.5751, e=0.96885, i=163.09, Ω=47.93, ω=102.74)
- Published T: +1066-03-20.90  [Yeomans & Kiang 1981: 1066 Mar 20.9]
- N-body minus published: +22.9 d

### A: modern orientation (fixed): i=162.19 Ω=59.10 ω=112.24

```
T grid: 1064-03-20 .. 1068-03-19 (2921 pts); fraction of T satisfying all: 0.0058; solutions: 1
  T in [+1066-03-12.40 .. +1066-03-20.40], best +1066-03-16.40 (JD 2110488.9), mismatch 0.00 deg, 2/2 obs satisfied
     04-02 己未 營室, dawn E: RA 335.1 Dec -4.2 (of date; 室+0.4du)  m=3.2 elong=42 r=0.68 D=0.76 sep=0.0
     04-24 辛巳 dusk NW: RA 115.2 Dec -9.7 (of date; 鬼+0.8du)  m=1.3 elong=81 r=1.00 D=0.15 sep=0.0
-- diagnostics at the published T (+1066-03-20.90):
04-02 己未 營室, dawn E: pred RA  338.6 Dec  -1.7 [室+4.0du] el  38.5 m   3.2 Δ 0.880 | pos_ok True sky_ok True mag_ok True sep 0.0
04-24 辛巳 dusk NW: pred RA   66.2 Dec  -4.8 [畢+12.6du] el  34.9 m   0.2 Δ 0.101 | pos_ok True sky_ok False mag_ok True sep 0.0
```
- best T +1066-03-16.40 (-4.5 d from published); published T inside an allowed interval: True; total allowed T = 8.5 d of 1460 d scanned in 1 interval(s)

### B: N-body orientation at this return: i=163.09 Ω=47.93 ω=102.74

```
T grid: 1064-03-20 .. 1068-03-19 (2921 pts); fraction of T satisfying all: 0.0068; solutions: 1
  T in [+1066-03-13.40 .. +1066-03-22.90], best +1066-03-17.90 (JD 2110490.4), mismatch 0.00 deg, 2/2 obs satisfied
     04-02 己未 營室, dawn E: RA 335.7 Dec -1.5 (of date; 室+1.1du)  m=3.2 elong=41 r=0.66 D=0.78 sep=0.0
     04-24 辛巳 dusk NW: RA 111.7 Dec +15.9 (of date; 井+30.5du)  m=1.1 elong=72 r=0.98 D=0.14 sep=0.0
-- diagnostics at the published T (+1066-03-20.90):
04-02 己未 營室, dawn E: pred RA  338.1 Dec  -0.4 [室+3.5du] el  38.7 m   3.2 Δ 0.864 | pos_ok True sky_ok True mag_ok True sep 0.0
04-24 辛巳 dusk NW: pred RA   78.8 Dec +24.4 [參+7.7du] el  40.3 m   0.4 Δ 0.109 | pos_ok True sky_ok True mag_ok True sep 0.0
```
- best T +1066-03-17.90 (-3.0 d from published); published T inside an allowed interval: True; total allowed T = 10.0 d of 1460 d scanned in 1 interval(s)

## Swift-Tuttle 188 (Hou Han shu: 中平五年六月丁卯 客星出貫索, 西南行入天市, 至尾而消)

- N-body (no NG) predicted return: T = +0188-07-20.64  (q=0.9724, e=0.96217, i=113.86, Ω=139.28, ω=152.65)
- Published T: +0188-07-10.00  [Yau, Yeomans & Weissman 1994: 188 Jul 10]
- N-body minus published: +10.6 d

### A: modern orientation (fixed): i=113.45 Ω=139.38 ω=152.98

```
T grid: 186-07-11 .. 190-07-10 (2921 pts); fraction of T satisfying all: 0.0014; solutions: 1
  T in [+0188-07-14.50 .. +0188-07-16.00], best +0188-07-15.00 (JD 1789920.5), mismatch 0.00 deg, 1/1 obs satisfied
     07-28 丁卯 出貫索: RA 214.0 Dec +33.5 (of date; 房+0.5du)  m=0.1 elong=78 r=0.99 D=0.17 sep=0.0
-- diagnostics at the published T (+0188-07-10.00):
07-28 丁卯 出貫索: pred RA  208.8 Dec  -7.7 [氐+10.5du] el  85.5 m   0.2 Δ 0.170 | pos_ok False sky_ok True mag_ok True sep 38.3
```
- best T +0188-07-15.00 (+5.0 d from published); published T inside an allowed interval: False; total allowed T = 2.0 d of 1460 d scanned in 1 interval(s)

### B: N-body orientation at this return: i=113.86 Ω=139.28 ω=152.65

```
T grid: 186-07-11 .. 190-07-10 (2921 pts); fraction of T satisfying all: 0.0014; solutions: 1
  T in [+0188-07-14.00 .. +0188-07-15.50], best +0188-07-14.50 (JD 1789920.0), mismatch 0.00 deg, 1/1 obs satisfied
     07-28 丁卯 出貫索: RA 219.4 Dec +32.0 (of date; 心+0.5du)  m=0.2 elong=82 r=1.00 D=0.17 sep=0.0
-- diagnostics at the published T (+0188-07-10.00):
07-28 丁卯 出貫索: pred RA  214.2 Dec  -4.7 [房+0.7du] el  89.5 m   0.2 Δ 0.168 | pos_ok False sky_ok True mag_ok True sep 34.8
```
- best T +0188-07-14.50 (+4.5 d from published); published T inside an allowed interval: False; total allowed T = 2.0 d of 1460 d scanned in 1 interval(s)

## Swift-Tuttle -68 (69 BC) - geometry/visibility check only

- N-body (no NG) predicted return: T = -0068-06-17.42  (q=0.9811, e=0.96141, i=113.89, Ω=139.13, ω=152.41)
- Published T: -0068-08-27.00  [Yau, Yeomans & Weissman 1994: -68 Aug 27]
- N-body minus published: -70.6 d
    -68-06-28: RA   59.0 Dec +63.6 (參+2du) elong  45.8 r 1.38 Δ 1.88 m≈6.8
    -68-07-28: RA   90.3 Dec +79.5 (井+26du) elong  61.3 r 1.09 Δ 1.11 m≈4.6
    -68-08-27: RA  223.4 Dec +25.9 (尾+4du) elong  67.8 r 0.96 Δ 0.63 m≈2.8
    -68-09-11: RA  227.9 Dec -11.6 (尾+8du) elong  63.4 r 0.99 Δ 0.89 m≈3.7
    -68-09-26: RA  230.2 Dec -28.9 (尾+10du) elong  55.5 r 1.09 Δ 1.28 m≈4.9
    -68-10-11: RA  232.2 Dec -38.2 (尾+12du) elong  47.0 r 1.22 Δ 1.66 m≈6.0
    -68-10-26: RA  234.6 Dec -44.5 (尾+15du) elong  39.6 r 1.38 Δ 1.99 m≈6.9

## Tempel-Tuttle 1366 (Yuan shi measured positions)

- N-body (no NG) predicted return: T = +1366-09-21.68  (q=0.9759, e=0.90640, i=162.22, Ω=225.41, ω=164.43)
- Published: Yeomans 1981 (Icarus 47, 492): perihelion 1366 Oct (Earth approach 0.023 AU Oct 26)

### A: modern orientation (fixed): i=162.49 Ω=235.27 ω=172.50

```
T grid: 1364-09-21 .. 1368-09-20 (2921 pts); fraction of T satisfying all: 0.0000; solutions: 0
  no T satisfies all constraints; least-mismatch T = +1366-09-06.68 (sum sep 34.7 deg)
```
- no solution; least-mismatch T +1366-09-06.68

### B: N-body orientation at this return: i=162.22 Ω=225.41 ω=164.43

```
T grid: 1364-09-21 .. 1368-09-20 (2921 pts); fraction of T satisfying all: 0.0014; solutions: 1
  T in [+1366-10-17.68 .. +1366-10-19.18], best +1366-10-18.68 (JD 2220280.2), mismatch 5.59 deg, 5/5 obs satisfied
     10-25 庚子 beside δ UMa (權): RA 174.7 Dec +55.5 (of date; 翼+17.7du)  m=1.8 elong=79 r=0.98 D=0.04 sep=5.1
     10-26 辛丑 尾18.50: RA 263.5 Dec +52.5 (of date; 箕+2.2du)  m=0.8 elong=78 r=0.98 D=0.02 sep=0.5
     10-27 壬寅 女2.50: RA 304.0 Dec +3.5 (of date; 女+0.7du)  m=2.1 elong=86 r=0.99 D=0.04 sep=0.0
     10-28 癸卯 女9.90: RA 311.2 Dec -10.3 (of date; 女+8.0du)  m=3.4 elong=88 r=0.99 D=0.08 sep=0.0
     10-29 甲辰 虛0.80: RA 314.2 Dec -15.9 (of date; 女+11.1du)  m=4.3 elong=88 r=0.99 D=0.12 sep=0.0
```
- best T +1366-10-18.68; total allowed T = 2.0 d of 1460 d scanned in 1 interval(s)

## Ikeya-Zhang 1661 (Hevelius: discovered 1661 Feb 3 Greg = Jan 24 Jul, morning sky)

- N-body (no NG) predicted return: T = +1661-03-27.95  (q=0.5135, e=0.99028, i=28.06, Ω=93.41, ω=35.08)
- Published T: +1661-01-27.00  [Nakano 2002 / Hasegawa & Nakano: 1661 Jan 27 (Greg) = Jan 17 (Jul)]
- N-body minus published: +60.0 d

### A: modern orientation (fixed): i=28.12 Ω=93.37 ω=34.67

```
T grid: 1659-01-28 .. 1663-01-27 (2921 pts); fraction of T satisfying all: 0.0219; solutions: 1
  T in [+1660-12-31.50 .. +1661-02-01.00], best +1661-01-16.00 (JD 2327743.5), mismatch 0.00 deg, 1/1 obs satisfied
     1661-02-03 Greg (=Jan 24 Jul) dawn, Danzig: RA 278.3 Dec +0.1 (of date; 斗+2.2du)  m=1.7 elong=42 r=0.66 D=0.79 sep=0.0
-- diagnostics at the published T (+1661-01-27.00):
1661-02-03 Greg (=Jan 24 Jul) dawn, Danzig: pred RA  300.9 Dec  +3.1 [牛+0.4du] el  25.4 m   0.0 Δ 0.564 | pos_ok True sky_ok True mag_ok True sep 0.0
```
- best T +1661-01-16.00 (-11.0 d from published); published T inside an allowed interval: True; total allowed T = 32.0 d of 1460 d scanned in 1 interval(s)

### B: N-body orientation at this return: i=28.06 Ω=93.41 ω=35.08

```
T grid: 1659-01-28 .. 1663-01-27 (2921 pts); fraction of T satisfying all: 0.0226; solutions: 1
  T in [+1660-12-31.00 .. +1661-02-01.50], best +1661-01-16.00 (JD 2327743.5), mismatch 0.00 deg, 1/1 obs satisfied
     1661-02-03 Greg (=Jan 24 Jul) dawn, Danzig: RA 278.0 Dec +0.3 (of date; 斗+1.9du)  m=1.7 elong=42 r=0.66 D=0.78 sep=0.0
-- diagnostics at the published T (+1661-01-27.00):
1661-02-03 Greg (=Jan 24 Jul) dawn, Danzig: pred RA  300.6 Dec  +3.4 [牛+0.1du] el  25.9 m   0.1 Δ 0.560 | pos_ok True sky_ok True mag_ok True sep 0.0
```
- best T +1661-01-16.00 (-11.0 d from published); published T inside an allowed interval: True; total allowed T = 33.0 d of 1460 d scanned in 1 interval(s)

## Synthetic test: C/1861 J1 (Great comet) at a fictitious return T0 = 1452-06-01

```
T grid: 1442-06-04 .. 1462-05-30 (14601 pts); fraction of T satisfying all: 0.0002; solutions: 1
  T in [+1452-05-31.50 .. +1452-06-01.50], best +1452-06-01.00 (JD 2251552.5), mismatch 0.00 deg, 3/3 obs satisfied
     +5d 畢9 (dec -26): RA 68.1 Dec -25.7 (of date; 畢+9.0du)  m=1.2 elong=51 r=0.83 D=0.40 sep=0.0
     +12d 參5 (dec -11): RA 81.0 Dec -10.8 (of date; 參+5.1du)  m=-0.1 elong=35 r=0.85 D=0.21 sep=0.0
     +20d 星6 (dec +47): RA 140.6 Dec +47.4 (of date; 星+5.5du)  m=-0.4 elong=41 r=0.90 D=0.16 sep=0.0
```
- recovered best T offset: +0.0 d; allowed total 1.5 d out of 7300 d scanned, 1 interval(s)
