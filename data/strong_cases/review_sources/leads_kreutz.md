# LEAD: kreutz — C/1882 R1 A–D previous returns vs a single parent; Ikeya-Seki ~1118; C/1843 D1; progenitors 371 BC, 1106, 1138

**VERDICTS**
| question | verdict |
|---|---|
| Separate previous returns of 1882 R1 fragments A/B/C/D at 1230/1146/1042/965 (predicted_returns.csv) | **rejected** (as physical predictions): the four nuclei formed at the 1882 perihelion; before 1882 there was one body with one previous perihelion. The four dates are artefacts of applying post-split periods backwards. |
| Previous return of the 1882 parent | **plausible: 1138** (Chinese comet of 1138, Song shi; T fit 1138-07-19..08-25, matching Sekanina 2025's T 1138 Aug 1). 1106 is the alternative (Marsden 1967), geometrically just as good, but outside the R1-B 1σ window. |
| Great comet of 1106 (X/1106 C1) as a Kreutz sungrazer | **strong** (13 records, 11 cultures; 6/6 dated dusk-W/SW constraints fit any Kreutz orbit with T 1106-01-21..02-03; m −1.5…−3.6 with the 1882 M1) |
| 1106 → C/1843 D1 (Sekanina 2025) | **plausible** (needs P ≈ 737 yr vs our poorly determined 513 ± 94 yr: 2.4σ; inside our 3σ window 1054–1614) |
| Ikeya-Seki (C/1965 S1-A) previous return ~1118 (1σ 1101–1134) | **plausible via 1106 (inside 1σ) or 1138 (1.3σ)**; no separate Kreutz-type record 1108–1134 in our files (E1108, E1110, E1113, E1114, E1123, E1124 give no Kreutz fit) |
| 371 BC (Aristotle/Ephorus/Diodorus comet) as Kreutz progenitor | **plausible / non-specific**: Kreutz geometry reproduces "rose in the west at sunset in winter, many nights" for T −372-12-14 .. −371-01-20 (or −371-01-30..04-20); 4.6–6.6 % of T over 4 years fit |

Status: complete (2026-12-15). Earlier cut-off run left leads/code/kreutz_lw.py and kreutz_recordscan.py (not needed
in the end; kreutz_recordscan.py imports a module `lw`, i.e. kreutz_lw.py under another name).

## Orbits used (predicted_returns*.csv, N-body osculating angles of the named return)
| member | P (yr) ± σ | n=1 T_nbody | 1σ | 3σ |
|---|---|---|---|---|
| 1882 R1-A | 669 ± 15 | 1230-08-03 | 1216–1245 | 1183–1278 |
| 1882 R1-B | 761 ± 26 | 1146-07-18 | 1121–1171 | 1068–1225 |
| 1882 R1-C | 874 ± 20 | 1042-10-04 | 1024–1061 | 982–1103 |
| 1882 R1-D | 952 ± 27 | 965-03-24 | 940–990 | 885–1046 |
| 1965 S1-A Ikeya-Seki | 880 ± 18 | 1118-03-08 | 1101–1134 | 1064–1172 |
| 1843 D1 | 513 ± 94 (45-d arc) | 1333-05-15 | 1241–1426 | 1054–1614 |
All Kreutz members have nearly the same orientation (q 0.005–0.008, i ≈ 140–144°, Ω ≈ 340–346°, ω ≈ 64–84° at
these epochs), so **sky geometry cannot tell members apart**; only timing (period) and brightness can.

## Evidence table
| event | records | constraint | Kreutz fit (this run, mag_limit 6, geometry) | implied period to 1882.71 / 1965.80 / 1843.16 |
|---|---|---|---|---|
| E1106 | west-108..111, korea-japan-089, deep-goryeo-026, cn-song-068/069, armenian-georgian-007, byzantine-011, rus-slavic-011, syriac-006, vietnam-014 | 6 dated dusk W/SW sightings (Baghdad, Kaesong, Kaifeng 奎, Edessa, England, Thang Long) | R1-B, R1-C, Ikeya-Seki, 1843 D1 orientations all: T **1106-01-21..02-03** 6/6 (best 01-27); secondary T 03-03..03-09 5/6 | 776.6 / 859.7 / 737.1 yr |
| E1138 | cn-song-082 (紹興八年七月辛亥 彗出東方 … 八月丁丑 滅; 1138-09-03..09-29) | dawn E 09-03; still visible 09-20 | R1-B/C: T **1138-07-19..08-25** (best 08-06, m 2.0) or 09-09..09-15; Ikeya-Seki: 09-09..09-15; 1843 D1: 08-23..08-24 or 09-09..09-16 | 744.1 / 827.2 / 704.6 yr |
| R1-D nominal 965 | E0943 (943-11-05 角 dawn E), E0947 (947 張, E) in match-900-999.csv | Kreutz geometry fits both | (generic sungrazer) | — not a fragment-specific return |
| R1-C nominal 1042 | E1000-20 (1041-09-01 星 dawn E, Korea 8th & 10th month) 3/3 in match-1000-1099.csv | | generic | — |
| R1-B nominal 1146 | E1145 = 1P/Halley; E1146/E1147 no Kreutz fit (match-1100-1199_raw.json) | | none | — |
| R1-A nominal 1230 | E1230 no Kreutz fit; E1218, E1221, E1241 single-position fits (match-1200-1299_results.json) | | weak | — |
| −372/−371 | west-004/005/006 (Seneca/Aristotle/Callisthenes, Diodorus) | Greece dusk W winter ±40 d; still visible ~Feb | R1-B n=3 / R1-C n=3 / 1843 D1 n=3 orientations: T −372-12-14..−371-01-20 or −371-01-30..04-20; comet at Dec −31…−45 (low from Greece) | — (n=3 windows of R1-B and 1843 D1 contain −371) |

Period consistency: 1138 → 1882 needs 744 yr (R1-B 761 ± 26: 0.7σ; R1-B N-body 1σ window 1121–1171 contains 1138);
1106 → 1882 needs 777 yr (0.6σ in Kepler P, but 40 yr before the N-body 1σ window). 1106 → Ikeya-Seki needs 860 yr
(880 ± 18: 1.1σ, inside the N-body 1σ window); 1138 → Ikeya-Seki 827 yr (3σ). The two great comets of 1106 and 1138,
32 yr apart, are both Kreutz-compatible; the simplest reading that satisfies all windows is the literature's:
**1106 → C/1843 D1 (and possibly the 1965 S1 line), 1138 → C/1882 R1**.

## Literature check
- Sekanina (2025), arXiv:2505.14662 "The Great Comets of 1843 and 1882 at Their Previous Return to Perihelion":
  C/1843 D1 ← X/1106 C1 (T 1106 Feb 2.0 TT, P 748.0 yr); C/1882 R1 ← Chinese comet of 1138 (Ho 403; T 1138 Aug 1.0 TT,
  P 754.4 yr; future barycentric 744.1 yr); Ikeya-Seki previous perihelion ~1140 (Sekanina & Kracht 2022,
  arXiv:2206.10827). Hasegawa & Nakano gave 1106 T Jan 26 ± 5 (rejected by Sekanina because of the Gembloux sighting).
  Our independent fits: 1106 T 01-21..02-03 (contains both), 1138 T 07-19..08-25 (contains Aug 1).
- Marsden (1967): 1882 R1 and 1965 S1 from a common parent at the previous perihelion, ~1106 (now disputed).
- 371 BC: the Aristotle comet is the classical candidate progenitor of the whole Kreutz system (Sekanina & Chodas
  2007 discuss it, per the literature notes in matches/; not re-fetched).

## Work log
- Read predicted_returns.csv/historic for all Kreutz rows; grepped matches/match-900-999.csv, match-1000-1099.csv,
  matches/code/match-1100-1199_raw.json, match-1200-1299_results.json for Kreutz members (no new scans of those eras).
- `leads_grep.py 1106-01-01 1106-12-31` (crashes at a records2 file lacking original_text after printing the 1106
  records; harmless) and `leads_grep.py -0375-01-01 -0369-12-31`.
- New script leads/code/kreutz_lead.py (~2 s): E1106 and E1138 observation sets copied from
  matches/code/match-1100-1199_run.py, plus a Greek −372 set; scanned with R1-B, R1-C, Ikeya-Seki, 1843 D1 (n=1) and
  R1-B, R1-C, 1843 D1 (n=3) orientations, step 0.5 d, mag_limit 6. Results in the table above.
- Web: 1 search; fetched arXiv:2505.14662v2 (summary of conclusions).
