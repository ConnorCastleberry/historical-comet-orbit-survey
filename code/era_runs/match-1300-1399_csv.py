"""Build matches/match-1300-1399.csv from the finished scan (match-1300-1399_raw.json),
plus supplementary events/attachments for records2 records added after the first run.
Usage: python3 -I match-1300-1399_csv.py      (~20 s; runs only the small supplementary scans)
Classification rules (same thresholds as match-1400-1499_run.py):
  kind 'pos'  : fit whose comet == literature comet -> KNOWN-CONFIRMED; other fits -> NEW-CANDIDATE
                (strength: strong wfrac<0.002 & >=2 positional obs; moderate wfrac<0.01 & >=2; else weak);
                literature comet present in our orbit set but not fitting -> KNOWN-CONTRADICTED;
                no fit -> UNMATCHED.
  kind 'dir'/'none' : not position-tested -> one UNMATCHED row; visibility-compatible returns listed in notes.
"""
import sys, os, csv, json, importlib.util
HERE = "/mnt/project-files/comets/matches/code/"
spec = importlib.util.spec_from_file_location("run13", HERE + "match-1300-1399_run.py")
run = importlib.util.module_from_spec(spec); spec.loader.exec_module(run)   # chdir's to orbits/code
evdef, match, astro = run.evdef, run.match, run.astro
O = evdef.O
OUT = "/mnt/project-files/comets/matches/match-1300-1399.csv"
COLS = "event_id,record_ids,date_first,date_last,cultures,positions_used,comet,return_n,T_best,T_range_fit,n_obs_ok,n_obs_total,window_fraction,peak_mag,classification,literature_ref,notes".split(",")
HANOI = dict(lat=21.03, lon=105.85)

LITREF = {
    "1P/Halley": "Yeomans & Kiang 1981 MNRAS 197, 633; Kronk 1999",
    "55P/Tempel-Tuttle": "Kanda 1933; Schubart 1965; Yeomans 1981 Icarus 47, 492",
    "12P/Pons-Brooks": "Meyer, Kobayashi, Nakano & Green 2020 (arXiv 2012.15583)",
}

# records2 (and other) records not in the original event definitions -> event they belong to
ATTACH = {
    "E1301": ("rus-slavic-019", "Rus' 'star with rays like a tail in the west' 1301 = Halley"),
    "E1304b": ("vietnam-028", "Vietnam 12th month 1304 comet in the south (same object as Korean 虛危 12-24..30)"),
    "E1313": ("vietnam-029;persian-ottoman-other-022", "Vietnam 3rd month 1313 comet in the west (= Jing, evening); Hebrew AM 5072 tailed star (year +-1, tentative)"),
    "E1337": ("vietnam-030", "Vietnam 1337-06-29 comet NE"),
    "E1362a": ("vietnam-032", "Vietnam 2nd month 1362 comet in the north"),
    "E1368": ("vietnam-033;rus-slavic-021;rus-slavic-022", "Vietnam 1st month 1368 comet among Mao stars; Rus' 6875/6876 spear-star/tailed star"),
    "E1381A": ("rus-slavic-023", "Rus' 6889 spear-shaped star E before dawn (tentative)"),
    "E1381B": ("rus-slavic-023", "Rus' 6889 spear-shaped star E before dawn (tentative)"),
    "E1382": ("rus-slavic-024", "Rus' 6890 spear-shaped star E before dawn (fits Korean 1382-09-19 E wall of Taiwei, morning)"),
}
# new events from records2 (no counterpart in the first run)
SUPP = [
    dict(id="E1361", records="vietnam-031", cultures="Vietnamese", kind="dir", min_ok=1, lit="",
         positions="1361-02-06..03-07 (month) NE, assumed dawn",
         obs=[O("1361-02-21", sky="dawn_east", date_tol_days=15, date_step=3, **HANOI)],
         note="Vietnam 1st month 1361 comet NE; no Chinese/Korean counterpart (possible 1-yr error for 1362 comets)."),
    dict(id="E1388b", records="vietnam-034", cultures="Vietnamese", kind="dir", min_ok=1, lit="",
         positions="1388-09-01..09-30 (month) W, assumed dusk",
         obs=[O("1388-09-15", sky="dusk_west", date_tol_days=15, date_step=3, **HANOI)],
         note="Vietnam 8th month 1388 comet in the west; no Chinese/Korean counterpart."),
    dict(id="E1363m", records="mesoamerica-008", cultures="Nahua (Mexica)", kind="none", min_ok=1, lit="",
         positions="year 1 Acatl = 1363 (+-1); two smoking stars painted", obs=[],
         note="Codex Mexicanus year glyph; no date/position; cf. E1362a-c, E1363a."),
    dict(id="E1364m", records="mesoamerica-009", cultures="Nahua (Mexica)", kind="none", min_ok=1, lit="",
         positions="year 1364 (+-1) smoking star", obs=[],
         note="Codex year glyph; no date/position; cf. E1364."),
    dict(id="E1331x", records="rus-slavic-020", cultures="Rus'", kind="none", min_ok=1, lit="",
         positions="1331-08-25 bright star over the church in daytime", obs=[],
         note="Index identifies as Venus in daylight; not a comet; not tested."),
]


def npos(obs):
    return sum(1 for o in obs if (o.mansion or o.asterism or o.ra is not None or o.ra_range or o.dec_range))


def strength(wf, n):
    if n == 0:
        return "no-position"
    if wf < 0.002 and n >= 2:
        return "strong"
    if wf < 0.01 and n >= 2:
        return "moderate"
    return "weak"


def comet_key(s):
    return s.split(" (")[0].strip()


def main():
    raw = json.load(open(HERE + "match-1300-1399_raw.json"))
    evs = {e["id"]: e for e in evdef.events()}
    cands = run.candidates()
    logs = []
    log = lambda s: (print(s, flush=True), logs.append(s))
    # supplementary scans
    for s in SUPP:
        evs[s["id"]] = s
        if s["obs"]:
            fits = run.run_event(s, cands, log)
        else:
            fits = []
        raw[s["id"]] = dict(ev={k: v for k, v in s.items() if k != "obs"}, obs=[o.label for o in s["obs"]], fits=fits)
    # 12P at 1313 (literature: computed, ruled out) - best near-miss for KNOWN-CONTRADICTED row
    c12 = [c for c in cands if c["name"] == "12P/Pons-Brooks" and abs(c["tp"] - astro.parse_date("1313-05-07")) < 50]
    e13 = evs["E1313"]
    r12 = match.scan(c12[0], e13["obs"], c12[0]["lo"], c12[0]["hi"], step=0.25, min_ok=1)
    miss12 = f"12P 1313 return (N-body T {astro.fmt_jd(c12[0]['tp'])}) scanned over +-{(c12[0]['hi']-c12[0]['lo'])/2:.0f} d: no fit; best-any T {astro.fmt_jd(r12['best_any_T'])} sep {r12['best_any_sep']:.1f} deg"
    log(miss12)

    rows = []
    for eid, rv in raw.items():
        e = evs[eid]
        obs = e["obs"] if e["kind"] != "none" else evdef.VIS_ONLY.get(eid, [])
        jds = [o.jd_ut() for o in obs]
        recs = e.get("records", "")
        att = ATTACH.get(eid)
        note_att = ""
        if att:
            recs = recs + ";" + att[0]
            note_att = f" Added records2: {att[1]}."
        base = dict(event_id=eid, record_ids=recs,
                    date_first=astro.fmt_jd(min(jds))[:10] if jds else "", date_last=astro.fmt_jd(max(jds))[:10] if jds else "",
                    cultures=e["cultures"], positions_used=e["positions"], n_obs_total=len(e["obs"]))
        if not jds and e["kind"] == "none":
            # date from positions text if possible
            base["date_first"] = e["positions"][:10] if e["positions"][:4].isdigit() else eid[1:5]
        lit = e.get("lit", "")
        litk = comet_key(lit) if lit else ""
        fits = rv["fits"]
        # periodic-comet fits >1 yr from that return's N-body T are artefacts of the wide periodic window
        # (e.g. 1P 'T 1305-01' for E1304b although 1P passed 1301-10, confirmed by E1301): drop and note
        bad = [f for f in fits if f.get("naked_eye") == "periodic"
               and abs(f["T_best_jd"] - astro.parse_date(f["T_nom"])) > 365]
        if bad:
            fits = [f for f in fits if f not in bad]
            note_att += " Dropped spurious periodic fits (T >1 yr from N-body passage): " + \
                ", ".join(f"{f['comet']} T {f['T_best'][:11]} vs {f['T_nom']}" for f in bad) + "."
            log(f"{eid}: dropped {[(f['comet'], f['T_best']) for f in bad]}")
        np_ = npos(e["obs"])
        if e["kind"] in ("dir", "none"):
            comp = sorted({f"{f['comet']} n={f['n']}" for f in fits})
            rows.append(dict(base, classification="UNMATCHED", literature_ref=lit,
                             notes=f"not position-tested ({'direction only' if e['kind']=='dir' else 'no position'}); "
                                   f"{len(comp)} returns merely visibility/direction-compatible: {', '.join(comp) if comp else 'none'}. "
                                   f"{e.get('note','')}{note_att}"))
            continue
        hit = False
        for f in sorted(fits, key=lambda f: f["window_fraction"]):
            known = bool(litk) and comet_key(f["comet"]) == litk
            hit |= known
            st = strength(f["window_fraction"], np_)
            det = "; ".join(f"{o['label']}: RA {o['ra_date']:.0f} Dec {o['dec_date']:+.0f} m {o['mag']:.1f} el {o['elong']:.0f} D {o['delta']:.2f}" for o in f["obs"])
            rows.append(dict(base, comet=f["comet"], return_n=f["n"], T_best=f["T_best"], T_range_fit=f["T_range"],
                             n_obs_ok=f["n_ok"], window_fraction=f"{f['window_fraction']:.5f}", peak_mag=f"{f['peak_mag']:.1f}",
                             classification="KNOWN-CONFIRMED" if known else "NEW-CANDIDATE",
                             literature_ref=(LITREF.get(litk, lit) if known else ""),
                             notes=f"strength={st}; matched {f['matched_days']:.2f} d of {f['window_days']:.0f} d 3sig window; failed={f['failed']}; "
                                   f"predicted peak m {f['peak_mag_app']:.1f} (M1 {f['M1']} {f['M1_source']}); visible(m<=5,el>=20) span {f['vis_span']} d "
                                   f"({f['vis_from']}..{f['vis_to']}); N-body nominal T {f['T_nom']}; {e.get('note','')}{note_att} || {det}"))
        if litk and not hit:
            in_set = litk in ("1P/Halley", "12P/Pons-Brooks", "55P/Tempel-Tuttle", "109P/Swift-Tuttle")
            if in_set:
                rows.append(dict(base, comet=litk, classification="KNOWN-CONTRADICTED", literature_ref=lit,
                                 notes=(miss12 + " - agrees with Meyer et al. 2020 rule-out." if eid == "E1313" else "literature comet scanned, no fit.") + note_att))
        if not fits:
            rows.append(dict(base, classification="UNMATCHED", literature_ref=lit,
                             notes=f"{len(cands)} candidate returns considered (those overlapping +-1 yr scanned), none fits (min_ok={e['min_ok']}). "
                                   f"{'Literature comet has no orbit in our set. ' if litk and 'not in set' in lit else ''}{e.get('note','')}{note_att}"))
    rows.sort(key=lambda r: (r["event_id"],))
    with open(OUT, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=COLS); w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in COLS})
    open(HERE + "match-1300-1399_csv_log.txt", "w").write("\n".join(logs) + f"\nwrote {OUT} ({len(rows)} rows)\n")
    print(f"wrote {OUT} ({len(rows)} rows)")


if __name__ == "__main__":
    main()
