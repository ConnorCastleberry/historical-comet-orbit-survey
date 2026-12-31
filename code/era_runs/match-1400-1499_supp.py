"""Supplement to match-1400-1499_run.py (resumed run, 2026-12-15).
The first run (match-1400-1499_run.py, runlog ../match-1400-1499_runlog.txt) finished all its events
but predates 21 records2 records.  This script (idempotent):
  * attaches records2 records to existing events (record_ids column + note), and
  * scans/adds the new events below with the same machinery (run_event, classify, strength).
Usage: python3 -I match-1400-1499_supp.py   (~10 s)
"""
import csv, os, sys, importlib.util, io, contextlib
HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("run14", os.path.join(HERE, "match-1400-1499_run.py"))
run = importlib.util.module_from_spec(spec); spec.loader.exec_module(run)
O, ev = run.O, run.ev
OUT = run.OUT
HANOI = dict(lat=21.03, lon=105.85)

ATTACH = {
    "E1402": ("persian-ottoman-other-008;rus-slavic-025;rus-slavic-026;rus-slavic-027", "Timurid + Rus' (Novgorod/Moscow/Pskov) tailed star Feb-Mar 1402"),
    "E1433": ("vietnam-035", "Vietnam leap 8th month 1433 comet in the west"),
    "E1439a": ("vietnam-036", "Vietnam 4th month 1439 (05-13..06-11) comet in the west; ~1 month after E1439a, before E1439b (tentative)"),
    "E1456": ("persian-ottoman-other-014;india-tibet-021", "Mamluk najm bi-dhanab 1456-05 in the east; Kashmiri (Srivara) comet E then W (speculative)"),
    "E1462": ("rus-slavic-029", "Gustynskaya 'terrible sign' in Poland after sunset 1462 (tentative)"),
    "E1468": ("rus-slavic-030", "Ruthenian 1468 star (dual)"),
    "E1472": ("persian-ottoman-other-015;rus-slavic-031;rus-slavic-032", "Mamluk tailed star W then E 1472-01; Rus' tailed star 1472-01"),
    "E1490": ("rus-slavic-033", "Rus' tailed star in the west 1491-01-09 (exact-day agreement with Korean record)"),
    "E1499": ("rus-slavic-035", "Ruthenian comet 1499"),
}
NEW = ["E1403b", "E1460a", "E1460b", "E1460k", "E1489", "E1492"]
ev("E1403b", "rus-slavic-028", "Rus'", [], scan_it=False,
   note="Rus' 6911 AM 10 Oct 1403 fiery spear-shaped object seen three times; no position (bolide or comet; 2 months before E1403).")
ev("E1460a", "vietnam-037", "Vietnamese", [
    O("1460-03-08", HANOI, "孛星 in field of Yi (翼分野), 2nd month (02-22..03-22)", mansion="翼", ra_slop=8,
      date_tol_days=14, date_step=2)],
   note="Vietnam 2nd month 1460 bo-star 'in the field-allocation (fenye) of Yi'. CAVEAT: 翼軫 is Annam's own "
        "astrological field, so 翼分野 may be astrological, not a sky position; tested as 'in Yi lodge'. No Chinese/Korean counterpart.")
ev("E1460b", "vietnam-038", "Vietnamese", [], scan_it=False,
   note="Vietnam 5th month 1460 white Chiyou banner E to W across the sky (comet tail, aurora or zodiacal light); no position.")
ev("E1460k", "india-tibet-022", "Kashmiri", [], scan_it=False,
   note="Literary simile c. 1460 (Srivara); no date/position.")
ev("E1489", "mesoamerica-001", "Nahua (Mexica)", [], scan_it=False,
   note="Year 10 Calli = 1489 (could extend to early 1490): 'very great comet ran'; no position. Nearest East Asian: C/1490 Y1 (E1490) if year-count offset.")
ev("E1492", "rus-slavic-034", "Ruthenian", [], scan_it=False,
   note="'Terrible star' 2 months ~Dec 1492 (Gustynskaya); probably misdated C/1490 Y1 (E1490).")


def main():
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        rows = run.main(NEW)
    log = buf.getvalue()
    old = list(csv.DictReader(open(OUT, encoding="utf-8")))
    old = [r for r in old if r["event_id"] not in NEW]
    for r in old:
        a = ATTACH.get(r["event_id"])
        if a and a[0].split(";")[0] not in r["record_ids"]:
            r["record_ids"] += ";" + a[0]
            r["notes"] += f" || Added records2: {a[1]}."
    allr = old + [{k: r.get(k, "") for k in run.COLS} for r in rows]
    allr.sort(key=lambda r: r["event_id"])
    with open(OUT, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=run.COLS); w.writeheader()
        for r in allr:
            w.writerow({k: r.get(k, "") for k in run.COLS})
    with open(os.path.join(HERE, "match-1400-1499_supp_runlog.txt"), "w") as f:
        f.write(log + f"\nwrote {OUT} ({len(allr)} rows)\n")
    print(log); print(f"wrote {OUT} ({len(allr)} rows)")


if __name__ == "__main__":
    main()
