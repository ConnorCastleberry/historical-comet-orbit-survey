"""Final strict grades: the published grades of the catalogue workbook plus the
uniform dark-sky altitude rule for events before 1501 (Sec. 3-4 of the paper).

The match runs before 1500 applied no altitude filter.  code/altitude_pre1500.py
re-tests the graded fit of every STRONG or PLAUSIBLE event before 1501; an event
whose graded fit fails and for which no other fit of >= 3 observations passes
(result "FAIL" in data/derived/altitude_pre1500.csv) is graded WEAK, and so are
its PLAUSIBLE records.  Events that pass, that fail with the graded comet but
pass with another comet ("FAIL (grade kept via other fit)"), or that cannot be
tested keep their grade.  No STRONG event fails.

The rule as stated: an event passes if the dark-sky condition holds at some
perihelion time T within its fitted range (code/altitude_fullrange.py, output
data/derived/altitude_fullrange.out, re-tests the five events that fail at the
graded T).  E0113 (AD 149, C/1807 R1) passes at every fitted T (Aug 31 - Sep 21)
and is therefore not downgraded.  E0054 (110 BC) passes on the catalogued-date
encoding only because Santai is not tested, and E0352 (905) passes only under
its hand encoding; both are kept WEAK on that basis.  607 and 1080 never pass.
"""
import csv
import os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ALT = os.path.join(ROOT, "data", "derived", "altitude_pre1500.csv")
# fails at the graded T but passes at fitted T (altitude_fullrange.out): AD 149
FULL_RANGE_PASS = {"E0113"}


def altitude_downgrades(path=ALT):
    """Event IDs downgraded from PLAUSIBLE to WEAK by the altitude rule."""
    if not os.path.exists(path):
        raise FileNotFoundError(f"{path}: run python3 code/altitude_pre1500.py first")
    with open(path, encoding="utf-8") as f:
        return sorted(r["event"] for r in csv.DictReader(f)
                      if r["result"] == "FAIL" and r["grade"].startswith("PLAUSIBLE")
                      and r["event"] not in FULL_RANGE_PASS)
