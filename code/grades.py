"""Final strict grades: the published grades of the catalogue workbook plus the
uniform dark-sky altitude rule for events before 1501 (Sec. 3-4 of the paper).

The match runs before 1500 applied no altitude filter.  code/altitude_pre1500.py
re-tests the graded fit of every STRONG or PLAUSIBLE event before 1501; an event
whose graded fit fails and for which no other fit of >= 3 observations passes
(result "FAIL" in data/derived/altitude_pre1500.csv) is graded WEAK, and so are
its PLAUSIBLE records.  Events that pass, that fail with the graded comet but
pass with another comet ("FAIL (grade kept via other fit)"), or that cannot be
tested keep their grade.  No STRONG event fails.
"""
import csv
import os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ALT = os.path.join(ROOT, "data", "derived", "altitude_pre1500.csv")


def altitude_downgrades(path=ALT):
    """Event IDs downgraded from PLAUSIBLE to WEAK by the altitude rule."""
    if not os.path.exists(path):
        raise FileNotFoundError(f"{path}: run python3 code/altitude_pre1500.py first")
    with open(path, encoding="utf-8") as f:
        return sorted(r["event"] for r in csv.DictReader(f)
                      if r["result"] == "FAIL" and r["grade"].startswith("PLAUSIBLE"))
