"""Rule-grade event counts under other thresholds of the grading rule (Section 4).

Run from the repository root:  python3 code/threshold_sensitivity.py
Varies one threshold at a time: the minimum number of satisfied positions (3), the maximum
window fraction (1e-3) and the maximum number of rival comets for a literature-confirmed link (2).
The positional counts and altitude credits of the baseline are used unchanged; the altitude test
was run only for rows meeting the baseline criteria, so variants that loosen a criterion can only
promote rows whose altitude was tested.  Output: data/derived/threshold_sensitivity.csv
"""
import csv
import os
import sys
from collections import Counter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import grades as G  # noqa: E402

VARIANTS = [("baseline", {}), ("positions >= 2", {"npos": 2}), ("positions >= 4", {"npos": 4}),
            ("window fraction <= 1e-2", {"wf": 1e-2}), ("window fraction <= 1e-4", {"wf": 1e-4}),
            ("rivals <= 0", {"rivals": 0}), ("rivals <= 5", {"rivals": 5})]


def main():
    base = dict(G.THRESH)
    out = []
    for name, ch in VARIANTS:
        G.THRESH.update(base); G.THRESH.update(ch)
        _, ev = G.rule_grades()
        c = Counter(ev.values())
        out.append(dict(variant=name, STRONG=c["STRONG"], PLAUSIBLE=c["PLAUSIBLE"], WEAK=c["WEAK"],
                        NO_FIT=c["NO FIT"], REJECTED=c["REJECTED"]))
        print(out[-1])
    G.THRESH.update(base)
    with open(os.path.join(G.ROOT, "data", "derived", "threshold_sensitivity.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, list(out[0]))
        w.writeheader()
        w.writerows(out)


if __name__ == "__main__":
    main()
