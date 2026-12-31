"""One linked orbit for C/1743 X1 through 1402, 1032 and 676.

Run from the repository root:  python3 code/linked_orbit_1402.py

The 1402 and 676 attributions use separate N-body returns (n = 1 and n = 3) of the literature
orbit of C/1743 X1 (period 354 +- 63 yr, Meyer & Kronk), each with T free.  Here a single
clone is conditioned on the 1402 perihelion of the review (T = 1402-03-22) by scaling the epoch
period, and integrated back through the n = 2 and n = 3 returns (nbody.integrate_back, the
integrator of the era runs).  The neighbouring clones show how strongly the earlier dates depend
on the 1402 date.  Output: data/strong_cases/linked_orbit_1402.csv
"""
import csv
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import astro  # noqa: E402
import match  # noqa: E402
import nbody  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FACS = [1.0, 1.0112, 1.0113, 1.0114, 1.01141, 1.01142, 1.01143, 1.01144, 1.0115, 1.0116]


def main():
    c = match.load_comet("C/1743 X1", path=os.path.join(ROOT, "data", "elements_historic.csv"))
    el = dict(q=c["q"], e=c["e"], i=c["i"], om=c["om"], w=c["w"], tp=c["tp"], epoch=c["epoch"])
    res = nbody.integrate_back(el, astro.parse_date("0600-01-01"), period_factors=FACS, max_passages=3)
    rows = []
    for f, ps in zip(FACS, res):
        r = dict(period_factor=f, P_epoch_y=round(354.0 * f, 2), **{f"T_n{k + 1}": astro.fmt_jd(p["T"]) for k, p in enumerate(ps)})
        rows.append(r)
        print(r)
    with open(os.path.join(ROOT, "data", "strong_cases", "linked_orbit_1402.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, list(rows[0]))
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main()
