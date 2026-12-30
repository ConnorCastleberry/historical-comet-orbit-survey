"""C/1861 J1 (Tebbutt) n=1 vs the 1500 comet (C/1500 H1). Run: python3 ttw_tebbutt1500.py"""
import numpy as np
import leads_common as L
from match import Observation as O, scan
KOR = dict(lat=37.6, lon=127.0); BJ = dict(lat=39.9, lon=116.4)
c, r = L.comet_return("C/1861 J1", 1)
print("orientation", c, "nominal T", r["T_nbody"], "1sig", r["win_1sig_lo"], r["win_1sig_hi"], "3sig", r["win_3sig_lo"], r["win_3sig_hi"])
def C(ra, dec, rad): return dict(ra=ra, dec=dec, radius=rad, frame="j2000")
obs = [
    O("1500-05-08", **BJ, label="CN 05-08 above Leibizhen (dawn)", sky="dawn", ra_range=(300, 358), dec_range=(-20, 10), mag_limit=5.5),
    O("1500-05-18", **KOR, label="KR 05-18 in Yingshi(室), dawn", mansion="室", sky="dawn", mag_limit=5.5),
    O("1500-06-17", **KOR, label="KR 06-17 above Nushi (psi Dra) in Ziwei", **C(265.5, 72.1, 8), mag_limit=5.5),
    O("1500-07-01", **KOR, label="KR 07-01 still seen", mag_limit=6.5),
]
lo, hi = L.ydate("1498-01-01"), L.ydate("1501-12-31")
res = scan(c, obs, lo, hi, step=1.0, min_ok=4)
print(L.describe(res) if hasattr(L, "describe") else res["solutions"][:3])
for k in (3, 4):
    res = scan(c, obs, lo, hi, step=0.5, min_ok=k)
    print(f"min_ok={k}: frac of scanned T ok={res['frac_T_ok']:.4f}; solutions:")
    for s in res["solutions"][:5]:
        print("  ", s["T_start_str"], "..", s["T_end_str"], "best", s["T_best_str"], "n_ok", s["n_ok"], "failed", s["failed"])
    if res["solutions"]:
        b = res["solutions"][0]
        for o in b["obs"]:
            print("     ", o)
# 1-sigma window specificity
w1lo, w1hi = L.ydate(r["win_1sig_lo"]), L.ydate(r["win_1sig_hi"])
res = scan(c, obs, w1lo, w1hi, step=0.5, min_ok=4)
print("fraction of 1sig window satisfying all 4:", res["frac_T_ok"], " -> days", res["frac_T_ok"] * (w1hi - w1lo))
w3lo, w3hi = L.ydate(r["win_3sig_lo"]), L.ydate(r["win_3sig_hi"])
res = scan(c, obs, w3lo, w3hi, step=0.5, min_ok=4)
print("fraction of 3sig window satisfying all 4:", res["frac_T_ok"])
# path at best T (and +-10 d) incl. Zaofu/Ligong/Shangshu checks
for T in ("1500-04-12", "1500-04-22", "1500-05-02"):
    print("path T=", T)
    print(L.fmt_rows(L.ephem(c, L.ydate(T), ["1500-04-01", "1500-04-15", "1500-04-25", "1500-05-08", "1500-05-18", "1500-05-25", "1500-06-01", "1500-06-08", "1500-06-17", "1500-07-01", "1500-07-10"], **KOR, hour=4.0)))
