"""Shared classification helper for match-300-499, match-1100-1199, match-1200-1299 (2nd resume, 2026-12-15).
Loaded with exec(open(...).read()) by the three <slug>_classify.py scripts.

Classification (MATCH_SPEC): KNOWN-CONFIRMED (fitting comet = literature link of the event), KNOWN-CONTRADICTED
(event has a literature link to a comet in our orbit set and that comet does not fit), NEW-CANDIDATE (fit, no link),
UNMATCHED (no fit).
Strength rule (caller's instruction): a fit is STRONG only if >=3 independent positions fit (positional observations =
mansion / asterism / RA(-range) / RA+Dec circle; direction-only (sky, dec_range) and no-position observations do not count;
observations on the same calendar day count once) AND no observation fails (n_obs_ok == n_obs_total); otherwise WEAK.
Kreutz-group orbits share one geometry, so a Kreutz fit is never comet-specific: flagged in notes.
"""
KREUTZ_KEYS = ('1882 R1', '1843 D1', 'Ikeya-Seki', '1965 S1', 'Pereyra', '1963 R1', '1970 K1', 'Kreutz')


def is_positional(o):
    return bool(o.mansion or o.asterism or o.ra is not None or o.ra_range)


def obs_day(o):
    try:
        return round(o.jd_ut() - 0.0)
    except Exception:
        return str(o.date)


def strength(obs, failed_labels, n_ok, n_tot):
    """obs: list of Observation (first alternative per observation); failed_labels: labels that failed at best T."""
    failed = set(failed_labels)
    days = {obs_day(o) for o in obs if is_positional(o) and o.label not in failed}
    n_pos = len(days)
    ok_all = (int(n_ok) == int(n_tot)) and not failed
    tag = 'STRONG' if (n_pos >= 3 and ok_all) else 'WEAK'
    why = f"{n_pos} independent position(s) fit; {'no obs fails' if ok_all else 'some obs fail'}"
    return tag, n_pos, why


def is_kreutz(name):
    return any(k in name for k in KREUTZ_KEYS)


def classify(comet, lit):
    """lit: dict comet-key-substring -> literature reference (event-level). Returns (classification, ref)."""
    for key, ref in lit.items():
        if key == 'KREUTZ' and is_kreutz(comet):
            return 'KNOWN-CONFIRMED', ref
        if key != 'KREUTZ' and key in comet:
            return 'KNOWN-CONFIRMED', ref
    return 'NEW-CANDIDATE', ''
