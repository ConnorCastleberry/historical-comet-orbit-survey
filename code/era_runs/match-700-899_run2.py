"""Resume wrapper (2026-12-15, after usage-limit cut-off) for match-700-899_run.py.
Patches EVENTS for records2 changes, then runs the full era and writes ../match-700-899.csv.
 - persian-ottoman-other ids were renumbered: -019 -> -009 (852), -020 -> -010 (858)
 - syriac-004 (765 May, Aries; Michael misdate of Halley 760) added to E760 (record ids only)
 - persian-ottoman-other-011 (Coptic, 838 E->W) and syriac-005 (Nov 838 dawn) added to E838 (record ids only)
 - byzantine-009 (812, Zonaras; likely halo/paraselene) added post-hoc by match-700-899_post.py as unscanned UNMATCHED
Detail file: /tmp/match-700-899_detail.txt (copied to code/match-700-899_detail.txt after run).
"""
import sys, os, importlib.util
HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('m700', os.path.join(HERE, 'match-700-899_run.py'))
m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
for ev in m.EVENTS:
    ev['recs'] = ev['recs'].replace('persian-ottoman-other-019', 'persian-ottoman-other-009').replace('persian-ottoman-other-020', 'persian-ottoman-other-010')
    if ev['id'] == 'E760':
        ev['recs'] += ';syriac-004'
    if ev['id'] == 'E838':
        ev['recs'] += ';persian-ottoman-other-011;syriac-005'
        ev['cult'] += ';Coptic;Syriac'
if __name__ == '__main__':
    open('/tmp/match-700-899_detail.txt', 'w').close()
    m.main()
