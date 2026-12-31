"""Replace rows of the events present in match-300-499_partial_unclassified.csv inside match-300-499_unclassified.csv
(used after re-running single events with --only). Event order follows the run script."""
import csv
D = '/mnt/project-files/comets/matches/'
main = list(csv.DictReader(open(D + 'match-300-499_unclassified.csv', encoding='utf-8')))
part = list(csv.DictReader(open(D + 'match-300-499_partial_unclassified.csv', encoding='utf-8')))
ids = {r['event_id'] for r in part}
out = []; done = False
for r in main:
    if r['event_id'] in ids:
        if not done: out += part; done = True
        continue
    out.append(r)
with open(D + 'match-300-499_unclassified.csv', 'w', newline='', encoding='utf-8') as f:
    w = csv.DictWriter(f, list(main[0].keys())); w.writeheader(); w.writerows(out)
print('replaced', ids, len(main), '->', len(out))
