import os
import csv, sys, collections
g = sys.argv[1]; cols = sys.argv[2:]
rows = list(csv.DictReader(open(fos.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'dados', 'auditoria', 'series', f'{g}_amostras.tsv')), delimiter='\t'))
if not cols:
    cols = [c for c in rows[0] if c not in ('gsm',)]
c = collections.Counter(tuple(r.get(k, '') for k in cols) for r in rows)
print('##', g, 'n=', len(rows), 'by', cols)
for k, v in sorted(c.items(), key=lambda kv: str(kv[0])):
    print('  ', v, ' | '.join(k)[:300])
