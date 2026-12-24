import os
import json, sys
for g in sys.argv[1:]:
    d = json.load(open(fos.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'dados', 'auditoria', 'series', f'{g}_auditoria.json')))
    keys = []
    rows = []
    for x in d['samples']:
        r = {'gsm': x.get('Sample_geo_accession',''), 'title': x.get('Sample_title',''), 'src': x.get('Sample_source_name_ch1',''), 'org': x.get('Sample_organism_ch1',''), 'gpl': x.get('Sample_platform_id','')}
        for k, v in x.items():
            if k.startswith('Sample_characteristics'):
                for part in v.split(' || '):
                    kk, sep, vv = part.partition(': ')
                    if not sep: kk, vv = 'char', part
                    kk = kk.strip().lower()
                    if kk in r: r[kk] = r[kk] + ' / ' + vv
                    else: r[kk] = vv
                    if kk not in keys: keys.append(kk)
        rows.append(r)
    cols = ['gsm','title','src','org','gpl'] + keys
    with open(fos.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'dados', 'auditoria', 'series', f'{g}_amostras.tsv'),'w') as f:
        f.write('\t'.join(cols)+'\n')
        for r in rows:
            f.write('\t'.join(str(r.get(c,'')).replace('\t',' ') for c in cols)+'\n')
    print(g, len(rows), cols)
