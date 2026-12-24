import os
import json, sys, collections
for g in sys.argv[1:]:
    d = json.load(open(fos.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'dados', 'auditoria', 'series', f'{g}_auditoria.json')))
    print('#'*20, g, 'n=', len(d['samples']), 'type=', d['series'].get('Series_type'), 'platform=', d['series'].get('Series_platform_id'))
    keys = collections.Counter(k for x in d['samples'] for k in x if k.startswith('Sample_characteristics'))
    # group by characteristics
    c = collections.defaultdict(list)
    for x in d['samples']:
        ch = ' ; '.join(v for k, v in sorted(x.items()) if k.startswith('Sample_characteristics'))
        c[(x.get('Sample_organism_ch1',''), x.get('Sample_source_name_ch1',''), ch, x.get('Sample_library_strategy',''))].append(x['Sample_title'])
    for k, v in c.items():
        print(f"  [{len(v)}] org={k[0]} | src={k[1]} | lib={k[3]} | {k[2][:int(__import__('os').environ.get('CH','350'))]}")
        if __import__('os').environ.get('T'): print('      titles:', v)
    print('  desc:', sorted(set(x.get('Sample_description','')[:150] for x in d['samples']))[:6])
    print('  PROC:', ' || '.join(d.get('data_processing', []))[:int(__import__('os').environ.get('P','500'))])
    for sub in ('matrix','suppl'):
        print(' ', sub, [(f['file'], f['bytes']) for f in d[sub]['files']])
