import json, os
A = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "dados", "auditoria") + os.sep
d=json.load(open(A+"esummary_todos.json")); m=json.load(open(A+"log_buscas.json"))["uid_to_queries"]
for u in sorted(d, key=lambda u: d[u]["accession"]):
    x=d[u]
    if x.get("entrytype")!="GSE": continue
    print(x['accession'],'|',x['gdstype'][:40],'|',x['taxon'],'|n=',x['n_samples'],'|',x['gpl'],'|',x.get('pdat','')[:4],'|',",".join(q[:8] for q in m[u]),'|',x['title'][:120])
