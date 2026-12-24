import os
import json, time, urllib.request, urllib.parse
BASE="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
QS = {
 'extra_cachexia_muscle_adipose': '("cancer cachexia" OR "cancer-associated cachexia" OR cachectic) AND (muscle OR adipose) AND gse[ETYP]',
 'extra_muscle_sites': 'cachexia AND (vastus lateralis OR quadriceps OR "rectus abdominis") AND gse[ETYP]',
 'extra_adipose_cancer_wl': '(cachexia OR "weight loss" OR "weight losing" OR "weight-losing") AND adipose AND (cancer OR carcinoma OR adenocarcinoma) AND "Homo sapiens"[Organism] AND gse[ETYP]',
 'extra_singlecell_human_cachexia': '(single-cell OR "single cell" OR "single nucleus" OR "single-nucleus") AND cachexia AND "Homo sapiens"[Organism] AND gse[ETYP]',
 'extra_lung_cancer_cachexia_muscle': '("lung cancer" OR NSCLC) AND cachexia AND muscle AND gse[ETYP]',
}
def get(u):
    with urllib.request.urlopen(urllib.request.Request(u, headers={"User-Agent":"caquexia-transcriptomica-curadoria/1.0"}), timeout=60) as r: return json.loads(r.read())
known = set(json.load(open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'dados', 'auditoria', 'esummary_todos.json'))).keys())
log = {}
for n,q in QS.items():
    d = get(BASE+"esearch.fcgi?"+urllib.parse.urlencode({"db":"gds","retmode":"json","retmax":500,"term":q}))["esearchresult"]
    ids = d["idlist"]; log[n]={"query":q,"count":d["count"],"ids":ids}
    new = [i for i in ids if i not in known]
    print("Q", n, "count", d["count"], "novos", len(new))
    if ids:
        time.sleep(0.4)
        s = get(BASE+"esummary.fcgi?"+urllib.parse.urlencode({"db":"gds","retmode":"json","id":",".join(ids)}))["result"]
        for u in s["uids"]:
            x=s[u]
            if x.get("entrytype")!="GSE": continue
            flag = "NOVO" if u in new else "    "
            print("  ", flag, x["accession"],"|",x["taxon"][:28],"|n=",x["n_samples"],"|",x["gdstype"][:35],"|",x["title"][:110])
    time.sleep(0.4)
json.dump(log, open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'dados', 'auditoria', 'log_buscas_extra.json'),'w'), indent=1)
