#!/usr/bin/env python3
"""Busca reproduzivel de series GEO (db=gds) via NCBI E-utilities para curadoria de caquexia associada ao cancer.
Somente leitura de metadados. Nao baixa *_RAW.tar."""
import json, time, urllib.request, urllib.parse, sys, os
BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "dados", "auditoria")
QUERIES = {
  "cachexia_human": 'cachexia[All Fields] AND Homo sapiens[Organism] AND gse[ETYP]',
  "cachectic_human": 'cachectic[All Fields] AND Homo sapiens[Organism] AND gse[ETYP]',
  "cancer_weightloss_muscle": '(cancer[All Fields] OR carcinoma[All Fields] OR adenocarcinoma[All Fields]) AND (weight loss[All Fields] OR weight-losing[All Fields]) AND (skeletal muscle[All Fields] OR rectus abdominis[All Fields] OR vastus lateralis[All Fields] OR quadriceps[All Fields]) AND Homo sapiens[Organism] AND gse[ETYP]',
  "cancer_weightloss_adipose": '(cancer[All Fields] OR carcinoma[All Fields] OR adenocarcinoma[All Fields]) AND (weight loss[All Fields] OR weight-losing[All Fields] OR cachexia[All Fields]) AND (adipose[All Fields] OR subcutaneous fat[All Fields] OR omentum[All Fields] OR omental[All Fields]) AND Homo sapiens[Organism] AND gse[ETYP]',
  "muscle_wasting_cancer_human": '(muscle wasting[All Fields] OR muscle atrophy[All Fields]) AND cancer[All Fields] AND Homo sapiens[Organism] AND gse[ETYP]',
  "adipose_cachexia_all": 'adipose[All Fields] AND cachexia[All Fields] AND gse[ETYP]',
  "singlecell_cachexia": '(single cell[All Fields] OR single-cell[All Fields] OR single nucleus[All Fields] OR snRNA-seq[All Fields] OR scRNA-seq[All Fields]) AND (cachexia[All Fields] OR cachectic[All Fields] OR muscle wasting[All Fields]) AND gse[ETYP]',
}
def get(url):
    for i in range(4):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "caquexia-transcriptomica-curadoria/1.0"}), timeout=60) as r:
                return r.read()
        except Exception as e:
            time.sleep(2 + 2*i)
    raise RuntimeError(url)
def main():
    os.makedirs(OUT, exist_ok=True)
    allids = {}
    log = {}
    for name, q in QUERIES.items():
        u = BASE + "esearch.fcgi?" + urllib.parse.urlencode({"db": "gds", "retmode": "json", "retmax": 1000, "term": q})
        d = json.loads(get(u))["esearchresult"]
        json.dump({"query": q, "result": d}, open(f"{OUT}/esearch_{name}.json", "w"), indent=1)
        log[name] = {"query": q, "count": d["count"], "ids": d["idlist"]}
        for i in d["idlist"]:
            allids.setdefault(i, []).append(name)
        time.sleep(0.5)
    ids = sorted(allids)
    summ = {}
    for k in range(0, len(ids), 100):
        chunk = ids[k:k+100]
        d = json.loads(get(BASE + "esummary.fcgi?" + urllib.parse.urlencode({"db": "gds", "retmode": "json", "id": ",".join(chunk)})))["result"]
        for u in d["uids"]:
            summ[u] = d[u]
        time.sleep(0.5)
    json.dump(summ, open(f"{OUT}/esummary_todos.json", "w"), indent=1)
    json.dump({"queries": log, "uid_to_queries": allids}, open(f"{OUT}/log_buscas.json", "w"), indent=1)
    print("query\tcount")
    for n, v in log.items():
        print(n, v["count"], sep="\t")
    print("total_uids_unicos", len(summ))
if __name__ == "__main__":
    main()
