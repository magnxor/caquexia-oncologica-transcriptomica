#!/usr/bin/env python3
"""Validacao estrutural das matrizes do piloto: abertura, dimensoes, correspondencia de colunas com amostras auditadas,
IDs duplicados, valores nao numericos/ausentes. NAO calcula DEG, medias por grupo nem direcao de expressao."""
import csv, gzip, json, math, hashlib, collections, os
RAW = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "dados", "raw")
AUD = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "dados", "auditoria", "series")
out = {"descricao": "Validacao estrutural (sem analise de desfecho)", "matrizes": {}}

def audit_samples(g):
    return list(csv.DictReader(open(f"{AUD}/{g}_amostras.tsv"), delimiter="\t"))

def check_numeric(vals):
    nn = 0; nonnum = 0; vmin = math.inf; vmax = -math.inf; nonint = 0
    for v in vals:
        v = v.strip().strip('"')
        if v == "" or v.upper() in ("NA", "NAN", "NULL"):
            nn += 1; continue
        try:
            x = float(v)
        except ValueError:
            nonnum += 1; continue
        if not x.is_integer(): nonint += 1
        vmin = min(vmin, x); vmax = max(vmax, x)
    return {"ausentes": nn, "nao_numericos": nonnum, "valores_nao_inteiros": nonint, "min": vmin, "max": vmax}

# GSE133979
aud = audit_samples("GSE133979")
for tec, fn in [("musculo", "GSE133979_Rectus_Abdominis_Muscle_variance_stabilized_counts.txt.gz"),
                ("gordura", "GSE133979_Subcutaneous_adipose_variance_stabilized_counts.txt.gz")]:
    p = f"{RAW}/GSE133979/{fn}"
    with gzip.open(p, "rt") as f:
        rows = [l.rstrip("\n").split("\t") for l in f]
    hdr = rows[0]; body = rows[1:]
    cols = [c.strip('"') for c in hdr[1:]]
    genes = [r[0].strip('"') for r in body]
    suffix = "_Muscle" if tec == "musculo" else "_Adipose"
    aud_t = [s for s in aud if s["title"].endswith(suffix)]
    titles = {s["title"] for s in aud_t}
    vals = [v for r in body for v in r[1:]]
    larg = collections.Counter(len(r) for r in body)
    grp = collections.Counter(("PDAC" if s["title"][0] in "SM" else "controle_nao_cancer") for s in aud_t)
    out["matrizes"][f"GSE133979_{tec}"] = {
        "arquivo": p, "n_genes": len(genes), "n_colunas_amostra": len(cols), "larguras_de_linha": dict(larg),
        "genes_duplicados": len(genes) - len(set(genes)),
        "colunas_que_casam_titulo_soft": len(set(cols) & titles), "amostras_soft_tecido": len(aud_t),
        "colunas_sem_amostra": sorted(set(cols) - titles), "amostras_sem_coluna": sorted(titles - set(cols)),
        "grupos_soft": dict(grp), "checagem_valores": check_numeric(vals),
    }

# GSE131835 series matrix
p = f"{RAW}/GSE131835/GSE131835_series_matrix.txt.gz"
meta = collections.defaultdict(list); table = []; in_tab = False
with gzip.open(p, "rt") as f:
    for line in f:
        line = line.rstrip("\n")
        if line.startswith("!series_matrix_table_begin"): in_tab = True; continue
        if line.startswith("!series_matrix_table_end"): in_tab = False; continue
        if in_tab: table.append(line.split("\t"))
        elif line.startswith("!"):
            k, _, v = line.partition("\t"); meta[k].append([x.strip('"') for x in v.split("\t")])
hdr = [c.strip('"') for c in table[0]]; body = table[1:]
gsms = hdr[1:]
probes = [r[0].strip('"') for r in body]
aud = audit_samples("GSE131835")
aud_gsm = {s["gsm"] for s in aud}
vals = [v for r in body for v in r[1:]]
proc = meta.get("!Sample_data_processing", [])
out["matrizes"]["GSE131835"] = {
    "arquivo": p, "n_sondas": len(probes), "n_colunas_amostra": len(gsms),
    "larguras_de_linha": dict(collections.Counter(len(r) for r in body)),
    "sondas_duplicadas": len(probes) - len(set(probes)),
    "colunas_que_casam_gsm_soft": len(set(gsms) & aud_gsm), "amostras_soft": len(aud_gsm),
    "colunas_sem_amostra": sorted(set(gsms) - aud_gsm), "amostras_sem_coluna": sorted(aud_gsm - set(gsms)),
    "data_processing": sorted(set(x for row in proc for x in row))[:6],
    "series_matrix_sample_characteristics_keys": sorted(set(c.split(":")[0].strip() for row in meta.get("!Sample_characteristics_ch1", []) for c in row)),
    "checagem_valores": check_numeric(vals),
}
# manifesto hashes
man = json.load(open(f"{RAW}/manifesto_piloto.json"))
out["manifesto"] = [{"dataset": a["dataset"], "arquivo": a["arquivo_local"], "bytes": a.get("bytes_local"), "sha256": a.get("sha256"),
                     "tamanho_confere_head": a.get("tamanho_confere_head"), "gzip_integro": a.get("gzip_integro")} for a in man["arquivos"]]
def sha(p):
    h = hashlib.sha256(); h.update(open(p, "rb").read()); return h.hexdigest()
for m in out["manifesto"]:
    m["sha256_recalculado_confere"] = sha(m["arquivo"]) == m["sha256"]
json.dump(out, open(f"{RAW}/validacao_piloto.json", "w"), indent=2, ensure_ascii=False)
print(json.dumps(out, indent=1, ensure_ascii=False))
