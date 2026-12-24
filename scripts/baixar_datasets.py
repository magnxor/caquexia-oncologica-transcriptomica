#!/usr/bin/env python3
"""
baixar_datasets.py - Download limpo e reproduzivel de matrizes PROCESSADAS e metadados leves
para o piloto de caquexia associada ao cancer.

Uso:
  python3 baixar_datasets.py                                   # baixa os datasets recomendados (default)
  python3 baixar_datasets.py --datasets GSE133979 GSE131835 --outdir dados/raw
  python3 baixar_datasets.py --dry-run                         # so HEAD + checagens, sem baixar

Travas embutidas:
  * Recusa qualquer URL/arquivo cujo nome termine em '_RAW.tar' (case-insensitive).
  * Aborta se o espaco livre em disco ficar < 4,0 GB antes de cada download.
  * HEAD antes de baixar; recusa arquivo acima de --max-file-mb (default 200 MB).
  * Registra SHA-256, bytes, URL e timestamp (America/Fortaleza) em <outdir>/manifesto_piloto.json.
  * Arquivo ja presente com mesmo tamanho do HEAD e' reaproveitado (registra 'reutilizado').
"""
import argparse, datetime, gzip, hashlib, json, os, shutil, sys, urllib.request, urllib.error
from zoneinfo import ZoneInfo

GEO = "https://ftp.ncbi.nlm.nih.gov/geo/series/"
MIN_FREE_BYTES = int(4.0 * 1024**3)
TZ = ZoneInfo("America/Fortaleza")
UA = {"User-Agent": "caquexia-transcriptomica/1.0"}

# Registro curado: somente arquivos processados/metadados leves verificados ao vivo no FTP do GEO.
CATALOGO_DOWNLOAD = {
    "GSE133979": [
        {"url": GEO + "GSE133nnn/GSE133979/suppl/GSE133979_Rectus_Abdominis_Muscle_variance_stabilized_counts.txt.gz", "tipo": "matriz_processada_musculo"},
        {"url": GEO + "GSE133nnn/GSE133979/suppl/GSE133979_Subcutaneous_adipose_variance_stabilized_counts.txt.gz", "tipo": "matriz_processada_gordura"},
        {"url": GEO + "GSE133nnn/GSE133979/matrix/GSE133979_series_matrix.txt.gz", "tipo": "metadados_series_matrix"},
        {"url": GEO + "GSE133nnn/GSE133979/soft/GSE133979_family.soft.gz", "tipo": "metadados_soft"},
    ],
    "GSE131835": [
        {"url": GEO + "GSE131nnn/GSE131835/matrix/GSE131835_series_matrix.txt.gz", "tipo": "matriz_processada_microarray_normalizada"},
        {"url": GEO + "GSE131nnn/GSE131835/soft/GSE131835_family.soft.gz", "tipo": "metadados_soft"},
    ],
    "GSE130563": [
        {"url": GEO + "GSE130nnn/GSE130563/matrix/GSE130563_series_matrix.txt.gz", "tipo": "matriz_processada_microarray_normalizada"},
        {"url": GEO + "GSE130nnn/GSE130563/soft/GSE130563_family.soft.gz", "tipo": "metadados_soft"},
    ],
    "GSE133523": [
        {"url": GEO + "GSE133nnn/GSE133523/suppl/GSE133523_TalbertHumanVoom.xlsx", "tipo": "matriz_processada_voom"},
        {"url": GEO + "GSE133nnn/GSE133523/matrix/GSE133523_series_matrix.txt.gz", "tipo": "metadados_series_matrix"},
        {"url": GEO + "GSE133nnn/GSE133523/soft/GSE133523_family.soft.gz", "tipo": "metadados_soft"},
    ],
}
DEFAULT_DATASETS = ["GSE133979", "GSE131835"]


class BloqueioRAW(Exception):
    pass


def checar_raw_tar(nome_ou_url):
    base = os.path.basename(nome_ou_url.split("?")[0]).lower()
    if base.endswith("_raw.tar") or base.endswith("_raw.tar.gz") or "_raw.tar" in base:
        raise BloqueioRAW(f"BLOQUEADO: download de arquivo *_RAW.tar e proibido: {nome_ou_url}")


def espaco_livre(path=None):
    if path is None:
        path = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    return shutil.disk_usage(path).free


def checar_disco():
    livre = espaco_livre()
    if livre < MIN_FREE_BYTES:
        raise RuntimeError(f"ABORTADO: espaco livre em disco = {livre/1024**3:.2f} GB < 4,0 GB")
    return livre


def head(url):
    checar_raw_tar(url)
    req = urllib.request.Request(url, headers=UA, method="HEAD")
    with urllib.request.urlopen(req, timeout=120) as r:
        return r.status, int(r.headers.get("Content-Length") or -1)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def agora():
    return datetime.datetime.now(TZ).isoformat(timespec="seconds")


def baixar(url, destino):
    checar_raw_tar(url)
    checar_raw_tar(destino)
    tmp = destino + ".part"
    req = urllib.request.Request(url, headers=UA)
    with urllib.request.urlopen(req, timeout=600) as r, open(tmp, "wb") as f:
        shutil.copyfileobj(r, f, 1 << 20)
    os.replace(tmp, destino)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--datasets", nargs="+", default=DEFAULT_DATASETS, help="Acessos GEO (default: %(default)s)")
    ap.add_argument("--outdir", default=os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "dados", "raw"))
    ap.add_argument("--max-file-mb", type=float, default=200.0)
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--url", action="append", default=[], help="URL avulsa (tambem sujeita as travas)")
    a = ap.parse_args()

    os.makedirs(a.outdir, exist_ok=True)
    tarefas = []
    for ds in a.datasets:
        ds = ds.upper()
        if ds not in CATALOGO_DOWNLOAD:
            sys.exit(f"Dataset nao registrado no script: {ds}. Registrados: {sorted(CATALOGO_DOWNLOAD)}")
        for item in CATALOGO_DOWNLOAD[ds]:
            tarefas.append((ds, item["url"], item["tipo"]))
    for u in a.url:
        tarefas.append(("AVULSO", u, "avulso"))

    # Trava 1: bloqueio rigido *_RAW.tar (antes de qualquer acesso)
    for _, u, _ in tarefas:
        checar_raw_tar(u)

    manifesto_path = os.path.join(a.outdir, "manifesto_piloto.json")
    manifesto = {"projeto": "Caquexia oncologica - piloto exploratorio de transcriptomica", "gerado_por": "baixar_datasets.py",
                 "datasets_solicitados": a.datasets, "teto_espaco_livre_gb": 4.0, "arquivos": []}
    livre0 = espaco_livre()
    manifesto["espaco_livre_inicio_bytes"] = livre0
    print(f"Espaco livre em disco no inicio: {livre0/1024**3:.2f} GB")

    for ds, url, tipo in tarefas:
        livre = checar_disco()  # Trava 2
        st, tam = head(url)     # Trava 3
        if st != 200:
            sys.exit(f"HEAD {url} -> HTTP {st}; abortando")
        if tam > a.max_file_mb * 1024**2:
            sys.exit(f"ABORTADO: {url} tem {tam/1024**2:.1f} MB > teto {a.max_file_mb} MB")
        nome = os.path.basename(url)
        destino = os.path.join(a.outdir, ds, nome)
        os.makedirs(os.path.dirname(destino), exist_ok=True)
        checar_raw_tar(destino)
        status = "dry-run"
        if not a.dry_run:
            if os.path.exists(destino) and os.path.getsize(destino) == tam:
                status = "reutilizado"
            else:
                baixar(url, destino)
                status = "baixado"
        reg = {"dataset": ds, "tipo": tipo, "url": url, "arquivo_local": os.path.relpath(destino, os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "head_status": st,
               "head_bytes": tam, "status": status, "timestamp": agora(),
               "espaco_livre_antes_bytes": livre}
        if not a.dry_run:
            reg["bytes_local"] = os.path.getsize(destino)
            reg["tamanho_confere_head"] = reg["bytes_local"] == tam
            reg["sha256"] = sha256(destino)
            if destino.endswith(".gz"):
                with gzip.open(destino, "rb") as g:
                    while g.read(1 << 20):
                        pass
                reg["gzip_integro"] = True
        manifesto["arquivos"].append(reg)
        print(f"[{status}] {ds} {nome} {tam} bytes " + (reg.get("sha256", "")[:16]))

    manifesto["espaco_livre_fim_bytes"] = espaco_livre()
    manifesto["timestamp_fim"] = agora()
    if not a.dry_run:
        with open(manifesto_path, "w") as f:
            json.dump(manifesto, f, indent=2, ensure_ascii=False)
        print("Manifesto:", manifesto_path)
    print(f"Espaco livre em disco no fim: {manifesto['espaco_livre_fim_bytes']/1024**3:.2f} GB")


if __name__ == "__main__":
    try:
        main()
    except BloqueioRAW as e:
        print(str(e), file=sys.stderr)
        sys.exit(3)
