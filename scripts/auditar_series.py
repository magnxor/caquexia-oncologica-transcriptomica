#!/usr/bin/env python3
"""Auditoria de metadados de series GEO: SOFT por GSM (FTP GEO), listagem de matrix/ e suppl/ (HTTP) e cabecalhos.
NAO le valores de expressao alem do minimo necessario; NUNCA baixa *_RAW.tar."""
import gzip, io, json, os, re, sys, time, urllib.request, html
OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "dados", "auditoria", "series")
os.makedirs(OUT, exist_ok=True)
UA = {"User-Agent": "caquexia-transcriptomica-curadoria/1.0"}
def fetch(url, timeout=120):
    for i in range(3):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=timeout) as r:
                return r.status, r.read()
        except urllib.error.HTTPError as e:
            return e.code, b""
        except Exception:
            time.sleep(2)
    return None, b""
def stub(gse):
    n = gse[3:]
    return "GSE" + (n[:-3] if len(n) > 3 else "") + "nnn"
def listing(url):
    st, b = fetch(url)
    if st != 200: return st, []
    t = b.decode("utf-8", "replace")
    files = sorted(set(html.unescape(x) for x in re.findall(r'href="([^"?/][^"]*)"', t) if not x.startswith("/") and not x.startswith("http")))
    return st, files
def head_size(url):
    try:
        req = urllib.request.Request(url, headers=UA, method="HEAD")
        with urllib.request.urlopen(req, timeout=60) as r:
            return r.status, int(r.headers.get("Content-Length") or -1)
    except urllib.error.HTTPError as e:
        return e.code, -1
    except Exception:
        return None, -1
def parse_soft(text):
    series = {}; samples = []; cur = None
    for line in text.splitlines():
        if line.startswith("^SERIES"): series = {"id": line.partition("=")[2].strip()}; cur = series; continue
        if line.startswith("^SAMPLE"): cur = {"id": line.partition("=")[2].strip()}; samples.append(cur); continue
        if line.startswith("^PLATFORM"): cur = None; continue
        if cur is None or not line.startswith("!"): continue
        k, _, v = line[1:].partition(" = ")
        if k in cur:
            cur[k] = cur[k] + " || " + v if isinstance(cur[k], str) else cur[k]
        else:
            cur[k] = v
    return series, samples
def audit(gse):
    base = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{stub(gse)}/{gse}/"
    res = {"gse": gse, "base": base}
    st, b = fetch(base + f"soft/{gse}_family.soft.gz")
    res["soft_status"] = st
    if st == 200:
        txt = gzip.decompress(b).decode("utf-8", "replace")
        s, samples = parse_soft(txt)
        res["series"] = {k: v for k, v in s.items() if k in ("Series_title","Series_summary","Series_overall_design","Series_type","Series_platform_id","Series_pubmed_id","Series_relation","Series_submission_date","Series_last_update_date","Series_supplementary_file","Series_sample_id")}
        res["samples"] = [{k: v for k, v in x.items() if k.startswith("Sample_") and k not in ("Sample_data_row_count",) and not k.startswith("Sample_extract_protocol") and not k.startswith("Sample_data_processing") and not k.startswith("Sample_hyb") and not k.startswith("Sample_scan") and not k.startswith("Sample_label")} for x in samples]
        # data processing and supplementary per sample (short)
        res["sample_supp"] = {x.get("Sample_geo_accession",""): x.get("Sample_supplementary_file", "") for x in samples}
        res["data_processing"] = sorted(set(x.get("Sample_data_processing", "")[:600] for x in samples))
    for sub in ("matrix", "suppl"):
        st, files = listing(base + sub + "/")
        items = []
        for f in files:
            u = base + sub + "/" + f
            hs, size = head_size(u)
            items.append({"file": f, "url": u, "head_status": hs, "bytes": size, "raw_tar_proibido": f.endswith("_RAW.tar")})
        res[sub] = {"status": st, "files": items}
    json.dump(res, open(f"{OUT}/{gse}_auditoria.json", "w"), ensure_ascii=False, indent=1)
    return res
def brief(res):
    s = res.get("series", {})
    print("="*100)
    print(res["gse"], "|", s.get("Series_title"), "|", s.get("Series_type"), "|", s.get("Series_platform_id"), "| PMID", s.get("Series_pubmed_id"), "|", s.get("Series_submission_date"), "| rel:", s.get("Series_relation", ""))
    print("DESIGN:", (s.get("Series_overall_design") or "")[:700])
    print("SUMMARY:", (s.get("Series_summary") or "")[:700])
    smp = res.get("samples", [])
    print("n_samples_soft:", len(smp), "| organismos:", sorted(set(x.get("Sample_organism_ch1","") for x in smp)))
    for x in smp[:int(os.environ.get("NSHOW", "200"))]:
        ch = " ; ".join(v for k, v in x.items() if k.startswith("Sample_characteristics"))
        print("  ", x.get("Sample_geo_accession",""), "|", x.get("Sample_title","")[:70], "|", x.get("Sample_source_name_ch1","")[:50], "|", x.get("Sample_library_strategy",""), "|", x.get("Sample_platform_id",""), "|", ch[:400])
    for sub in ("matrix","suppl"):
        print(sub.upper(), res[sub]["status"], [(f["file"], f["bytes"], "PROIBIDO" if f["raw_tar_proibido"] else "") for f in res[sub]["files"]])
    print("PROC:", " || ".join(res.get("data_processing", []))[:800])
if __name__ == "__main__":
    for g in sys.argv[1:]:
        try:
            brief(audit(g))
        except Exception as e:
            print("ERRO", g, repr(e))
        time.sleep(0.3)
