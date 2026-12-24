"""Modulo 0 - Padronizacao de metadados, reconstrucao de doadores e mapeamento ENSG->HGNC."""

from __future__ import annotations

import gzip
import re
from pathlib import Path
from typing import Dict, Tuple

import numpy as np
import pandas as pd

from piloto_utils import (
    AUDIT_DIR,
    ROOT,
    HARM_ENSEMBL_PATH,
    RAW_DIR,
    RES_DIR,
    save_json,
)


def parse_gse133979_soft(soft_path: Path) -> pd.DataFrame:
    """Extrai metadados de amostras de GSE133979_family.soft.gz."""
    records = []
    cur: Dict[str, str] = {}
    with gzip.open(soft_path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.rstrip("\r\n")
            if line.startswith("^SAMPLE = "):
                if cur:
                    records.append(cur)
                cur = {"gsm": line.split("=", 1)[1].strip()}
            elif line.startswith("!Sample_title = "):
                cur["title"] = line.split("=", 1)[1].strip()
            elif line.startswith("!Sample_source_name_ch1 = "):
                cur["source_name"] = line.split("=", 1)[1].strip()
            elif line.startswith("!Sample_characteristics_ch1 = "):
                kv = line.split("=", 1)[1].strip()
                if ":" in kv:
                    k, v = kv.split(":", 1)
                    cur[k.strip().lower()] = v.strip()
        if cur:
            records.append(cur)

    df = pd.DataFrame(records)
    # Normalizacao conforme regras de metadados pre-definidas
    df["donor_id"] = df["title"].str.split("_").str[0]
    df["tecido"] = df["tissue"].apply(
        lambda x: "MUSCULO" if "muscle" in str(x).lower() else "SAT"
    )
    df["grupo"] = df["diagnosis"].apply(
        lambda x: "PDAC"
        if str(x).strip().lower() == "pancreatic ductal adenocarcinoma"
        else ("CONTROLE" if str(x).strip().lower() == "none" else str(x).strip())
    )
    df["sexo"] = df["sex"].str.strip().str.upper().map(
        {"MALE": "M", "M": "M", "FEMALE": "F", "F": "F"}
    ).fillna(df["sex"])
    df["idade"] = "NAO_DISPONIVEL_NO_GEO"
    return df[["gsm", "title", "donor_id", "tecido", "grupo", "sexo", "diagnosis", "idade"]]


def load_gse133979() -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, Dict[str, object]]:
    """Carrega matrizes de musculo e SAT de GSE133979 com correcao C017 -> C017_Adipose."""
    mus_path = RAW_DIR / "GSE133979" / "GSE133979_Rectus_Abdominis_Muscle_variance_stabilized_counts.txt.gz"
    sat_path = RAW_DIR / "GSE133979" / "GSE133979_Subcutaneous_adipose_variance_stabilized_counts.txt.gz"
    soft_path = RAW_DIR / "GSE133979" / "GSE133979_family.soft.gz"

    mus = pd.read_csv(mus_path, sep="\t", index_col=0)
    sat = pd.read_csv(sat_path, sep="\t", index_col=0)
    mus.index.name = "gene"
    sat.index.name = "gene"

    # Correcao obrigatoria: C017 -> C017_Adipose na matriz SAT
    c017_renamed = False
    if "C017" in sat.columns and "C017_Adipose" not in sat.columns:
        sat = sat.rename(columns={"C017": "C017_Adipose"})
        c017_renamed = True

    meta = parse_gse133979_soft(soft_path)

    # Validar correspondencia exata de colunas com titulos SOFT
    meta_mus = meta[meta["tecido"] == "MUSCULO"].set_index("title").reindex(mus.columns).rename_axis("title").reset_index()
    meta_sat = meta[meta["tecido"] == "SAT"].set_index("title").reindex(sat.columns).rename_axis("title").reset_index()

    mus_donors = set(meta_mus["donor_id"])
    sat_donors = set(meta_sat["donor_id"])
    paired_donors = sorted(mus_donors & sat_donors)
    only_mus = sorted(mus_donors - sat_donors)
    only_sat = sorted(sat_donors - mus_donors)

    assert len(paired_donors) == 33, f"Esperado 33 doadores pareados, obtido {len(paired_donors)}"
    assert only_mus == ["C001"], f"Esperado C001 so musculo, obtido {only_mus}"
    assert only_sat == ["S021"], f"Esperado S021 so SAT, obtido {only_sat}"

    meta_all = pd.concat([meta_mus, meta_sat], ignore_index=True)
    meta_all.to_csv(RES_DIR / "qc" / "gse133979_metadados.tsv", sep="\t", index=False)

    info = {
        "c017_renamed_to_c017_adipose": c017_renamed,
        "mus_shape": list(mus.shape),
        "sat_shape": list(sat.shape),
        "n_paired_donors": len(paired_donors),
        "only_muscle_donors": only_mus,
        "only_sat_donors": only_sat,
        "mus_groups": meta_mus["grupo"].value_counts().to_dict(),
        "sat_groups": meta_sat["grupo"].value_counts().to_dict(),
        "mus_sex_by_group": meta_mus.groupby(["grupo", "sexo"]).size().unstack(fill_value=0).to_dict(),
        "sat_sex_by_group": meta_sat.groupby(["grupo", "sexo"]).size().unstack(fill_value=0).to_dict(),
        "age_available": False,
    }
    return mus, sat, meta_all, info


def parse_gse131835_series_matrix(sm_path: Path) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Le metadados (!Sample_) e matriz de expressao de GSE131835_series_matrix.txt.gz."""
    sample_fields: Dict[str, list] = {}
    char_rows = []
    table_lines = []
    in_table = False

    with gzip.open(sm_path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.rstrip("\r\n")
            if line == "!series_matrix_table_begin":
                in_table = True
                continue
            if line == "!series_matrix_table_end":
                in_table = False
                continue
            if in_table:
                table_lines.append(line)
                continue
            if line.startswith("!Sample_geo_accession"):
                sample_fields["gsm"] = [x.strip('"') for x in line.split("\t")[1:]]
            elif line.startswith("!Sample_title"):
                sample_fields["title"] = [x.strip('"') for x in line.split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                char_rows.append([x.strip('"') for x in line.split("\t")[1:]])

    n = len(sample_fields["gsm"])
    records = [{"gsm": sample_fields["gsm"][i], "title": sample_fields["title"][i]} for i in range(n)]
    for row in char_rows:
        for i, val in enumerate(row):
            if ":" in val:
                k, v = val.split(":", 1)
                records[i][k.strip().lower()] = v.strip()

    meta_sm = pd.DataFrame(records)

    # Tabela de expressao
    header = [x.strip('"') for x in table_lines[0].split("\t")]
    ids = []
    mat_rows = []
    for tl in table_lines[1:]:
        parts = tl.split("\t")
        ids.append(parts[0].strip('"'))
        mat_rows.append([float(x) for x in parts[1:]])
    expr = pd.DataFrame(mat_rows, index=ids, columns=header[1:])
    expr.index.name = "probe_id"
    return meta_sm, expr


def load_gse131835() -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, Dict[str, object]]:
    """Carrega GSE131835, reconstroi donor_id, valida as regras de metadados e mapeia ENSG -> HGNC."""
    sm_path = RAW_DIR / "GSE131835" / "GSE131835_series_matrix.txt.gz"
    audit_path = AUDIT_DIR / "GSE131835_amostras.tsv"

    meta_sm, expr_raw = parse_gse131835_series_matrix(sm_path)
    meta_audit = pd.read_csv(audit_path, sep="\t")

    # Conferir que GSMs batem exatamente entre series_matrix e amostras.tsv
    assert list(meta_sm["gsm"]) == list(meta_audit["gsm"]), "GSMs divergem entre series_matrix e amostras.tsv"
    assert list(expr_raw.columns) == list(meta_sm["gsm"]), "Colunas da matriz divergem dos GSMs"

    df = meta_sm.copy()
    # Normalizacao CONTROl -> CONTROL
    raw_groups = df["group"].value_counts().to_dict()
    df["group"] = df["group"].str.strip().str.upper()
    df["deposito"] = df["tissue"].str.strip().map({"Visceral": "VAT", "SubCut": "SAT"})
    df["sex"] = df["sex"].str.strip().str.upper().map({"MALE": "M", "FEMALE": "F"})

    num_cols = [
        "age",
        "height(cm)",
        "weight(kg)",
        "weight loss %",
        "sk muscle area (cm2)",
        "visceral adipose area (cm2)",
        "subcutaneous adipose area (cm2)",
        "skeletal muscle density (hu)",
    ]
    for col in num_cols:
        df[col] = pd.to_numeric(df[col], errors="coerce")

    df["imc"] = df["weight(kg)"] / ((df["height(cm)"] / 100.0) ** 2)

    # Chave clinica de 8 campos para donor_id (chave clinica pre-definida)
    def fmt_num(v: float) -> str:
        if pd.isna(v):
            return "NA"
        return f"{v:.4f}"

    key_series = (
        df["sex"].astype(str)
        + "|"
        + df["age"].apply(fmt_num)
        + "|"
        + df["height(cm)"].apply(fmt_num)
        + "|"
        + df["tumour"].astype(str).str.strip()
        + "|"
        + df["sk muscle area (cm2)"].apply(fmt_num)
        + "|"
        + df["visceral adipose area (cm2)"].apply(fmt_num)
        + "|"
        + df["subcutaneous adipose area (cm2)"].apply(fmt_num)
        + "|"
        + df["skeletal muscle density (hu)"].apply(fmt_num)
    )
    df["clinical_key"] = key_series

    # Atribuir donor_id deterministico ordenado por grupo e chave
    unique_keys = (
        df[["group", "clinical_key"]]
        .drop_duplicates()
        .sort_values(["group", "clinical_key"])
        .reset_index(drop=True)
    )
    key_to_id = {}
    grp_counters = {"CWL": 0, "CWS": 0, "CONTROL": 0}
    for _, row in unique_keys.iterrows():
        g = row["group"]
        grp_counters[g] = grp_counters.get(g, 0) + 1
        key_to_id[row["clinical_key"]] = f"D_{g}_{grp_counters[g]:02d}"
    df["donor_id"] = df["clinical_key"].map(key_to_id)

    # Validar estrutura de pareamento VAT + SAT (regras de metadados pre-definidas)
    counts = df.groupby(["donor_id", "deposito"]).size().unstack(fill_value=0)
    ambiguous_donors = []
    for did, row in counts.iterrows():
        v, s = int(row.get("VAT", 0)), int(row.get("SAT", 0))
        if v == 1 and s == 1:
            continue
        elif v == 2 and s == 2:
            ambiguous_donors.append(did)
        else:
            raise ValueError(f"Donor {did} com pareamento invalido: VAT={v}, SAT={s}")

    assert len(ambiguous_donors) == 1, f"Esperado exatamente 1 perfil ambiguo (2+2), obtido {ambiguous_donors}"
    df["perfil_ambiguo_4arrays"] = df["donor_id"].isin(ambiguous_donors)

    # Flag de peso divergente intrapessoal (88 vs 115 kg)
    weight_nunique = df.groupby("donor_id")["weight(kg)"].nunique(dropna=True)
    divergent_weight_donors = weight_nunique[weight_nunique > 1].index.tolist()
    df["peso_divergente_88_115"] = df["donor_id"].isin(divergent_weight_donors)

    # Salvar tabela de doadores
    out_cols = [
        "gsm",
        "title",
        "donor_id",
        "deposito",
        "group",
        "sex",
        "age",
        "weight(kg)",
        "height(cm)",
        "imc",
        "weight loss %",
        "tumour",
        "perfil_ambiguo_4arrays",
        "peso_divergente_88_115",
    ]
    df[out_cols].to_csv(RES_DIR / "qc" / "gse131835_doadores.tsv", sep="\t", index=False)

    # Mapeamento ENSG_at -> HGNC via harmonizacao_ensembl116.tsv.gz
    harm = pd.read_csv(
        HARM_ENSEMBL_PATH,
        sep="\t",
        usecols=["ensembl_gene_id", "hgnc_symbol", "gene_biotype", "hgnc_status"],
    )
    harm = harm.dropna(subset=["ensembl_gene_id"]).drop_duplicates(subset=["ensembl_gene_id"])
    ensg_to_sym = dict(
        zip(
            harm["ensembl_gene_id"],
            harm["hgnc_symbol"].fillna("").astype(str).str.strip(),
        )
    )

    probes = expr_raw.index.tolist()
    ensg_ids = [re.sub(r"_at$", "", p) for p in probes]
    mapped_syms = []
    status_list = []
    for ensg in ensg_ids:
        sym = ensg_to_sym.get(ensg, "")
        if sym:
            mapped_syms.append(sym)
            status_list.append("MAPEADO_HGNC")
        else:
            mapped_syms.append(ensg)
            status_list.append("SEM_SIMBOLO_MANTIDO_ENSG")

    map_df = pd.DataFrame(
        {
            "probe_id": probes,
            "ensembl_gene_id": ensg_ids,
            "gene_final": mapped_syms,
            "status_mapeamento": status_list,
        }
    )

    # Checar duplicatas de gene_final; se houver, manter maior IQR (sem usar rotulos)
    dup_mask = map_df["gene_final"].duplicated(keep=False)
    n_dup_symbols = int(map_df.loc[dup_mask, "gene_final"].nunique())
    if n_dup_symbols > 0:
        iqr_vals = np.subtract(*np.percentile(expr_raw.to_numpy(dtype=float), [75, 25], axis=1))
        map_df["iqr"] = iqr_vals
        keep_idx = map_df.sort_values("iqr", ascending=False).drop_duplicates("gene_final").index
        map_df = map_df.loc[sorted(keep_idx)].reset_index(drop=True)
        expr_mapped = expr_raw.loc[map_df["probe_id"]].copy()
    else:
        expr_mapped = expr_raw.copy()

    expr_mapped.index = map_df["gene_final"].tolist()
    expr_mapped.index.name = "gene"
    map_df.to_csv(RES_DIR / "qc" / "mapeamento_gse131835_ensg_hgnc.tsv", sep="\t", index=False)

    n_total = len(probes)
    n_mapped = int((map_df["status_mapeamento"] == "MAPEADO_HGNC").sum())
    n_unmapped = int((map_df["status_mapeamento"] != "MAPEADO_HGNC").sum())

    # Estatisticas de idade e sexo no nivel do doador
    donor_tbl = df.groupby("donor_id").agg(
        group=("group", "first"),
        sex=("sex", "first"),
        age=("age", "first"),
        n_arrays=("gsm", "count"),
        perfil_ambiguo=("perfil_ambiguo_4arrays", "any"),
        peso_divergente=("peso_divergente_88_115", "any"),
    )

    info = {
        "raw_group_labels": raw_groups,
        "normalized_group_labels": df["group"].value_counts().to_dict(),
        "n_arrays": int(len(df)),
        "n_donor_profiles": int(len(donor_tbl)),
        "ambiguous_donor_id": ambiguous_donors[0],
        "ambiguous_gsms": df.loc[df["perfil_ambiguo_4arrays"], ["gsm", "title", "deposito"]].to_dict(orient="records"),
        "divergent_weight_donor_ids": divergent_weight_donors,
        "divergent_weight_rows": df.loc[df["peso_divergente_88_115"], ["gsm", "title", "deposito", "weight(kg)"]].to_dict(orient="records"),
        "donor_counts_by_group": donor_tbl["group"].value_counts().to_dict(),
        "donor_age_range_by_group": {
            g: [float(sub["age"].min()), float(sub["age"].max()), float(sub["age"].median())]
            for g, sub in donor_tbl.groupby("group")
        },
        "donor_sex_by_group": donor_tbl.groupby(["group", "sex"]).size().unstack(fill_value=0).to_dict(),
        "mapping_source": HARM_ENSEMBL_PATH.relative_to(ROOT).as_posix(),
        "n_probes_total": n_total,
        "n_probes_mapped_hgnc": n_mapped,
        "n_probes_unmapped_kept_ensg": n_unmapped,
        "mapping_rate_pct": round(100.0 * n_mapped / n_total, 2),
        "n_duplicate_hgnc_resolved_by_iqr": n_dup_symbols,
    }
    return expr_mapped, df, map_df, info


def run_modulo0() -> Dict[str, object]:
    mus, sat, meta_979, info_979 = load_gse133979()
    expr_835, meta_835, map_835, info_835 = load_gse131835()
    resumo = {"GSE133979": info_979, "GSE131835": info_835}
    save_json(resumo, RES_DIR / "qc" / "resumo_modulo0.json")
    return {
        "gse133979_mus": mus,
        "gse133979_sat": sat,
        "gse133979_meta": meta_979,
        "gse131835_expr": expr_835,
        "gse131835_meta": meta_835,
        "gse131835_map": map_835,
        "resumo": resumo,
    }
