"""Modulo 2 - Expressao diferencial exploratoria (OLS + t moderada empirical Bayes + BH)."""

from __future__ import annotations

from pathlib import Path
from typing import Dict, List, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from piloto_utils import (
    TODOS_GENES_ASSINATURAS,
    DEFAULT_SEED,
    PREV_SYMBOL_ALIASES,
    RES_DIR,
    fit_eb_ols,
    save_json,
    verify_eb_ols_null,
)

DE_DIR = RES_DIR / "de"
FIG_DIR = RES_DIR / "figuras"

ASSINATURAS_HIGHLIGHT_SET = set(TODOS_GENES_ASSINATURAS) | {a for al in PREV_SYMBOL_ALIASES.values() for a in al}


def collapse_gse131835_ambiguous(expr: pd.DataFrame, meta: pd.DataFrame) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Colapsa o perfil ambiguo (2 VAT + 2 SAT) pela media por deposito (analise primaria)."""
    new_cols = {}
    meta_rows = []
    for (did, dep), sub in meta.groupby(["donor_id", "deposito"], sort=True):
        col_id = f"{did}_{dep}"
        if len(sub) == 1:
            gsm = sub["gsm"].iloc[0]
            new_cols[col_id] = expr[gsm].to_numpy(dtype=float)
            row = sub.iloc[0].to_dict()
        else:
            gsms = sub["gsm"].tolist()
            new_cols[col_id] = expr[gsms].mean(axis=1).to_numpy(dtype=float)
            row = sub.iloc[0].to_dict()
            row["gsm"] = "+".join(gsms)
            row["title"] = "+".join(sub["title"].tolist())
        row["sample_id"] = col_id
        meta_rows.append(row)

    expr_col = pd.DataFrame(new_cols, index=expr.index)
    meta_col = pd.DataFrame(meta_rows).reset_index(drop=True)
    # Alinhar ordem das colunas
    expr_col = expr_col[meta_col["sample_id"].tolist()]
    return expr_col, meta_col


def design_gse133979(meta: pd.DataFrame, adjust_sex: bool = False) -> Tuple[np.ndarray, np.ndarray]:
    n = len(meta)
    intercept = np.ones(n, dtype=float)
    grp = (meta["grupo"] == "PDAC").astype(float).to_numpy()
    if not adjust_sex:
        X = np.column_stack([intercept, grp])
        c = np.array([0.0, 1.0])
    else:
        sex = (meta["sexo"] == "M").astype(float).to_numpy()
        X = np.column_stack([intercept, grp, sex])
        c = np.array([0.0, 1.0, 0.0])
    return X, c


def design_gse131835_3groups(
    meta: pd.DataFrame,
    adjust_age_sex: bool = False,
    adjust_imc: bool = False,
) -> Tuple[np.ndarray, Dict[str, np.ndarray]]:
    """Matriz de desenho sem intercepto (celulas por grupo: CONTROL, CWS, CWL) + covariaveis."""
    g_ctrl = (meta["group"] == "CONTROL").astype(float).to_numpy()
    g_cws = (meta["group"] == "CWS").astype(float).to_numpy()
    g_cwl = (meta["group"] == "CWL").astype(float).to_numpy()
    cols = [g_ctrl, g_cws, g_cwl]
    if adjust_age_sex:
        age = meta["age"].to_numpy(dtype=float)
        age = age - np.mean(age)
        sex = (meta["sex"] == "M").astype(float).to_numpy()
        cols.extend([age, sex])
    if adjust_imc:
        imc = meta["imc"].to_numpy(dtype=float)
        imc = imc - np.mean(imc)
        cols.append(imc)
    X = np.column_stack(cols)
    p = X.shape[1]

    def pad(v3: List[float]) -> np.ndarray:
        v = np.zeros(p, dtype=float)
        v[:3] = v3
        return v

    contrasts = {
        "CWL_vs_CWS": pad([0.0, -1.0, 1.0]),
        "CWL_vs_CONTROL": pad([-1.0, 0.0, 1.0]),
        "CWS_vs_CONTROL": pad([-1.0, 1.0, 0.0]),
    }
    return X, contrasts


def summarize_de(df: pd.DataFrame, effect_col: str) -> Dict[str, object]:
    top5 = df.sort_values("p").head(5)[["gene", effect_col, "t_mod", "p", "q"]].to_dict(orient="records")
    return {
        "n_genes": int(len(df)),
        "n_p_lt_005": int((df["p"] < 0.05).sum()),
        "n_q_lt_010_qualquer_efeito": int((df["q"] < 0.10).sum()),
        "n_q_lt_005_qualquer_efeito": int((df["q"] < 0.05).sum()),
        "n_detectavel_q010_ef05": int(df["detectavel_q010"].sum()),
        "n_detectavel_q005_ef05": int(df["detectavel_q005"].sum()),
        "n_up_detectavel_q010": int(((df["detectavel_q010"]) & (df[effect_col] > 0)).sum()),
        "n_down_detectavel_q010": int(((df["detectavel_q010"]) & (df[effect_col] < 0)).sum()),
        "min_p": float(df["p"].min()),
        "min_q": float(df["q"].min()),
        "top5": top5,
    }


def plot_volcano(
    df: pd.DataFrame,
    effect_col: str,
    title: str,
    xlabel: str,
    out_path: Path,
) -> None:
    x = df[effect_col].to_numpy(dtype=float)
    y = -np.log10(np.clip(df["p"].to_numpy(dtype=float), 1e-300, 1.0))
    det = df["detectavel_q010"].to_numpy(dtype=bool)
    is_assinatura = df["gene"].isin(ASSINATURAS_HIGHLIGHT_SET).to_numpy()

    fig, ax = plt.subplots(figsize=(7.6, 5.4))
    ax.scatter(x[~det & ~is_assinatura], y[~det & ~is_assinatura], c="#BDBDBD", s=9, alpha=0.5, label="Nao detectavel")
    ax.scatter(x[det & ~is_assinatura], y[det & ~is_assinatura], c="#1F77B4", s=16, alpha=0.8, label="q<0,10 e |efeito|>=0,5")
    ax.scatter(x[is_assinatura], y[is_assinatura], c="#D62728", s=34, alpha=0.95, edgecolors="black", linewidths=0.4, zorder=4, label="Gene das assinaturas")

    # Rotular top 8 genes por menor p + top 4 genes das assinaturas por menor p
    to_label = pd.concat([
        df.sort_values("p").head(8),
        df[df["gene"].isin(ASSINATURAS_HIGHLIGHT_SET)].sort_values("p").head(5),
    ]).drop_duplicates("gene")

    for _, row in to_label.iterrows():
        gx = float(row[effect_col])
        gy = float(-np.log10(max(float(row["p"]), 1e-300)))
        ax.annotate(
            row["gene"],
            (gx, gy),
            xytext=(4, 3),
            textcoords="offset points",
            fontsize=7.2,
            color="#8B0000" if row["gene"] in ASSINATURAS_HIGHLIGHT_SET else "#111111",
        )

    ax.axvline(-0.5, color="gray", linestyle="--", linewidth=0.8)
    ax.axvline(0.5, color="gray", linestyle="--", linewidth=0.8)
    ax.axhline(-np.log10(0.05), color="gray", linestyle=":", linewidth=0.8)
    ax.set_xlabel(xlabel)
    ax.set_ylabel("-log10(p)")
    ax.set_title(title, fontsize=10.5, fontweight="bold")
    ax.legend(fontsize=8, loc="upper right", frameon=True)
    ax.grid(alpha=0.25, linestyle="--")
    fig.tight_layout()
    fig.savefig(out_path, dpi=300)
    plt.close(fig)


def run_modulo2(m1: Dict[str, object], seed: int = DEFAULT_SEED) -> Dict[str, object]:
    mus: pd.DataFrame = m1["mus"]
    sat: pd.DataFrame = m1["sat"]
    meta_mus: pd.DataFrame = m1["meta_mus"]
    meta_sat: pd.DataFrame = m1["meta_sat"]
    expr_835: pd.DataFrame = m1["expr_835"]
    meta_835: pd.DataFrame = m1["meta_835"]

    de_tables: Dict[str, pd.DataFrame] = {}
    de_summaries: Dict[str, Dict[str, object]] = {}

    # 0. Verificacao obrigatoria do estimador sob H0
    X_null_979, c_null_979 = design_gse133979(meta_mus, adjust_sex=False)
    null_check_979 = verify_eb_ols_null(len(meta_mus), X_null_979, c_null_979, seed=seed)

    # 1. GSE133979 - Musculo e SAT
    for tecido, expr_t, meta_t in [("musculo", mus, meta_mus), ("sat", sat, meta_sat)]:
        # Nao ajustado
        X, c = design_gse133979(meta_t, adjust_sex=False)
        res, eb_meta = fit_eb_ols(expr_t.to_numpy(), X, c, expr_t.index.tolist(), effect_col="efeito_deltaVST")
        key = f"gse133979_{tecido}_nao_ajustado"
        res.to_csv(DE_DIR / f"{key}.tsv", sep="\t", index=False)
        de_tables[key] = res
        de_summaries[key] = {**summarize_de(res, "efeito_deltaVST"), "eb_meta": eb_meta}

        plot_volcano(
            res,
            "efeito_deltaVST",
            f"Volcano GSE133979 {tecido.upper()} - PDAC vs CONTROLE (nao ajustado)",
            "Efeito (delta VST: PDAC - CONTROLE)",
            FIG_DIR / f"de_volcano_{key}.png",
        )

        # Ajustado por sexo
        X_s, c_s = design_gse133979(meta_t, adjust_sex=True)
        res_s, eb_meta_s = fit_eb_ols(expr_t.to_numpy(), X_s, c_s, expr_t.index.tolist(), effect_col="efeito_deltaVST")
        key_s = f"gse133979_{tecido}_ajustado_sexo"
        res_s.to_csv(DE_DIR / f"{key_s}.tsv", sep="\t", index=False)
        de_tables[key_s] = res_s
        de_summaries[key_s] = {**summarize_de(res_s, "efeito_deltaVST"), "eb_meta": eb_meta_s}

        # Estratificacao descritiva por sexo
        for sx in ["M", "F"]:
            sub_m = meta_t[meta_t["sexo"] == sx].reset_index(drop=True)
            sub_e = expr_t[sub_m["title"].tolist()]
            X_e, c_e = design_gse133979(sub_m, adjust_sex=False)
            res_e, eb_e = fit_eb_ols(sub_e.to_numpy(), X_e, c_e, sub_e.index.tolist(), effect_col="efeito_deltaVST")
            key_e = f"gse133979_{tecido}_estrato_sexo_{sx}"
            res_e.to_csv(DE_DIR / f"{key_e}.tsv", sep="\t", index=False)
            de_tables[key_e] = res_e
            de_summaries[key_e] = {**summarize_de(res_e, "efeito_deltaVST"), "eb_meta": eb_e}

    # 2. GSE131835 - Colapso primario do perfil ambiguo por deposito (1 VAT + 1 SAT por doador)
    expr_835_col, meta_835_col = collapse_gse131835_ambiguous(expr_835, meta_835)

    # Verificacao sob H0 para desenho 3 grupos de GSE131835 SAT (n=23)
    meta_835_sat_p = meta_835_col[meta_835_col["deposito"] == "SAT"].reset_index(drop=True)
    X_null_835, c_null_835_map = design_gse131835_3groups(meta_835_sat_p, adjust_age_sex=False)
    null_check_835 = verify_eb_ols_null(
        len(meta_835_sat_p), X_null_835, c_null_835_map["CWL_vs_CWS"], seed=seed + 1
    )

    # Modelos estratificados por deposito (VAT e SAT)
    for dep in ["VAT", "SAT"]:
        m_dep = meta_835_col[meta_835_col["deposito"] == dep].reset_index(drop=True)
        e_dep = expr_835_col[m_dep["sample_id"].tolist()]

        # Primario: media do perfil ambiguo, sem covariaveis
        X, c_map = design_gse131835_3groups(m_dep, adjust_age_sex=False)
        for cname, cvec in c_map.items():
            res, eb_m = fit_eb_ols(e_dep.to_numpy(), X, cvec, e_dep.index.tolist(), effect_col="efeito_deltaLog2")
            key = f"gse131835_{dep.lower()}_{cname}_primario"
            res.to_csv(DE_DIR / f"{key}.tsv", sep="\t", index=False)
            de_tables[key] = res
            de_summaries[key] = {**summarize_de(res, "efeito_deltaLog2"), "eb_meta": eb_m}
            if cname in ("CWL_vs_CWS", "CWL_vs_CONTROL", "CWS_vs_CONTROL"):
                plot_volcano(
                    res,
                    "efeito_deltaLog2",
                    f"Volcano GSE131835 {dep} - {cname.replace('_', ' ')} (primario)",
                    "Efeito (delta log2 SCAN)",
                    FIG_DIR / f"de_volcano_{key}.png",
                )

        # Ajustado por idade + sexo (S3)
        X_as, c_as = design_gse131835_3groups(m_dep, adjust_age_sex=True)
        for cname, cvec in c_as.items():
            res, eb_m = fit_eb_ols(e_dep.to_numpy(), X_as, cvec, e_dep.index.tolist(), effect_col="efeito_deltaLog2")
            key = f"gse131835_{dep.lower()}_{cname}_ajustado_idade_sexo"
            res.to_csv(DE_DIR / f"{key}.tsv", sep="\t", index=False)
            de_tables[key] = res
            de_summaries[key] = {**summarize_de(res, "efeito_deltaLog2"), "eb_meta": eb_m}

        # Sensibilidade S1: excluir perfil ambiguo
        m_s1 = m_dep[~m_dep["perfil_ambiguo_4arrays"]].reset_index(drop=True)
        e_s1 = expr_835_col[m_s1["sample_id"].tolist()]
        X_s1, c_s1 = design_gse131835_3groups(m_s1, adjust_age_sex=False)
        for cname in ["CWL_vs_CWS", "CWS_vs_CONTROL"]:
            res, eb_m = fit_eb_ols(e_s1.to_numpy(), X_s1, c_s1[cname], e_s1.index.tolist(), effect_col="efeito_deltaLog2")
            key = f"gse131835_{dep.lower()}_{cname}_sens_S1_sem_ambiguo"
            res.to_csv(DE_DIR / f"{key}.tsv", sep="\t", index=False)
            de_tables[key] = res
            de_summaries[key] = {**summarize_de(res, "efeito_deltaLog2"), "eb_meta": eb_m}

        # Sensibilidade S2: excluir doador peso 88/115 kg
        m_s2 = m_dep[~m_dep["peso_divergente_88_115"]].reset_index(drop=True)
        e_s2 = expr_835_col[m_s2["sample_id"].tolist()]
        X_s2, c_s2 = design_gse131835_3groups(m_s2, adjust_age_sex=False)
        for cname in ["CWL_vs_CWS", "CWS_vs_CONTROL"]:
            res, eb_m = fit_eb_ols(e_s2.to_numpy(), X_s2, c_s2[cname], e_s2.index.tolist(), effect_col="efeito_deltaLog2")
            key = f"gse131835_{dep.lower()}_{cname}_sens_S2_sem_peso88_115"
            res.to_csv(DE_DIR / f"{key}.tsv", sep="\t", index=False)
            de_tables[key] = res
            de_summaries[key] = {**summarize_de(res, "efeito_deltaLog2"), "eb_meta": eb_m}

        # Sensibilidade S3 IMC (usando 88 kg e 115 kg separadamente para doador divergente)
        for peso_alt in [88.0, 115.0]:
            m_imc = m_dep.copy()
            mask_div = m_imc["peso_divergente_88_115"]
            m_imc.loc[mask_div, "weight(kg)"] = peso_alt
            m_imc["imc"] = m_imc["weight(kg)"] / ((m_imc["height(cm)"] / 100.0) ** 2)
            # Filtrar eventuais NA de IMC
            m_imc = m_imc.dropna(subset=["imc"]).reset_index(drop=True)
            e_imc = expr_835_col[m_imc["sample_id"].tolist()]
            X_i, c_i = design_gse131835_3groups(m_imc, adjust_age_sex=True, adjust_imc=True)
            res, eb_m = fit_eb_ols(
                e_imc.to_numpy(), X_i, c_i["CWL_vs_CWS"], e_imc.index.tolist(), effect_col="efeito_deltaLog2"
            )
            key = f"gse131835_{dep.lower()}_CWL_vs_CWS_sens_S3_imc_{int(peso_alt)}kg"
            res.to_csv(DE_DIR / f"{key}.tsv", sep="\t", index=False)
            de_tables[key] = res
            de_summaries[key] = {**summarize_de(res, "efeito_deltaLog2"), "eb_meta": eb_m}

    # 3. Controle positivo obrigatorio: VAT vs SAT pareado por doador (23 doadores)
    donors = sorted(meta_835_col["donor_id"].unique())
    diff_cols = {}
    donor_groups = []
    for did in donors:
        vat_col = f"{did}_VAT"
        sat_col = f"{did}_SAT"
        diff_cols[did] = expr_835_col[vat_col].to_numpy(dtype=float) - expr_835_col[sat_col].to_numpy(dtype=float)
        g = meta_835_col.loc[meta_835_col["donor_id"] == did, "group"].iloc[0]
        donor_groups.append(g)

    diff_df = pd.DataFrame(diff_cols, index=expr_835_col.index)
    donor_meta = pd.DataFrame({"donor_id": donors, "group": donor_groups})

    X_pair = np.ones((len(donors), 1), dtype=float)
    res_vs, eb_vs = fit_eb_ols(
        diff_df.to_numpy(), X_pair, np.array([1.0]), diff_df.index.tolist(), effect_col="efeito_VAT_minus_SAT"
    )
    key_vs = "gse131835_VAT_vs_SAT_pareado_geral"
    res_vs.to_csv(DE_DIR / f"{key_vs}.tsv", sep="\t", index=False)
    de_tables[key_vs] = res_vs
    de_summaries[key_vs] = {**summarize_de(res_vs, "efeito_VAT_minus_SAT"), "eb_meta": eb_vs}

    plot_volcano(
        res_vs,
        "efeito_VAT_minus_SAT",
        "Volcano GSE131835 - Controle Positivo VAT vs SAT (pareado por doador, n=23)",
        "Efeito pareado (delta log2: VAT - SAT)",
        FIG_DIR / f"de_volcano_{key_vs}.png",
    )

    # Pareado VAT vs SAT dentro de cada grupo
    for g in ["CWL", "CWS", "CONTROL"]:
        sub_d = donor_meta[donor_meta["group"] == g]["donor_id"].tolist()
        sub_diff = diff_df[sub_d]
        X_g = np.ones((len(sub_d), 1), dtype=float)
        res_g, eb_g = fit_eb_ols(
            sub_diff.to_numpy(), X_g, np.array([1.0]), sub_diff.index.tolist(), effect_col="efeito_VAT_minus_SAT"
        )
        key_g = f"gse131835_VAT_vs_SAT_pareado_{g}"
        res_g.to_csv(DE_DIR / f"{key_g}.tsv", sep="\t", index=False)
        de_tables[key_g] = res_g
        de_summaries[key_g] = {**summarize_de(res_g, "efeito_VAT_minus_SAT"), "eb_meta": eb_g}

    # Interacao deposito x grupo (CWL vs CWS) sobre d_i = VAT_i - SAT_i
    dm_int = donor_meta[donor_meta["group"].isin(["CWL", "CWS"])].reset_index(drop=True)
    diff_int = diff_df[dm_int["donor_id"].tolist()]
    X_int = np.column_stack([np.ones(len(dm_int)), (dm_int["group"] == "CWL").astype(float).to_numpy()])
    res_int, eb_int = fit_eb_ols(
        diff_int.to_numpy(), X_int, np.array([0.0, 1.0]), diff_int.index.tolist(), effect_col="efeito_interacao_CWL_minus_CWS"
    )
    key_int = "gse131835_interacao_deposito_CWL_vs_CWS"
    res_int.to_csv(DE_DIR / f"{key_int}.tsv", sep="\t", index=False)
    de_tables[key_int] = res_int
    de_summaries[key_int] = {**summarize_de(res_int, "efeito_interacao_CWL_minus_CWS"), "eb_meta": eb_int}

    controle_positivo_aprovado = bool((res_vs["q"] < 0.05).sum() > 0)

    resumo_m2 = {
        "verificacao_estimador_H0": {
            "desenho_GSE133979": null_check_979,
            "desenho_GSE131835": null_check_835,
        },
        "controle_positivo_VAT_vs_SAT_aprovado": controle_positivo_aprovado,
        "controle_positivo_n_q005": int((res_vs["q"] < 0.05).sum()),
        "contrastes": de_summaries,
    }
    save_json(resumo_m2, DE_DIR / "resumo_modulo2_de.json")

    return {
        "de_tables": de_tables,
        "expr_835_col": expr_835_col,
        "meta_835_col": meta_835_col,
        "resumo_m2": resumo_m2,
    }
