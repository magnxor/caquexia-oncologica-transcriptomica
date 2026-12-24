"""Modulo 4 - Testes formais exploratorios de H1, H2, H3 e candidatos a superficie/secretoma."""

from __future__ import annotations

from pathlib import Path
from typing import Dict, List, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

from piloto_utils import (
    TODOS_GENES_ASSINATURAS,
    DEFAULT_SEED,
    GENES_DESTAQUE_ASSINATURAS,
    PREV_SYMBOL_ALIASES,
    RES_DIR,
    fit_eb_ols,
    save_json,
)

CAND_DIR = RES_DIR / "candidatos"
FIG_DIR = RES_DIR / "figuras"

# Mapa reverso prev_symbol -> simbolo HGNC atual para harmonizar matrizes entre GSE133979 e GSE131835
ALIAS_TO_CANONICAL = {alias: canon for canon, aliases in PREV_SYMBOL_ALIASES.items() for alias in aliases}


def canonicalize_index(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    new_idx = [ALIAS_TO_CANONICAL.get(g, g) for g in out.index]
    out.index = new_idx
    if out.index.duplicated().any():
        out = out[~out.index.duplicated(keep="first")]
    return out


def eval_H1(m2: Dict[str, object], m3: Dict[str, object]) -> Dict[str, object]:
    """Avalia H1 e H1-R1 conforme criterios exploratorios pre-definidos (H1)."""
    ctrl_pos_ok = bool(m2["resumo_m2"]["controle_positivo_VAT_vs_SAT_aprovado"])
    if not ctrl_pos_ok:
        return {"veredito": "NAO_INTERPRETAVEL_CONTROLE_POSITIVO_FALHOU", "detalhes": {}}

    test_df: pd.DataFrame = m3["test_df"]
    de_tables: Dict[str, pd.DataFrame] = m2["de_tables"]
    paired_df: pd.DataFrame = m3["paired_df"]

    # Blocos adiposo/neuroimune (assinaturas 4..14)
    target_codes = {
        "S04_jak_stat3_nfkb",
        "S05_lipolise",
        "S06_beta_adrenergico",
        "S07_browning_termogenese",
        "S08_mediadores_pro_lipoliticos",
        "S09_citocinas_quimiocinas",
        "S10_gdf15_gfral",
        "S11_inervacao_jnm",
        "S12_infiltrado_imune",
        "S13_celulas_b_ig",
        "S14_complemento",
    }

    h1_hits = []
    h1_r1_hits = []
    for dep in ["SAT", "VAT"]:
        sub_cwls = test_df[(test_df["contraste_id"] == f"GSE131835_{dep}|CWL_vs_CWS") & (test_df["codigo"].isin(target_codes))].set_index("codigo")
        sub_cwlc = test_df[(test_df["contraste_id"] == f"GSE131835_{dep}|CWL_vs_CONTROL") & (test_df["codigo"].isin(target_codes))].set_index("codigo")
        sub_cwsc = test_df[(test_df["contraste_id"] == f"GSE131835_{dep}|CWS_vs_CONTROL") & (test_df["codigo"].isin(target_codes))].set_index("codigo")

        for cod in sorted(target_codes):
            r_main = sub_cwls.loc[cod]
            r_ctrl = sub_cwlc.loc[cod]
            r_rival = sub_cwsc.loc[cod]
            if r_main["status"] != "AVALIAVEL":
                continue

            same_dir_ctrl = np.sign(r_main["diff_mean"]) == np.sign(r_ctrl["diff_mean"])
            persists_s1 = (np.sign(r_main["diff_S1_sem_ambiguo"]) == np.sign(r_main["diff_mean"])) and (r_main["p_S1_sem_ambiguo"] < 0.10)
            persists_s2 = (np.sign(r_main["diff_S2_sem_peso"]) == np.sign(r_main["diff_mean"])) and (r_main["p_S2_sem_peso"] < 0.10)
            not_reproduced_rival = not (
                (r_rival["p_mw"] < 0.05) and (np.sign(r_rival["diff_mean"]) == np.sign(r_main["diff_mean"]))
            )

            if (r_main["p_mw"] < 0.05) and (r_main["p_perm"] < 0.05) and same_dir_ctrl and persists_s1 and persists_s2 and not_reproduced_rival:
                h1_hits.append(
                    {
                        "deposito": dep,
                        "codigo": cod,
                        "assinatura": r_main["assinatura"],
                        "diff_CWL_vs_CWS": float(r_main["diff_mean"]),
                        "p_mw": float(r_main["p_mw"]),
                        "p_perm": float(r_main["p_perm"]),
                        "p_S1": float(r_main["p_S1_sem_ambiguo"]),
                        "p_S2": float(r_main["p_S2_sem_peso"]),
                        "p_cov_idade_sexo": float(r_main["p_cov"]),
                        "p_S4_infiltrado": float(r_main["p_S4_infiltrado"]),
                    }
                )

            if (r_rival["p_mw"] < 0.05) and (np.sign(r_rival["diff_mean"]) == np.sign(r_ctrl["diff_mean"])):
                h1_r1_hits.append(
                    {
                        "deposito": dep,
                        "codigo": cod,
                        "assinatura": r_rival["assinatura"],
                        "diff_CWS_vs_CONTROL": float(r_rival["diff_mean"]),
                        "p_mw_CWS_vs_CONTROL": float(r_rival["p_mw"]),
                        "diff_CWL_vs_CONTROL": float(r_ctrl["diff_mean"]),
                        "p_mw_CWL_vs_CONTROL": float(r_ctrl["p_mw"]),
                    }
                )

    n_det_sat = int(de_tables["gse131835_sat_CWL_vs_CWS_primario"]["detectavel_q010"].sum())
    n_det_vat = int(de_tables["gse131835_vat_CWL_vs_CWS_primario"]["detectavel_q010"].sum())
    n_nom_sig_vias = int(
        (
            (test_df["contraste_id"].isin(["GSE131835_SAT|CWL_vs_CWS", "GSE131835_VAT|CWL_vs_CWS"]))
            & (test_df["codigo"].isin(target_codes))
            & (test_df["p_mw"] < 0.05)
        ).sum()
    )

    if len(h1_hits) >= 1:
        veredito = "SUPORTE_EXPLORATORIO_H1"
    elif len(h1_r1_hits) >= 1:
        veredito = "SUPORTE_H1_R1_EFEITO_TUMORAL"
    elif n_det_sat == 0 and n_det_vat == 0 and n_nom_sig_vias == 0:
        veredito = "REFUTACAO_EXPLORATORIA_H1"
    else:
        veredito = "INCONCLUSIVO"

    return {
        "veredito": veredito,
        "controle_positivo_VAT_vs_SAT_aprovado": ctrl_pos_ok,
        "n_genes_detectaveis_q010_ef05_SAT_CWL_vs_CWS": n_det_sat,
        "n_genes_detectaveis_q010_ef05_VAT_CWL_vs_CWS": n_det_vat,
        "n_assinaturas_nominais_p005_CWL_vs_CWS": n_nom_sig_vias,
        "assinaturas_suporte_H1": h1_hits,
        "assinaturas_suporte_H1_R1_CWS_vs_CONTROL": h1_r1_hits,
        "interacoes_deposito_p005": paired_df[paired_df["p_interacao_mw"] < 0.05][
            ["codigo", "assinatura", "interacao_CWL_minus_CWS_diff", "p_interacao_mw"]
        ].to_dict(orient="records"),
    }


def perm_spearman_paired_t(
    mus: pd.DataFrame,
    sat: pd.DataFrame,
    meta_mus: pd.DataFrame,
    meta_sat: pd.DataFrame,
    n_perm: int = 1000,
    rng: np.random.Generator | None = None,
) -> Tuple[float, float, np.ndarray]:
    """Permutacao de rotulos de grupo no nivel do doador preservando pareamento musculo-SAT."""
    if rng is None:
        rng = np.random.default_rng(DEFAULT_SEED)

    common_genes = sorted(set(mus.index) & set(sat.index))
    Ym = mus.loc[common_genes].to_numpy(dtype=float)
    Ys = sat.loc[common_genes].to_numpy(dtype=float)

    donors_m = meta_mus["donor_id"].tolist()
    donors_s = meta_sat["donor_id"].tolist()
    all_donors = sorted(set(donors_m) | set(donors_s))
    donor_to_grp = {}
    for _, r in pd.concat([meta_mus, meta_sat]).iterrows():
        donor_to_grp[r["donor_id"]] = 1.0 if r["grupo"] == "PDAC" else 0.0
    base_labels = np.array([donor_to_grp[d] for d in all_donors], dtype=float)
    d_idx_m = np.array([all_donors.index(d) for d in donors_m])
    d_idx_s = np.array([all_donors.index(d) for d in donors_s])

    def fast_t(Y: np.ndarray, g: np.ndarray) -> np.ndarray:
        n1 = float(np.sum(g == 1))
        n0 = float(np.sum(g == 0))
        m1 = Y[:, g == 1].mean(axis=1)
        m0 = Y[:, g == 0].mean(axis=1)
        s1 = ((Y[:, g == 1] - m1[:, None]) ** 2).sum(axis=1)
        s0 = ((Y[:, g == 0] - m0[:, None]) ** 2).sum(axis=1)
        sp2 = (s1 + s0) / (n1 + n0 - 2.0)
        return (m1 - m0) / np.sqrt(np.maximum(sp2, 1e-12) * (1.0 / n1 + 1.0 / n0))

    tm_obs = fast_t(Ym, base_labels[d_idx_m])
    ts_obs = fast_t(Ys, base_labels[d_idx_s])
    rho_obs, _ = stats.spearmanr(tm_obs, ts_obs)

    null_rhos = np.empty(n_perm, dtype=float)
    for b in range(n_perm):
        perm_lbl = rng.permutation(base_labels)
        tm = fast_t(Ym, perm_lbl[d_idx_m])
        ts = fast_t(Ys, perm_lbl[d_idx_s])
        null_rhos[b], _ = stats.spearmanr(tm, ts)

    p_perm = float((np.sum(np.abs(null_rhos) >= abs(rho_obs)) + 1) / (n_perm + 1))
    return float(rho_obs), p_perm, null_rhos


def eval_H2(
    m1: Dict[str, object],
    m2: Dict[str, object],
    m3: Dict[str, object],
    rng: np.random.Generator,
) -> Tuple[Dict[str, object], pd.DataFrame, np.ndarray]:
    """Avalia H2 (coordenacao musculo <-> SAT em GSE133979) conforme criterios exploratorios pre-definidos (H2)."""
    mus: pd.DataFrame = m1["mus"]
    sat: pd.DataFrame = m1["sat"]
    meta_mus: pd.DataFrame = m1["meta_mus"]
    meta_sat: pd.DataFrame = m1["meta_sat"]
    de_tables: Dict[str, pd.DataFrame] = m2["de_tables"]
    test_df: pd.DataFrame = m3["test_df"]
    scores_mus_z: pd.DataFrame = m3["scores_mus_z"]
    scores_sat_z: pd.DataFrame = m3["scores_sat_z"]

    # (i) Correlacao Spearman entre t_mod de musculo e SAT nos genes compartilhados
    de_m = de_tables["gse133979_musculo_nao_ajustado"].set_index("gene")
    de_s = de_tables["gse133979_sat_nao_ajustado"].set_index("gene")
    common = sorted(set(de_m.index) & set(de_s.index))
    rho_t_obs, p_t_asymp = stats.spearmanr(de_m.loc[common, "t_mod"], de_s.loc[common, "t_mod"])

    # Permutacao de rotulos no nivel do doador (1.000x)
    _, p_t_perm, null_rhos_h2 = perm_spearman_paired_t(mus, sat, meta_mus, meta_sat, n_perm=1000, rng=rng)

    # Sensibilidade H2-R2: modelo ajustado por sexo
    de_m_sx = de_tables["gse133979_musculo_ajustado_sexo"].set_index("gene")
    de_s_sx = de_tables["gse133979_sat_ajustado_sexo"].set_index("gene")
    rho_t_sex, p_t_sex = stats.spearmanr(de_m_sx.loc[common, "t_mod"], de_s_sx.loc[common, "t_mod"])

    # (ii) Assinaturas neuroimunes concordantes (p < 0,05 em cada tecido, mesmo sentido)
    neuro_codes = ["S04_jak_stat3_nfkb", "S09_citocinas_quimiocinas", "S12_infiltrado_imune", "S14_complemento"]
    sub_m = test_df[(test_df["contraste_id"] == "GSE133979_musculo|PDAC_vs_CONTROLE") & (test_df["codigo"].isin(neuro_codes))].set_index("codigo")
    sub_s = test_df[(test_df["contraste_id"] == "GSE133979_SAT|PDAC_vs_CONTROLE") & (test_df["codigo"].isin(neuro_codes))].set_index("codigo")

    concordant_neuro = []
    for cod in neuro_codes:
        rm, rs = sub_m.loc[cod], sub_s.loc[cod]
        if rm["status"] == "AVALIAVEL" and rs["status"] == "AVALIAVEL":
            if (rm["p_mw"] < 0.05) and (rs["p_mw"] < 0.05) and (np.sign(rm["diff_mean"]) == np.sign(rs["diff_mean"])):
                concordant_neuro.append(
                    {
                        "codigo": cod,
                        "assinatura": rm["assinatura"],
                        "diff_musculo": float(rm["diff_mean"]),
                        "p_musculo": float(rm["p_mw"]),
                        "diff_SAT": float(rs["diff_mean"]),
                        "p_SAT": float(rs["p_mw"]),
                    }
                )

    # (iii) Correlacao pareada de escores musculo <-> SAT nos 33 doadores pareados (todos e dentro de PDAC)
    m_map = dict(zip(meta_mus["donor_id"], meta_mus["title"]))
    s_map = dict(zip(meta_sat["donor_id"], meta_sat["title"]))
    grp_map = dict(zip(meta_mus["donor_id"], meta_mus["grupo"]))
    paired_donors = sorted(set(m_map.keys()) & set(s_map.keys()))
    pdac_donors = [d for d in paired_donors if grp_map[d] == "PDAC"]

    paired_corr_rows = []
    any_pdac_neuro_pos = False
    for cod in scores_mus_z.columns:
        vm_all = np.array([scores_mus_z.loc[m_map[d], cod] for d in paired_donors], dtype=float)
        vs_all = np.array([scores_sat_z.loc[s_map[d], cod] for d in paired_donors], dtype=float)
        if np.any(~np.isfinite(vm_all)) or np.any(~np.isfinite(vs_all)):
            continue
        rho_all, p_all = stats.spearmanr(vm_all, vs_all)

        vm_p = np.array([scores_mus_z.loc[m_map[d], cod] for d in pdac_donors], dtype=float)
        vs_p = np.array([scores_sat_z.loc[s_map[d], cod] for d in pdac_donors], dtype=float)
        rho_p, p_p = stats.spearmanr(vm_p, vs_p)

        # Permutacao do pareamento dentro de PDAC (1.000x)
        cnt = 0
        for _ in range(1000):
            r_b, _ = stats.spearmanr(vm_p, rng.permutation(vs_p))
            if abs(r_b) >= abs(rho_p) - 1e-12:
                cnt += 1
        p_perm_p = float((cnt + 1) / 1001)

        if cod in neuro_codes and rho_p > 0 and p_p < 0.05:
            any_pdac_neuro_pos = True

        paired_corr_rows.append(
            {
                "codigo": cod,
                "eh_neuroimune_H2": cod in neuro_codes,
                "n_pareados_todos": len(paired_donors),
                "rho_todos": float(rho_all),
                "p_todos": float(p_all),
                "n_pareados_PDAC": len(pdac_donors),
                "rho_PDAC": float(rho_p),
                "p_PDAC": float(p_p),
                "p_perm_PDAC": p_perm_p,
            }
        )
    paired_corr_df = pd.DataFrame(paired_corr_rows)
    paired_corr_df.to_csv(CAND_DIR / "h2_correlacoes_pareadas_escores.tsv", sep="\t", index=False)

    # Classificacao exploratoria de H2 (criterios pre-definidos de H2)
    if (p_t_perm < 0.05) and (rho_t_obs > 0) and (len(concordant_neuro) >= 1) and any_pdac_neuro_pos:
        veredito = "SUPORTE_EXPLORATORIO_H2"
    elif (len(concordant_neuro) >= 1) and not any_pdac_neuro_pos:
        veredito = "SUPORTE_H2_R1_EFEITO_GRUPO_SEM_ACOPLAMENTO"
    elif (p_t_perm >= 0.05) and (len(concordant_neuro) == 0):
        veredito = "REFUTACAO_EXPLORATORIA_H2"
    else:
        veredito = "INCONCLUSIVO"

    scatter_df = pd.DataFrame(
        {
            "gene": common,
            "t_musculo": de_m.loc[common, "t_mod"].to_numpy(dtype=float),
            "t_sat": de_s.loc[common, "t_mod"].to_numpy(dtype=float),
        }
    )

    res = {
        "veredito": veredito,
        "n_genes_compartilhados": len(common),
        "rho_spearman_t_mod": float(rho_t_obs),
        "p_assintotico_t_mod": float(p_t_asymp),
        "p_perm_doador_1000x": float(p_t_perm),
        "rho_t_mod_ajustado_sexo": float(rho_t_sex),
        "p_t_mod_ajustado_sexo": float(p_t_sex),
        "n_assinaturas_neuroimunes_concordantes": len(concordant_neuro),
        "assinaturas_neuroimunes_concordantes": concordant_neuro,
        "alguma_neuroimune_correlacionada_em_PDAC": any_pdac_neuro_pos,
        "correlacoes_pareadas_neuroimunes": paired_corr_df[paired_corr_df["eh_neuroimune_H2"]].to_dict(orient="records"),
    }
    return res, scatter_df, null_rhos_h2


def eval_H3_and_candidates(
    m1: Dict[str, object],
    m2: Dict[str, object],
    rng: np.random.Generator,
) -> Tuple[Dict[str, object], pd.DataFrame, pd.DataFrame, np.ndarray]:
    """Avalia H3 (convergencia SAT cruzada + rival CWS vs CONTROL) e gera tabela de candidatos."""
    sat_979: pd.DataFrame = canonicalize_index(m1["sat"])
    meta_sat_979: pd.DataFrame = m1["meta_sat"]
    expr_835_col: pd.DataFrame = canonicalize_index(m2["expr_835_col"])
    meta_835_col: pd.DataFrame = m2["meta_835_col"]
    de_tables: Dict[str, pd.DataFrame] = m2["de_tables"]

    de_979_sat = canonicalize_index(de_tables["gse133979_sat_nao_ajustado"].set_index("gene"))
    de_979_sat_sx = canonicalize_index(de_tables["gse133979_sat_ajustado_sexo"].set_index("gene"))
    de_835_sat_cwls = canonicalize_index(de_tables["gse131835_sat_CWL_vs_CWS_primario"].set_index("gene"))
    de_835_sat_cwsc = canonicalize_index(de_tables["gse131835_sat_CWS_vs_CONTROL_primario"].set_index("gene"))
    de_835_sat_cwlc = canonicalize_index(de_tables["gse131835_sat_CWL_vs_CONTROL_primario"].set_index("gene"))
    de_835_vat_cwls = canonicalize_index(de_tables["gse131835_vat_CWL_vs_CWS_primario"].set_index("gene"))
    de_835_sat_s1 = canonicalize_index(de_tables["gse131835_sat_CWL_vs_CWS_sens_S1_sem_ambiguo"].set_index("gene"))
    de_835_sat_s2 = canonicalize_index(de_tables["gse131835_sat_CWL_vs_CWS_sens_S2_sem_peso88_115"].set_index("gene"))

    common = sorted(set(de_979_sat.index) & set(de_835_sat_cwls.index))

    t979 = de_979_sat.loc[common, "t_mod"].to_numpy(dtype=float)
    t835_cwls = de_835_sat_cwls.loc[common, "t_mod"].to_numpy(dtype=float)
    t835_cwsc = de_835_sat_cwsc.loc[common, "t_mod"].to_numpy(dtype=float)
    t835_cwlc = de_835_sat_cwlc.loc[common, "t_mod"].to_numpy(dtype=float)

    rho_main, p_main_asymp = stats.spearmanr(t979, t835_cwls)
    rho_rival, p_rival_asymp = stats.spearmanr(t979, t835_cwsc)
    rho_cwlc, p_cwlc_asymp = stats.spearmanr(t979, t835_cwlc)

    # Permutacao 1.000x no nivel do doador em cada estudo para H3 e diferenca vs rival H3-R1
    m_sat835 = meta_835_col[meta_835_col["deposito"] == "SAT"].reset_index(drop=True)
    Y979 = sat_979.loc[common, meta_sat_979["title"].tolist()].to_numpy(dtype=float)
    g979 = (meta_sat_979["grupo"] == "PDAC").astype(int).to_numpy()

    Y835 = expr_835_col.loc[common, m_sat835["sample_id"].tolist()].to_numpy(dtype=float)
    g835 = m_sat835["group"].to_numpy()

    def fast_t_2grp(Y: np.ndarray, m1_mask: np.ndarray, m0_mask: np.ndarray) -> np.ndarray:
        n1 = float(m1_mask.sum())
        n0 = float(m0_mask.sum())
        mu1 = Y[:, m1_mask].mean(axis=1)
        mu0 = Y[:, m0_mask].mean(axis=1)
        ss1 = ((Y[:, m1_mask] - mu1[:, None]) ** 2).sum(axis=1)
        ss0 = ((Y[:, m0_mask] - mu0[:, None]) ** 2).sum(axis=1)
        sp2 = (ss1 + ss0) / (n1 + n0 - 2.0)
        return (mu1 - mu0) / np.sqrt(np.maximum(sp2, 1e-12) * (1.0 / n1 + 1.0 / n0))

    obs_diff_rival = float(rho_main - rho_rival)
    null_main = np.empty(1000, dtype=float)
    null_rival = np.empty(1000, dtype=float)
    null_diff = np.empty(1000, dtype=float)

    for b in range(1000):
        pg979 = rng.permutation(g979)
        pg835 = rng.permutation(g835)
        tb979 = fast_t_2grp(Y979, pg979 == 1, pg979 == 0)
        tb_cwls = fast_t_2grp(Y835, pg835 == "CWL", pg835 == "CWS")
        tb_cwsc = fast_t_2grp(Y835, pg835 == "CWS", pg835 == "CONTROL")
        r1, _ = stats.spearmanr(tb979, tb_cwls)
        r2, _ = stats.spearmanr(tb979, tb_cwsc)
        null_main[b] = r1
        null_rival[b] = r2
        null_diff[b] = r1 - r2

    p_perm_main = float((np.sum(np.abs(null_main) >= abs(rho_main)) + 1) / 1001)
    p_perm_rival = float((np.sum(np.abs(null_rival) >= abs(rho_rival)) + 1) / 1001)
    p_perm_diff = float((np.sum(np.abs(null_diff) >= abs(obs_diff_rival)) + 1) / 1001)

    # Concordancia de sinal nos genes com q < 0,10 em pelo menos um estudo
    q979 = de_979_sat.loc[common, "q"].to_numpy(dtype=float)
    q835 = de_835_sat_cwls.loc[common, "q"].to_numpy(dtype=float)
    mask_q010 = (q979 < 0.10) | (q835 < 0.10)
    n_q010_any = int(mask_q010.sum())
    if n_q010_any > 0:
        prop_concord_q010 = float(np.mean(np.sign(t979[mask_q010]) == np.sign(t835_cwls[mask_q010])))
    else:
        prop_concord_q010 = np.nan

    # Sensibilidades H3
    rho_vat, p_vat = stats.spearmanr(t979, de_835_vat_cwls.loc[common, "t_mod"].to_numpy(dtype=float))
    rho_s1, p_s1 = stats.spearmanr(t979, de_835_sat_s1.loc[common, "t_mod"].to_numpy(dtype=float))
    rho_s2, p_s2 = stats.spearmanr(t979, de_835_sat_s2.loc[common, "t_mod"].to_numpy(dtype=float))
    rho_sx, p_sx = stats.spearmanr(de_979_sat_sx.loc[common, "t_mod"].to_numpy(dtype=float), t835_cwls)

    # Ablacao H3-R2: remover painel de infiltrado imune (PTPRC, CD68, CD163, ITGAM, MRC1)
    inf_set = {"PTPRC", "CD68", "CD163", "ITGAM", "MRC1"}
    common_no_inf = [g for g in common if g not in inf_set]
    rho_no_inf, p_no_inf = stats.spearmanr(
        de_979_sat.loc[common_no_inf, "t_mod"].to_numpy(dtype=float),
        de_835_sat_cwls.loc[common_no_inf, "t_mod"].to_numpy(dtype=float),
    )

    # Classificacao exploratoria H3 (criterios pre-definidos de H3)
    if (rho_main > 0) and (p_perm_main < 0.05) and (rho_main >= rho_rival):
        veredito = "SUPORTE_EXPLORATORIO_H3"
    elif (rho_rival > rho_main) and (p_perm_diff < 0.05):
        veredito = "SUPORTE_H3_R1_CONVERGENCIA_EFEITO_TUMORAL"
    elif (rho_main <= 0) or (p_perm_main >= 0.05):
        veredito = "REFUTACAO_EXPLORATORIA_H3"
    else:
        veredito = "INCONCLUSIVO"

    # Avaliacao descritiva de genes de controle positivo humano e destaque das assinaturas
    genes_desc = ["PNPLA2", "LIPE", "MGLL", "ABHD5", "PLIN1", "CCL2", "CD68"] + GENES_DESTAQUE_ASSINATURAS
    desc_rows = []
    for g in genes_desc:
        row = {"gene": g}
        for lbl, tbl, ef_col in [
            ("GSE133979_SAT", de_979_sat, "efeito_deltaVST"),
            ("GSE131835_SAT_CWL_CWS", de_835_sat_cwls, "efeito_deltaLog2"),
            ("GSE131835_SAT_CWS_CTRL", de_835_sat_cwsc, "efeito_deltaLog2"),
            ("GSE131835_VAT_CWL_CWS", de_835_vat_cwls, "efeito_deltaLog2"),
        ]:
            if g in tbl.index:
                r = tbl.loc[g]
                row[f"{lbl}_ef"] = round(float(r[ef_col]), 4)
                row[f"{lbl}_p"] = float(r["p"])
                row[f"{lbl}_q"] = float(r["q"])
            else:
                row[f"{lbl}_ef"] = np.nan
                row[f"{lbl}_p"] = np.nan
                row[f"{lbl}_q"] = np.nan
        desc_rows.append(row)

    # Tabela de candidatos exploratorios (criterios exploratorios pre-definidos)
    # (a) detectavel e aumentado em GSE131835 SAT/VAT CWL vs CWS
    # (b) detectavel e aumentado em GSE133979 SAT/musculo PDAC vs controle
    # (c) convergente: aumentado em SAT nos dois estudos com q < 0,10 em pelo menos um
    de_979_mus = canonicalize_index(de_tables["gse133979_musculo_nao_ajustado"].set_index("gene"))
    assinaturas_set = set(TODOS_GENES_ASSINATURAS)

    convergent_up_sat = set()
    for g in common:
        ef979 = float(de_979_sat.loc[g, "efeito_deltaVST"])
        ef835 = float(de_835_sat_cwls.loc[g, "efeito_deltaLog2"])
        q1 = float(de_979_sat.loc[g, "q"])
        q2 = float(de_835_sat_cwls.loc[g, "q"])
        if ef979 > 0 and ef835 > 0 and (q1 < 0.10 or q2 < 0.10):
            convergent_up_sat.add(g)

    cand_rows = []
    sources = [
        ("GSE131835_CWL_vs_CWS", "SAT", de_835_sat_cwls, "efeito_deltaLog2"),
        ("GSE131835_CWL_vs_CWS", "VAT", de_835_vat_cwls, "efeito_deltaLog2"),
        ("GSE133979_PDAC_vs_CONTROLE", "SAT", de_979_sat, "efeito_deltaVST"),
        ("GSE133979_PDAC_vs_CONTROLE", "MUSCULO", de_979_mus, "efeito_deltaVST"),
    ]
    for est_c, tec, tbl, ef_col in sources:
        sub = tbl[(tbl["detectavel_q010"]) & (tbl[ef_col] > 0)]
        for g, r in sub.iterrows():
            is_conv = (tec == "SAT") and (g in convergent_up_sat)
            obs = "Aumentado e convergente em SAT nos dois estudos" if is_conv else "Aumentado detectavel (q<0,10 e efeito>=0,5) neste estudo/tecido"
            cand_rows.append(
                {
                    "gene": g,
                    "estudo_contraste": est_c,
                    "tecido": tec,
                    "efeito": float(r[ef_col]),
                    "t_mod": float(r["t_mod"]),
                    "p": float(r["p"]),
                    "q": float(r["q"]),
                    "convergente_SAT": bool(is_conv),
                    "classe_acessibilidade": "NAO_ANOTADO",
                    "especificidade_celular": "NAO_ANOTADO",
                    "evidencia_autoantigeno": "NAO_ANOTADO",
                    "no_painel_assinaturas": bool(g in assinaturas_set),
                    "observacoes": obs,
                }
            )

    cand_df = pd.DataFrame(cand_rows)
    if len(cand_df) > 0:
        cand_df = cand_df.sort_values(["convergente_SAT", "q", "p"], ascending=[False, True, True]).reset_index(drop=True)
    else:
        cand_df = pd.DataFrame(
            columns=[
                "gene", "estudo_contraste", "tecido", "efeito", "t_mod", "p", "q",
                "convergente_SAT", "classe_acessibilidade", "especificidade_celular",
                "evidencia_autoantigeno", "no_painel_assinaturas", "observacoes",
            ]
        )
    cand_df.to_csv(CAND_DIR / "candidatos_superficie_secretoma_exploratorio.tsv", sep="\t", index=False)

    scatter_h3 = pd.DataFrame(
        {
            "gene": common,
            "t_979_sat": t979,
            "t_835_sat_cwls": t835_cwls,
            "t_835_sat_cwsc": t835_cwsc,
        }
    )

    res = {
        "veredito": veredito,
        "n_genes_comuns_SAT": len(common),
        "rho_CWL_vs_CWS": float(rho_main),
        "p_assintotico_CWL_vs_CWS": float(p_main_asymp),
        "p_perm_1000x_CWL_vs_CWS": float(p_perm_main),
        "rho_rival_CWS_vs_CONTROL": float(rho_rival),
        "p_assintotico_rival_CWS_vs_CONTROL": float(p_rival_asymp),
        "p_perm_1000x_rival_CWS_vs_CONTROL": float(p_perm_rival),
        "diff_rho_main_minus_rival": obs_diff_rival,
        "p_perm_diff_main_minus_rival": float(p_perm_diff),
        "rho_aux_CWL_vs_CONTROL": float(rho_cwlc),
        "p_assintotico_CWL_vs_CONTROL": float(p_cwlc_asymp),
        "n_genes_q010_qualquer_estudo": n_q010_any,
        "prop_concordancia_sinal_q010": prop_concord_q010,
        "sensibilidades": {
            "GSE131835_VAT_CWL_vs_CWS": {"rho": float(rho_vat), "p": float(p_vat)},
            "S1_sem_perfil_ambiguo": {"rho": float(rho_s1), "p": float(p_s1)},
            "S2_sem_doador_peso88_115": {"rho": float(rho_s2), "p": float(p_s2)},
            "GSE133979_ajustado_sexo": {"rho": float(rho_sx), "p": float(p_sx)},
            "ablacao_sem_infiltrado_imune": {"rho": float(rho_no_inf), "p": float(p_no_inf)},
        },
        "n_candidatos_tabela": int(len(cand_df)),
        "n_candidatos_convergentes_SAT": int(len(convergent_up_sat)),
        "n_candidatos_no_painel_assinaturas": int(cand_df["no_painel_assinaturas"].sum()) if len(cand_df) > 0 else 0,
        "genes_descritivos_assinaturas": desc_rows,
    }
    return res, cand_df, scatter_h3, null_main


def plot_convergencia_h2_h3(
    sc_h2: pd.DataFrame,
    res_h2: Dict[str, object],
    null_h2: np.ndarray,
    sc_h3: pd.DataFrame,
    res_h3: Dict[str, object],
    null_h3: np.ndarray,
    out_path: Path,
) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(11.8, 9.2))

    # H2 scatter
    ax = axes[0, 0]
    ax.scatter(sc_h2["t_musculo"], sc_h2["t_sat"], s=6, alpha=0.35, c="#1F77B4")
    ax.axhline(0, color="gray", linestyle="--", linewidth=0.7)
    ax.axvline(0, color="gray", linestyle="--", linewidth=0.7)
    ax.set_xlabel("t moderada - GSE133979 Musculo (PDAC vs CTRL)")
    ax.set_ylabel("t moderada - GSE133979 SAT (PDAC vs CTRL)")
    ax.set_title(f"H2: Coordenacao Musculo vs SAT (n={len(sc_h2)}, rho={res_h2['rho_spearman_t_mod']:.3f}, p_perm={res_h2['p_perm_doador_1000x']:.4f})", fontsize=9.5, fontweight="bold")
    ax.grid(alpha=0.25)

    # H2 null distribution
    ax = axes[0, 1]
    ax.hist(null_h2, bins=35, color="#AEC7E8", edgecolor="black", alpha=0.8)
    ax.axvline(res_h2["rho_spearman_t_mod"], color="#D62728", linewidth=2.0, label=f"Observado = {res_h2['rho_spearman_t_mod']:.3f}")
    ax.set_xlabel("rho Spearman sob permutacao (1.000x nivel doador)")
    ax.set_ylabel("Frequencia")
    ax.set_title("H2: Distribuicao Nula por Permutacao", fontsize=9.5, fontweight="bold")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.25)

    # H3 scatter
    ax = axes[1, 0]
    ax.scatter(sc_h3["t_979_sat"], sc_h3["t_835_sat_cwls"], s=6, alpha=0.35, c="#2CA02C")
    ax.axhline(0, color="gray", linestyle="--", linewidth=0.7)
    ax.axvline(0, color="gray", linestyle="--", linewidth=0.7)
    ax.set_xlabel("t moderada - GSE133979 SAT (PDAC vs CTRL)")
    ax.set_ylabel("t moderada - GSE131835 SAT (CWL vs CWS)")
    ax.set_title(
        f"H3: Convergencia SAT (n={len(sc_h3)}, rho={res_h3['rho_CWL_vs_CWS']:.3f}, rival CWS-CTRL={res_h3['rho_rival_CWS_vs_CONTROL']:.3f})",
        fontsize=9.5,
        fontweight="bold",
    )
    ax.grid(alpha=0.25)

    # H3 null distribution
    ax = axes[1, 1]
    ax.hist(null_h3, bins=35, color="#98DF8A", edgecolor="black", alpha=0.8)
    ax.axvline(res_h3["rho_CWL_vs_CWS"], color="#D62728", linewidth=2.0, label=f"CWL vs CWS = {res_h3['rho_CWL_vs_CWS']:.3f}")
    ax.axvline(res_h3["rho_rival_CWS_vs_CONTROL"], color="#FF7F0E", linewidth=2.0, linestyle="--", label=f"Rival CWS vs CTRL = {res_h3['rho_rival_CWS_vs_CONTROL']:.3f}")
    ax.set_xlabel("rho Spearman sob permutacao (1.000x)")
    ax.set_ylabel("Frequencia")
    ax.set_title("H3: Distribuicao Nula e Comparacao com Rival", fontsize=9.5, fontweight="bold")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(out_path, dpi=300)
    plt.close(fig)


def run_modulo4(
    m1: Dict[str, object],
    m2: Dict[str, object],
    m3: Dict[str, object],
    seed: int = DEFAULT_SEED,
) -> Dict[str, object]:
    rng = np.random.default_rng(seed + 100)
    res_h1 = eval_H1(m2, m3)
    res_h2, sc_h2, null_h2 = eval_H2(m1, m2, m3, rng)
    res_h3, cand_df, sc_h3, null_h3 = eval_H3_and_candidates(m1, m2, rng)

    plot_convergencia_h2_h3(sc_h2, res_h2, null_h2, sc_h3, res_h3, null_h3, FIG_DIR / "convergencia_h2_h3.png")

    resumo_m4 = {
        "H1": res_h1,
        "H2": res_h2,
        "H3": res_h3,
    }
    save_json(resumo_m4, CAND_DIR / "resumo_modulo4_convergencia.json")
    return {"resumo_m4": resumo_m4, "cand_df": cand_df}
