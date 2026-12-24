"""Modulo 3 - Assinaturas e Vias (14 paineis de assinaturas)."""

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
    DEFAULT_SEED,
    PAINEIS_ASSINATURAS,
    RES_DIR,
    bh_fdr,
    compute_rank_score,
    compute_zscore_matrix,
    gsea_preranked_simple,
    resolve_panel_genes,
    save_json,
)

VIAS_DIR = RES_DIR / "vias"
FIG_DIR = RES_DIR / "figuras"


def build_coverage_table(
    mus: pd.DataFrame,
    sat: pd.DataFrame,
    expr_835: pd.DataFrame,
) -> Tuple[pd.DataFrame, Dict[Tuple[str, str], List[str]]]:
    matrices = {
        "GSE133979_musculo": set(mus.index),
        "GSE133979_SAT": set(sat.index),
        "GSE131835": set(expr_835.index),
    }
    rows = []
    panel_genes_by_mat: Dict[Tuple[str, str], List[str]] = {}
    for p in PAINEIS_ASSINATURAS:
        genes = list(p["genes"])
        for mname, avail in matrices.items():
            found, resolved_map, missing = resolve_panel_genes(genes, avail)
            n_tot = len(genes)
            n_pres = len(found)
            status = "AVALIAVEL" if n_pres >= 3 else "NAO_AVALIAVEL"
            panel_genes_by_mat[(mname, str(p["codigo"]))] = found if n_pres >= 3 else []
            aliases_used = [f"{k}->{v}" for k, v in resolved_map.items() if k != v]
            rows.append(
                {
                    "id_assinatura": p["id"],
                    "codigo": p["codigo"],
                    "assinatura": p["nome"],
                    "bloco": p["bloco"],
                    "matriz": mname,
                    "n_total": n_tot,
                    "n_presentes": n_pres,
                    "cobertura_pct": round(100.0 * n_pres / n_tot, 1),
                    "status": status,
                    "genes_presentes": ",".join(found),
                    "genes_ausentes": ",".join(missing),
                    "aliases_prev_symbol": ",".join(aliases_used),
                }
            )
    cov_df = pd.DataFrame(rows)
    cov_df.to_csv(VIAS_DIR / "cobertura_paineis.tsv", sep="\t", index=False)
    return cov_df, panel_genes_by_mat


def compute_sample_scores(
    expr: pd.DataFrame,
    mname: str,
    panel_genes_by_mat: Dict[Tuple[str, str], List[str]],
) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    zmat = compute_zscore_matrix(expr)
    z_scores = {}
    rank_scores = {}
    for p in PAINEIS_ASSINATURAS:
        cod = str(p["codigo"])
        genes = panel_genes_by_mat[(mname, cod)]
        if len(genes) < 3:
            z_scores[cod] = pd.Series(np.nan, index=expr.columns)
            rank_scores[cod] = pd.Series(np.nan, index=expr.columns)
        else:
            z_scores[cod] = zmat.loc[genes].mean(axis=0)
            rank_scores[cod] = compute_rank_score(expr, genes)
    return pd.DataFrame(z_scores), pd.DataFrame(rank_scores), zmat


def mw_and_perm_test(
    s1: np.ndarray,
    s2: np.ndarray,
    n_perm: int = 1000,
    rng: np.random.Generator | None = None,
) -> Dict[str, float]:
    if rng is None:
        rng = np.random.default_rng(DEFAULT_SEED)
    s1 = np.asarray(s1, dtype=float)
    s2 = np.asarray(s2, dtype=float)
    if np.any(~np.isfinite(s1)) or np.any(~np.isfinite(s2)):
        return {
            "diff_mean": np.nan,
            "diff_median": np.nan,
            "u_stat": np.nan,
            "p_mw": np.nan,
            "p_perm": np.nan,
        }
    u_stat, p_mw = stats.mannwhitneyu(s1, s2, alternative="two-sided")
    obs_diff = float(np.mean(s1) - np.mean(s2))
    obs_med_diff = float(np.median(s1) - np.median(s2))
    pooled = np.concatenate([s1, s2])
    n1 = len(s1)
    count_ext = 0
    for _ in range(n_perm):
        perm = rng.permutation(pooled)
        d = float(np.mean(perm[:n1]) - np.mean(perm[n1:]))
        if abs(d) >= abs(obs_diff) - 1e-12:
            count_ext += 1
    p_perm = float((count_ext + 1) / (n_perm + 1))
    return {
        "diff_mean": obs_diff,
        "diff_median": obs_med_diff,
        "u_stat": float(u_stat),
        "p_mw": float(p_mw),
        "p_perm": p_perm,
    }


def ols_score_covariates(
    y: np.ndarray,
    grp_bin: np.ndarray,
    covars: List[np.ndarray],
) -> Tuple[float, float]:
    """Regressao linear simples do escore de assinatura com covariaveis; retorna (beta_grp, p_grp)."""
    if np.any(~np.isfinite(y)):
        return np.nan, np.nan
    cols = [np.ones(len(y), dtype=float), grp_bin.astype(float)] + [c.astype(float) for c in covars]
    X = np.column_stack(cols)
    df = len(y) - int(np.linalg.matrix_rank(X))
    if df <= 1:
        return np.nan, np.nan
    beta = np.linalg.pinv(X) @ y
    resid = y - X @ beta
    s2 = float(np.sum(resid ** 2) / df)
    cov_b = s2 * np.linalg.pinv(X.T @ X)
    se = float(np.sqrt(max(cov_b[1, 1], 1e-18)))
    t_val = float(beta[1] / se)
    p_val = float(2.0 * stats.t.sf(abs(t_val), df=df))
    return float(beta[1]), p_val


def random_matched_null_p(
    zmat: pd.DataFrame,
    mean_expr: pd.Series,
    genes: List[str],
    idx1: List[str],
    idx2: List[str],
    obs_diff: float,
    n_sets: int = 1000,
    rng: np.random.Generator | None = None,
) -> float:
    """Controle negativo: 1.000 conjuntos aleatorios de mesmo tamanho pareados por decil de expressao media."""
    if rng is None:
        rng = np.random.default_rng(DEFAULT_SEED)
    if len(genes) < 3 or not np.isfinite(obs_diff):
        return np.nan
    deciles = pd.qcut(mean_expr, q=10, labels=False, duplicates="drop")
    bins = {int(b): deciles[deciles == b].index.to_numpy() for b in deciles.unique()}
    target_bins = [int(deciles.loc[g]) for g in genes]
    # Pre-extrair diferenca de z-score medio por gene entre grupos
    diff_per_gene = (zmat[idx1].mean(axis=1) - zmat[idx2].mean(axis=1)).to_dict()
    bin_vals = {b: np.array([diff_per_gene[g] for g in g_arr], dtype=float) for b, g_arr in bins.items()}

    count_ext = 0
    for _ in range(n_sets):
        vals = [float(rng.choice(bin_vals[b])) for b in target_bins]
        if abs(np.mean(vals)) >= abs(obs_diff) - 1e-12:
            count_ext += 1
    return float((count_ext + 1) / (n_sets + 1))


def plot_panel_heatmap(
    zmat: pd.DataFrame,
    sample_order: List[str],
    sample_labels: List[str],
    genes_ordered: List[str],
    title: str,
    out_path: Path,
) -> None:
    sub = zmat.loc[genes_ordered, sample_order].to_numpy(dtype=float)
    fig, ax = plt.subplots(figsize=(max(10, len(sample_order) * 0.24), max(7.5, len(genes_ordered) * 0.19)))
    im = ax.imshow(sub, cmap="RdBu_r", vmin=-2.5, vmax=2.5, aspect="auto")
    ax.set_xticks(range(len(sample_labels)))
    ax.set_xticklabels(sample_labels, rotation=90, fontsize=6.5)
    ax.set_yticks(range(len(genes_ordered)))
    ax.set_yticklabels(genes_ordered, fontsize=6.8)
    ax.set_title(title, fontsize=11, fontweight="bold")
    cbar = fig.colorbar(im, ax=ax, fraction=0.03, pad=0.02)
    cbar.set_label("Z-score por gene")
    fig.tight_layout()
    fig.savefig(out_path, dpi=300)
    plt.close(fig)


def plot_dotplot_vias(test_df: pd.DataFrame, out_path: Path) -> None:
    main_contrasts = [
        "GSE133979_musculo|PDAC_vs_CONTROLE",
        "GSE133979_SAT|PDAC_vs_CONTROLE",
        "GSE131835_SAT|CWL_vs_CWS",
        "GSE131835_VAT|CWL_vs_CWS",
        "GSE131835_SAT|CWL_vs_CONTROL",
        "GSE131835_VAT|CWL_vs_CONTROL",
        "GSE131835_SAT|CWS_vs_CONTROL",
        "GSE131835_VAT|CWS_vs_CONTROL",
    ]
    sub = test_df[test_df["contraste_id"].isin(main_contrasts)].copy()
    codigos = [str(p["codigo"]) for p in PAINEIS_ASSINATURAS]

    fig, ax = plt.subplots(figsize=(11.5, 6.8))
    xs, ys, colors, sizes = [], [], [], []
    for _, row in sub.iterrows():
        if row["status"] != "AVALIAVEL" or not np.isfinite(row["diff_mean"]):
            continue
        xi = main_contrasts.index(row["contraste_id"])
        yi = codigos.index(row["codigo"])
        p = max(float(row["p_mw"]), 1e-6)
        xs.append(xi)
        ys.append(yi)
        colors.append(float(row["diff_mean"]))
        sizes.append(25 + 48 * min(-np.log10(p), 4.0))

    sc = ax.scatter(xs, ys, c=colors, s=sizes, cmap="RdBu_r", vmin=-1.0, vmax=1.0, edgecolors="black", linewidths=0.5)
    # Marcar p_mw < 0.05 com asterisco
    for _, row in sub.iterrows():
        if row["status"] == "AVALIAVEL" and np.isfinite(row["p_mw"]) and row["p_mw"] < 0.05:
            xi = main_contrasts.index(row["contraste_id"])
            yi = codigos.index(row["codigo"])
            ax.text(xi, yi, "*", ha="center", va="center", color="black", fontsize=11, fontweight="bold")

    ax.set_xticks(range(len(main_contrasts)))
    ax.set_xticklabels([c.replace("|", "\n") for c in main_contrasts], fontsize=7.5)
    ax.set_yticks(range(len(codigos)))
    ax.set_yticklabels([f"{p['id']:02d}. {p['nome']}" for p in PAINEIS_ASSINATURAS], fontsize=8)
    ax.set_title("Dotplot das 14 Assinaturas de Vias (cor=delta z-score, tamanho=-log10 p MW, *=p<0,05)", fontsize=10.5, fontweight="bold")
    ax.grid(alpha=0.25, linestyle="--")
    cbar = fig.colorbar(sc, ax=ax, fraction=0.03, pad=0.02)
    cbar.set_label("Diferenca media de z-score")
    fig.tight_layout()
    fig.savefig(out_path, dpi=300)
    plt.close(fig)


def run_modulo3(m1: Dict[str, object], m2: Dict[str, object], seed: int = DEFAULT_SEED) -> Dict[str, object]:
    rng = np.random.default_rng(seed)

    mus: pd.DataFrame = m1["mus"]
    sat: pd.DataFrame = m1["sat"]
    meta_mus: pd.DataFrame = m1["meta_mus"]
    meta_sat: pd.DataFrame = m1["meta_sat"]
    expr_835_col: pd.DataFrame = m2["expr_835_col"]
    meta_835_col: pd.DataFrame = m2["meta_835_col"]
    de_tables: Dict[str, pd.DataFrame] = m2["de_tables"]

    cov_df, panel_genes_by_mat = build_coverage_table(mus, sat, expr_835_col)

    # Escores por matriz
    scores_mus_z, scores_mus_r, zmat_mus = compute_sample_scores(mus, "GSE133979_musculo", panel_genes_by_mat)
    scores_sat_z, scores_sat_r, zmat_sat = compute_sample_scores(sat, "GSE133979_SAT", panel_genes_by_mat)

    # Em GSE131835, z-score dentro de cada deposito para contrastes entre grupos (evita dominar por VAT vs SAT)
    # e z-score na matriz completa para comparacao pareada VAT vs SAT
    scores_835_all_z, scores_835_all_r, zmat_835_all = compute_sample_scores(expr_835_col, "GSE131835", panel_genes_by_mat)
    sat835_cols = meta_835_col[meta_835_col["deposito"] == "SAT"]["sample_id"].tolist()
    vat835_cols = meta_835_col[meta_835_col["deposito"] == "VAT"]["sample_id"].tolist()
    scores_835_sat_z, scores_835_sat_r, zmat_835_sat = compute_sample_scores(expr_835_col[sat835_cols], "GSE131835", panel_genes_by_mat)
    scores_835_vat_z, scores_835_vat_r, zmat_835_vat = compute_sample_scores(expr_835_col[vat835_cols], "GSE131835", panel_genes_by_mat)

    scores_mus_z.to_csv(VIAS_DIR / "escores_z_gse133979_musculo.tsv", sep="\t")
    scores_sat_z.to_csv(VIAS_DIR / "escores_z_gse133979_sat.tsv", sep="\t")
    scores_835_sat_z.to_csv(VIAS_DIR / "escores_z_gse131835_sat.tsv", sep="\t")
    scores_835_vat_z.to_csv(VIAS_DIR / "escores_z_gse131835_vat.tsv", sep="\t")
    scores_835_all_z.to_csv(VIAS_DIR / "escores_z_gse131835_todos.tsv", sep="\t")

    test_rows = []
    enrich_rows = []

    def eval_contrast(
        contraste_id: str,
        mname_cov: str,
        scores_z: pd.DataFrame,
        scores_r: pd.DataFrame,
        zmat: pd.DataFrame,
        expr_sub: pd.DataFrame,
        idx1: List[str],
        idx2: List[str],
        de_key: str,
        cov_arrays: List[np.ndarray],
        infiltrate_cov: np.ndarray | None,
        do_random_null: bool = False,
        sens_s1_idx: Tuple[List[str], List[str]] | None = None,
        sens_s2_idx: Tuple[List[str], List[str]] | None = None,
    ) -> None:
        de_df = de_tables[de_key].set_index("gene")
        t_series = de_df["t_mod"]
        mean_expr = expr_sub.mean(axis=1)
        idx_both = idx1 + idx2
        grp_bin = np.array([1.0] * len(idx1) + [0.0] * len(idx2))

        for p in PAINEIS_ASSINATURAS:
            cod = str(p["codigo"])
            genes = panel_genes_by_mat[(mname_cov, cod)]
            if len(genes) < 3:
                test_rows.append(
                    {
                        "contraste_id": contraste_id,
                        "codigo": cod,
                        "assinatura": p["nome"],
                        "bloco": p["bloco"],
                        "status": "NAO_AVALIAVEL",
                        "n_genes": len(genes),
                        "diff_mean": np.nan,
                        "diff_median": np.nan,
                        "p_mw": np.nan,
                        "p_perm": np.nan,
                        "p_rank_mw": np.nan,
                        "p_null_aleatorio": np.nan,
                        "beta_cov": np.nan,
                        "p_cov": np.nan,
                        "beta_S4_infiltrado": np.nan,
                        "p_S4_infiltrado": np.nan,
                        "diff_S1_sem_ambiguo": np.nan,
                        "p_S1_sem_ambiguo": np.nan,
                        "diff_S2_sem_peso": np.nan,
                        "p_S2_sem_peso": np.nan,
                        "diff_ablacao_sem_top_gene": np.nan,
                        "p_ablacao_sem_top_gene": np.nan,
                        "gene_removido_ablacao": "",
                    }
                )
                enrich_rows.append(
                    {
                        "contraste_id": contraste_id,
                        "codigo": cod,
                        "assinatura": p["nome"],
                        "status": "NAO_AVALIAVEL",
                        "n_genes": len(genes),
                        "mean_t_mod": np.nan,
                        "p_mw_competitivo": np.nan,
                        "gsea_es": np.nan,
                        "gsea_nes": np.nan,
                        "gsea_p_perm": np.nan,
                    }
                )
                continue

            s1 = scores_z.loc[idx1, cod].to_numpy(dtype=float)
            s2 = scores_z.loc[idx2, cod].to_numpy(dtype=float)
            mw_res = mw_and_perm_test(s1, s2, n_perm=1000, rng=rng)

            # Rank-based sensitivity
            r1 = scores_r.loc[idx1, cod].to_numpy(dtype=float)
            r2 = scores_r.loc[idx2, cod].to_numpy(dtype=float)
            _, p_rank = stats.mannwhitneyu(r1, r2, alternative="two-sided")

            p_rand = (
                random_matched_null_p(zmat, mean_expr, genes, idx1, idx2, mw_res["diff_mean"], n_sets=1000, rng=rng)
                if do_random_null
                else np.nan
            )

            # Ajuste por covariaveis
            y_all = scores_z.loc[idx_both, cod].to_numpy(dtype=float)
            beta_cov, p_cov = ols_score_covariates(y_all, grp_bin, cov_arrays) if cov_arrays else (np.nan, np.nan)

            # Sensibilidade S4: ajuste por infiltrado imune (exceto na propria S12)
            if infiltrate_cov is not None and cod != "S12_infiltrado_imune":
                beta_s4, p_s4 = ols_score_covariates(y_all, grp_bin, [infiltrate_cov])
            else:
                beta_s4, p_s4 = np.nan, np.nan

            # Sensibilidades S1 e S2
            if sens_s1_idx is not None:
                a1, a2 = sens_s1_idx
                v1 = scores_z.loc[a1, cod].to_numpy(dtype=float)
                v2 = scores_z.loc[a2, cod].to_numpy(dtype=float)
                d_s1 = float(np.mean(v1) - np.mean(v2))
                _, p_s1 = stats.mannwhitneyu(v1, v2, alternative="two-sided")
            else:
                d_s1, p_s1 = np.nan, np.nan

            if sens_s2_idx is not None:
                b1, b2 = sens_s2_idx
                v1 = scores_z.loc[b1, cod].to_numpy(dtype=float)
                v2 = scores_z.loc[b2, cod].to_numpy(dtype=float)
                d_s2 = float(np.mean(v1) - np.mean(v2))
                _, p_s2 = stats.mannwhitneyu(v1, v2, alternative="two-sided")
            else:
                d_s2, p_s2 = np.nan, np.nan

            # Ablacao: remover gene de maior |t_mod|
            genes_in_de = [g for g in genes if g in t_series.index]
            if len(genes_in_de) >= 4:
                top_g = max(genes_in_de, key=lambda g: abs(float(t_series.loc[g])))
                rem_g = [g for g in genes if g != top_g]
                sc_abl = zmat.loc[rem_g].mean(axis=0)
                ab1 = sc_abl.loc[idx1].to_numpy(dtype=float)
                ab2 = sc_abl.loc[idx2].to_numpy(dtype=float)
                d_abl = float(np.mean(ab1) - np.mean(ab2))
                _, p_abl = stats.mannwhitneyu(ab1, ab2, alternative="two-sided")
            else:
                top_g, d_abl, p_abl = "", np.nan, np.nan

            test_rows.append(
                {
                    "contraste_id": contraste_id,
                    "codigo": cod,
                    "assinatura": p["nome"],
                    "bloco": p["bloco"],
                    "status": "AVALIAVEL",
                    "n_genes": len(genes),
                    "diff_mean": mw_res["diff_mean"],
                    "diff_median": mw_res["diff_median"],
                    "p_mw": mw_res["p_mw"],
                    "p_perm": mw_res["p_perm"],
                    "p_rank_mw": float(p_rank),
                    "p_null_aleatorio": p_rand,
                    "beta_cov": beta_cov,
                    "p_cov": p_cov,
                    "beta_S4_infiltrado": beta_s4,
                    "p_S4_infiltrado": p_s4,
                    "diff_S1_sem_ambiguo": d_s1,
                    "p_S1_sem_ambiguo": float(p_s1) if np.isfinite(p_s1) else np.nan,
                    "diff_S2_sem_peso": d_s2,
                    "p_S2_sem_peso": float(p_s2) if np.isfinite(p_s2) else np.nan,
                    "diff_ablacao_sem_top_gene": d_abl,
                    "p_ablacao_sem_top_gene": float(p_abl) if np.isfinite(p_abl) else np.nan,
                    "gene_removido_ablacao": top_g,
                }
            )

            # Enriquecimento competitivo + GSEA pre-ranqueado
            in_t = t_series.loc[genes_in_de].to_numpy(dtype=float)
            out_t = t_series.drop(index=genes_in_de).to_numpy(dtype=float)
            _, p_comp = stats.mannwhitneyu(in_t, out_t, alternative="two-sided")
            gsea_res = gsea_preranked_simple(t_series, genes_in_de, n_perm=1000, rng=rng)
            enrich_rows.append(
                {
                    "contraste_id": contraste_id,
                    "codigo": cod,
                    "assinatura": p["nome"],
                    "status": "AVALIAVEL",
                    "n_genes": len(genes_in_de),
                    "mean_t_mod": float(np.mean(in_t)),
                    "p_mw_competitivo": float(p_comp),
                    "gsea_es": gsea_res["es"],
                    "gsea_nes": gsea_res["nes"],
                    "gsea_p_perm": gsea_res["p_perm"],
                }
            )

    # 1. GSE133979 musculo e SAT
    for tecido, mname_cov, expr_t, meta_t, sc_z, sc_r, zm, de_k in [
        ("musculo", "GSE133979_musculo", mus, meta_mus, scores_mus_z, scores_mus_r, zmat_mus, "gse133979_musculo_nao_ajustado"),
        ("SAT", "GSE133979_SAT", sat, meta_sat, scores_sat_z, scores_sat_r, zmat_sat, "gse133979_sat_nao_ajustado"),
    ]:
        idx1 = meta_t[meta_t["grupo"] == "PDAC"]["title"].tolist()
        idx2 = meta_t[meta_t["grupo"] == "CONTROLE"]["title"].tolist()
        m_ord = meta_t.set_index("title").loc[idx1 + idx2]
        sex_arr = (m_ord["sexo"] == "M").astype(float).to_numpy()
        inf_arr = sc_z.loc[idx1 + idx2, "S12_infiltrado_imune"].to_numpy(dtype=float)
        eval_contrast(
            f"GSE133979_{tecido}|PDAC_vs_CONTROLE",
            mname_cov,
            sc_z,
            sc_r,
            zm,
            expr_t,
            idx1,
            idx2,
            de_k,
            [sex_arr],
            inf_arr,
            do_random_null=True,
        )

    # 2. GSE131835 SAT e VAT (3 contrastes cada)
    for dep, sc_z, sc_r, zm in [
        ("SAT", scores_835_sat_z, scores_835_sat_r, zmat_835_sat),
        ("VAT", scores_835_vat_z, scores_835_vat_r, zmat_835_vat),
    ]:
        m_dep = meta_835_col[meta_835_col["deposito"] == dep].copy()
        e_dep = expr_835_col[m_dep["sample_id"].tolist()]
        for cname, g1, g2 in [
            ("CWL_vs_CWS", "CWL", "CWS"),
            ("CWL_vs_CONTROL", "CWL", "CONTROL"),
            ("CWS_vs_CONTROL", "CWS", "CONTROL"),
        ]:
            idx1 = m_dep[m_dep["group"] == g1]["sample_id"].tolist()
            idx2 = m_dep[m_dep["group"] == g2]["sample_id"].tolist()
            m_ord = m_dep.set_index("sample_id").loc[idx1 + idx2]
            age_arr = m_ord["age"].to_numpy(dtype=float)
            age_arr = age_arr - np.mean(age_arr)
            sex_arr = (m_ord["sex"] == "M").astype(float).to_numpy()
            inf_arr = sc_z.loc[idx1 + idx2, "S12_infiltrado_imune"].to_numpy(dtype=float)

            s1_idx = None
            s2_idx = None
            if cname == "CWL_vs_CWS":
                s1_idx = (
                    m_dep[(m_dep["group"] == "CWL") & (~m_dep["perfil_ambiguo_4arrays"])]["sample_id"].tolist(),
                    m_dep[(m_dep["group"] == "CWS") & (~m_dep["perfil_ambiguo_4arrays"])]["sample_id"].tolist(),
                )
                s2_idx = (
                    m_dep[(m_dep["group"] == "CWL") & (~m_dep["peso_divergente_88_115"])]["sample_id"].tolist(),
                    m_dep[(m_dep["group"] == "CWS") & (~m_dep["peso_divergente_88_115"])]["sample_id"].tolist(),
                )

            eval_contrast(
                f"GSE131835_{dep}|{cname}",
                "GSE131835",
                sc_z,
                sc_r,
                zm,
                e_dep,
                idx1,
                idx2,
                f"gse131835_{dep.lower()}_{cname}_primario",
                [age_arr, sex_arr],
                inf_arr,
                do_random_null=(cname == "CWL_vs_CWS"),
                sens_s1_idx=s1_idx,
                sens_s2_idx=s2_idx,
            )

    # 3. GSE131835 pareado VAT vs SAT (Wilcoxon) + interacao grupo x deposito (CWL vs CWS)
    paired_rows = []
    donors = sorted(meta_835_col["donor_id"].unique())
    d_grp = {did: meta_835_col.loc[meta_835_col["donor_id"] == did, "group"].iloc[0] for did in donors}
    for p in PAINEIS_ASSINATURAS:
        cod = str(p["codigo"])
        v_vals = np.array([scores_835_all_z.loc[f"{d}_VAT", cod] for d in donors], dtype=float)
        s_vals = np.array([scores_835_all_z.loc[f"{d}_SAT", cod] for d in donors], dtype=float)
        diffs = v_vals - s_vals
        if np.any(~np.isfinite(diffs)):
            continue
        w_stat, p_wilc = stats.wilcoxon(diffs, alternative="two-sided")
        # Interacao CWL vs CWS sobre diff = VAT - SAT
        d_cwl = diffs[[d_grp[d] == "CWL" for d in donors]]
        d_cws = diffs[[d_grp[d] == "CWS" for d in donors]]
        _, p_int_mw = stats.mannwhitneyu(d_cwl, d_cws, alternative="two-sided")
        paired_rows.append(
            {
                "codigo": cod,
                "assinatura": p["nome"],
                "diff_VAT_minus_SAT_mean": float(np.mean(diffs)),
                "wilcoxon_stat": float(w_stat),
                "p_wilcoxon": float(p_wilc),
                "interacao_CWL_minus_CWS_diff": float(np.mean(d_cwl) - np.mean(d_cws)),
                "p_interacao_mw": float(p_int_mw),
            }
        )
    paired_df = pd.DataFrame(paired_rows)
    paired_df["q_wilcoxon"] = bh_fdr(paired_df["p_wilcoxon"].to_numpy())
    paired_df["q_interacao"] = bh_fdr(paired_df["p_interacao_mw"].to_numpy())
    paired_df.to_csv(VIAS_DIR / "testes_vias_vat_vs_sat_e_interacao.tsv", sep="\t", index=False)

    test_df = pd.DataFrame(test_rows)
    test_df["q_mw_bh"] = bh_fdr(test_df["p_mw"].to_numpy())
    test_df["q_perm_bh"] = bh_fdr(test_df["p_perm"].to_numpy())
    test_df.to_csv(VIAS_DIR / "testes_escores_vias.tsv", sep="\t", index=False)

    enrich_df = pd.DataFrame(enrich_rows)
    enrich_df["q_mw_competitivo"] = bh_fdr(enrich_df["p_mw_competitivo"].to_numpy())
    enrich_df["q_gsea_perm"] = bh_fdr(enrich_df["gsea_p_perm"].to_numpy())
    enrich_df.to_csv(VIAS_DIR / "enriquecimento_competitivo_gsea.tsv", sep="\t", index=False)

    # Figuras: heatmaps dos genes do painel presentes em cada matriz + dotplot
    def ordered_panel_genes(mname: str) -> List[str]:
        seen = set()
        out = []
        for p in PAINEIS_ASSINATURAS:
            for g in panel_genes_by_mat[(mname, str(p["codigo"]))]:
                if g not in seen:
                    seen.add(g)
                    out.append(g)
        return out

    # GSE133979 musculo heatmap
    m_ord_mus = meta_mus.sort_values(["grupo", "sexo", "title"])
    plot_panel_heatmap(
        zmat_mus,
        m_ord_mus["title"].tolist(),
        [f"{t} ({g[0]})" for t, g in zip(m_ord_mus["title"], m_ord_mus["grupo"])],
        ordered_panel_genes("GSE133979_musculo"),
        "Heatmap Z-scores dos Genes das Assinaturas - GSE133979 Musculo",
        FIG_DIR / "vias_heatmap_gse133979_musculo.png",
    )

    m_ord_sat = meta_sat.sort_values(["grupo", "sexo", "title"])
    plot_panel_heatmap(
        zmat_sat,
        m_ord_sat["title"].tolist(),
        [f"{t} ({g[0]})" for t, g in zip(m_ord_sat["title"], m_ord_sat["grupo"])],
        ordered_panel_genes("GSE133979_SAT"),
        "Heatmap Z-scores dos Genes das Assinaturas - GSE133979 SAT",
        FIG_DIR / "vias_heatmap_gse133979_sat.png",
    )

    m_ord_835 = meta_835_col.sort_values(["deposito", "group", "donor_id"])
    plot_panel_heatmap(
        zmat_835_all,
        m_ord_835["sample_id"].tolist(),
        [f"{d}|{g}|{dep}" for d, g, dep in zip(m_ord_835["donor_id"], m_ord_835["group"], m_ord_835["deposito"])],
        ordered_panel_genes("GSE131835"),
        "Heatmap Z-scores dos Genes das Assinaturas - GSE131835 (SAT e VAT)",
        FIG_DIR / "vias_heatmap_gse131835.png",
    )

    plot_dotplot_vias(test_df, FIG_DIR / "vias_dotplot.png")

    resumo_m3 = {
        "n_paineis_nao_avaliaveis": cov_df[cov_df["status"] == "NAO_AVALIAVEL"][
            ["matriz", "codigo", "assinatura", "n_presentes", "n_total"]
        ].to_dict(orient="records"),
        "vias_p_mw_lt_005": test_df[test_df["p_mw"] < 0.05][
            ["contraste_id", "codigo", "assinatura", "diff_mean", "p_mw", "p_perm", "q_mw_bh", "p_cov", "p_S4_infiltrado"]
        ].to_dict(orient="records"),
        "vat_vs_sat_significativas_q005": paired_df[paired_df["q_wilcoxon"] < 0.05][
            ["codigo", "assinatura", "diff_VAT_minus_SAT_mean", "p_wilcoxon", "q_wilcoxon"]
        ].to_dict(orient="records"),
        "interacao_deposito_p005": paired_df[paired_df["p_interacao_mw"] < 0.05][
            ["codigo", "assinatura", "interacao_CWL_minus_CWS_diff", "p_interacao_mw", "q_interacao"]
        ].to_dict(orient="records"),
    }
    save_json(resumo_m3, VIAS_DIR / "resumo_modulo3_vias.json")

    return {
        "cov_df": cov_df,
        "test_df": test_df,
        "enrich_df": enrich_df,
        "paired_df": paired_df,
        "scores_mus_z": scores_mus_z,
        "scores_sat_z": scores_sat_z,
        "scores_835_sat_z": scores_835_sat_z,
        "scores_835_vat_z": scores_835_vat_z,
        "resumo_m3": resumo_m3,
    }
