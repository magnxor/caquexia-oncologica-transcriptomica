"""Modulo 1 - QC, integridade SHA-256, distribuicoes, correlacao, PCA e associacoes com covariaveis."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Dict, List, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from scipy.cluster.hierarchy import leaves_list, linkage
from scipy.spatial.distance import squareform

from piloto_utils import ROOT, RAW_DIR, RES_DIR, bh_fdr, save_json, sha256_file

FIG_DIR = RES_DIR / "figuras"
QC_DIR = RES_DIR / "qc"


def check_sha256_manifest() -> List[Dict[str, object]]:
    manifest_path = RAW_DIR / "manifesto_piloto.json"
    with open(manifest_path, "r", encoding="utf-8") as f:
        manifest = json.load(f)

    rows = []
    # manifesto_piloto.json pode ser lista ou dict com chave "arquivos"
    items = manifest["arquivos"] if isinstance(manifest, dict) and "arquivos" in manifest else manifest
    for item in items:
        p = Path(item.get("arquivo_local") or item["arquivo"])
        if not p.is_absolute():
            p = ROOT / p
        calc = sha256_file(p)
        expected = item["sha256"]
        ok = calc == expected
        rows.append(
            {
                "dataset": item.get("dataset", ""),
                "arquivo": p.relative_to(RAW_DIR.parent.parent).as_posix() if p.is_relative_to(RAW_DIR.parent.parent) else str(p),
                "bytes": p.stat().st_size,
                "sha256_esperado": expected,
                "sha256_calculado": calc,
                "confere": ok,
            }
        )
        if not ok:
            raise ValueError(f"SHA-256 divergente para {p}: {calc} != {expected}")
    return rows


def check_matrix_integrity(expr: pd.DataFrame, name: str, expected_shape: Tuple[int, int]) -> Tuple[pd.DataFrame, Dict[str, object]]:
    vals = expr.to_numpy(dtype=float)
    n_na = int(np.isnan(vals).sum())
    n_inf = int(np.isinf(vals).sum())
    n_dup_idx = int(expr.index.duplicated().sum())
    variances = np.var(vals, axis=1, ddof=1)
    n_zero_var = int((variances <= 1e-12).sum())

    assert expr.shape == expected_shape, f"{name}: esperado {expected_shape}, obtido {expr.shape}"
    assert n_na == 0 and n_inf == 0, f"{name}: encontrados NA={n_na}, Inf={n_inf}"
    assert n_dup_idx == 0, f"{name}: encontrados {n_dup_idx} identificadores duplicados"

    expr_clean = expr.loc[variances > 1e-12].copy()
    info = {
        "matriz": name,
        "n_genes_inicial": int(expr.shape[0]),
        "n_amostras": int(expr.shape[1]),
        "n_na": n_na,
        "n_inf": n_inf,
        "n_duplicatas_id": n_dup_idx,
        "n_variancia_zero_removidos": n_zero_var,
        "n_genes_apos_filtro_var0": int(expr_clean.shape[0]),
        "min": float(np.min(vals)),
        "p05": float(np.percentile(vals, 5)),
        "mediana": float(np.median(vals)),
        "p95": float(np.percentile(vals, 95)),
        "max": float(np.max(vals)),
    }
    return expr_clean, info


def plot_distributions(expr: pd.DataFrame, labels: List[str], colors: List[str], title: str, out_path: Path) -> None:
    fig, ax = plt.subplots(figsize=(max(10, len(labels) * 0.28), 5.2))
    data = [expr[col].to_numpy(dtype=float) for col in expr.columns]
    bp = ax.boxplot(data, patch_artist=True, showfliers=False, widths=0.65)
    for patch, c in zip(bp["boxes"], colors):
        patch.set_facecolor(c)
        patch.set_alpha(0.75)
    for med in bp["medians"]:
        med.set_color("black")
        med.set_linewidth(1.1)
    ax.set_xticks(range(1, len(labels) + 1))
    ax.set_xticklabels(labels, rotation=90, fontsize=7)
    ax.set_ylabel("Nivel de expressao (escala original da matriz)")
    ax.set_title(title, fontsize=11, fontweight="bold")
    ax.grid(axis="y", alpha=0.3, linestyle="--")
    fig.tight_layout()
    fig.savefig(out_path, dpi=300)
    plt.close(fig)


def plot_corr_heatmap(expr: pd.DataFrame, sample_labels: List[str], title: str, out_path: Path) -> np.ndarray:
    corr = expr.corr(method="spearman").to_numpy(dtype=float)
    dist = np.clip(1.0 - corr, 0.0, 2.0)
    np.fill_diagonal(dist, 0.0)
    Z = linkage(squareform(dist, checks=False), method="average")
    order = leaves_list(Z)

    corr_ord = corr[np.ix_(order, order)]
    labels_ord = [sample_labels[i] for i in order]

    fig, ax = plt.subplots(figsize=(9.5, 8.5))
    vmin = max(0.5, float(np.percentile(corr_ord, 2)))
    im = ax.imshow(corr_ord, cmap="viridis", vmin=vmin, vmax=1.0, aspect="auto")
    ax.set_xticks(range(len(labels_ord)))
    ax.set_yticks(range(len(labels_ord)))
    ax.set_xticklabels(labels_ord, rotation=90, fontsize=6.5)
    ax.set_yticklabels(labels_ord, fontsize=6.5)
    ax.set_title(title, fontsize=11, fontweight="bold")
    cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    cbar.set_label("Correlacao de Spearman")
    fig.tight_layout()
    fig.savefig(out_path, dpi=300)
    plt.close(fig)
    return order


def run_pca_top_var(expr: pd.DataFrame, n_top: int = 2000, n_pcs: int = 5) -> Tuple[pd.DataFrame, np.ndarray]:
    vals = expr.to_numpy(dtype=float)
    var = np.var(vals, axis=1, ddof=1)
    top_idx = np.argsort(var)[::-1][: min(n_top, len(var))]
    X = vals[top_idx, :].T  # (n_samples, n_top)
    X_centered = X - np.mean(X, axis=0, keepdims=True)
    U, S, _ = np.linalg.svd(X_centered, full_matrices=False)
    scores = U[:, :n_pcs] * S[:n_pcs]
    var_exp = (S ** 2) / np.sum(S ** 2)
    pcs = pd.DataFrame(scores, index=expr.columns, columns=[f"PC{i+1}" for i in range(n_pcs)])
    return pcs, var_exp[:n_pcs]


def test_pc_covariates(
    pcs: pd.DataFrame,
    meta: pd.DataFrame,
    cat_cols: List[str],
    num_cols: List[str],
    matrix_name: str,
) -> pd.DataFrame:
    rows = []
    for pc in pcs.columns:
        y = pcs[pc].to_numpy(dtype=float)
        for col in cat_cols:
            vals = meta[col].astype(str).to_numpy()
            groups = [y[vals == g] for g in sorted(set(vals)) if np.sum(vals == g) > 0]
            if len(groups) < 2:
                continue
            f_stat, p_anova = stats.f_oneway(*groups)
            kw_stat, p_kw = stats.kruskal(*groups)
            rows.append(
                {
                    "matriz": matrix_name,
                    "pc": pc,
                    "covariavel": col,
                    "tipo": "categorica",
                    "teste": "Kruskal-Wallis (e ANOVA F)",
                    "estatistica": float(kw_stat),
                    "estatistica_aux_F": float(f_stat),
                    "p": float(p_kw),
                    "p_anova": float(p_anova),
                    "n": int(len(y)),
                }
            )
        for col in num_cols:
            x = pd.to_numeric(meta[col], errors="coerce").to_numpy(dtype=float)
            valid = np.isfinite(x) & np.isfinite(y)
            if int(valid.sum()) < 4 or np.std(x[valid]) <= 1e-12:
                continue
            rho, p_sp = stats.spearmanr(x[valid], y[valid])
            rows.append(
                {
                    "matriz": matrix_name,
                    "pc": pc,
                    "covariavel": col,
                    "tipo": "continua",
                    "teste": "Spearman",
                    "estatistica": float(rho),
                    "estatistica_aux_F": np.nan,
                    "p": float(p_sp),
                    "p_anova": np.nan,
                    "n": int(valid.sum()),
                }
            )
    df = pd.DataFrame(rows)
    if len(df) > 0:
        df["q_bh"] = bh_fdr(df["p"].to_numpy())
    return df


def plot_pca_gse133979(
    pcs: pd.DataFrame,
    var_exp: np.ndarray,
    meta: pd.DataFrame,
    title: str,
    out_path: Path,
) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.8))
    group_colors = {"PDAC": "#D62728", "CONTROLE": "#1F77B4"}
    sex_markers = {"M": "o", "F": "^"}

    for ax, (px, py, ix, iy) in zip(axes, [("PC1", "PC2", 0, 1), ("PC3", "PC4", 2, 3)]):
        for grp in ["CONTROLE", "PDAC"]:
            for sx in ["M", "F"]:
                sub = meta[(meta["grupo"] == grp) & (meta["sexo"] == sx)]
                if len(sub) == 0:
                    continue
                idx = sub["title"].tolist()
                ax.scatter(
                    pcs.loc[idx, px],
                    pcs.loc[idx, py],
                    c=group_colors[grp],
                    marker=sex_markers[sx],
                    s=55,
                    alpha=0.85,
                    edgecolors="black",
                    linewidths=0.4,
                    label=f"{grp} ({sx}, n={len(sub)})",
                )
        ax.set_xlabel(f"{px} ({var_exp[ix]*100:.1f}%)")
        ax.set_ylabel(f"{py} ({var_exp[iy]*100:.1f}%)")
        ax.grid(alpha=0.3, linestyle="--")
        ax.legend(fontsize=8, frameon=True)

    fig.suptitle(title, fontsize=12, fontweight="bold")
    fig.tight_layout()
    fig.savefig(out_path, dpi=300)
    plt.close(fig)


def plot_pca_gse131835(
    pcs: pd.DataFrame,
    var_exp: np.ndarray,
    meta: pd.DataFrame,
    out_path: Path,
) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 5.2))
    group_colors = {"CWL": "#D62728", "CWS": "#FF7F0E", "CONTROL": "#1F77B4"}
    dep_markers = {"VAT": "o", "SAT": "s"}

    for ax, (px, py, ix, iy) in zip(axes, [("PC1", "PC2", 0, 1), ("PC3", "PC4", 2, 3)]):
        for grp in ["CONTROL", "CWS", "CWL"]:
            for dep in ["VAT", "SAT"]:
                sub = meta[(meta["group"] == grp) & (meta["deposito"] == dep)]
                idx = sub["gsm"].tolist()
                ax.scatter(
                    pcs.loc[idx, px],
                    pcs.loc[idx, py],
                    c=group_colors[grp],
                    marker=dep_markers[dep],
                    s=60,
                    alpha=0.85,
                    edgecolors="black",
                    linewidths=0.45,
                    label=f"{grp} - {dep} (n={len(sub)})",
                )
        # Destacar perfil ambiguo e doador 88/115 kg
        amb = meta[meta["perfil_ambiguo_4arrays"]]
        ax.scatter(
            pcs.loc[amb["gsm"], px],
            pcs.loc[amb["gsm"], py],
            facecolors="none",
            edgecolors="purple",
            s=140,
            linewidths=1.8,
            label="Perfil ambiguo (4 arrays)",
        )
        wdiv = meta[meta["peso_divergente_88_115"]]
        ax.scatter(
            pcs.loc[wdiv["gsm"], px],
            pcs.loc[wdiv["gsm"], py],
            facecolors="none",
            edgecolors="green",
            s=140,
            linewidths=1.8,
            linestyles="--",
            label="Doador peso 88/115 kg",
        )
        ax.set_xlabel(f"{px} ({var_exp[ix]*100:.1f}%)")
        ax.set_ylabel(f"{py} ({var_exp[iy]*100:.1f}%)")
        ax.grid(alpha=0.3, linestyle="--")

    axes[0].legend(fontsize=7.2, loc="best", frameon=True, ncol=2)
    fig.suptitle(
        "PCA GSE131835 (Top 2.000 genes variaveis) - Separacao VAT vs SAT (Controle Positivo) e Grupos",
        fontsize=11.5,
        fontweight="bold",
    )
    fig.tight_layout()
    fig.savefig(out_path, dpi=300)
    plt.close(fig)


def plot_pca_associations_summary(assoc_all: pd.DataFrame, out_path: Path) -> None:
    df = assoc_all.copy()
    df["neg_log10_p"] = -np.log10(np.clip(df["p"].to_numpy(dtype=float), 1e-30, 1.0))
    df["row_label"] = df["matriz"] + " | " + df["covariavel"]
    piv = df.pivot_table(index="row_label", columns="pc", values="neg_log10_p", aggfunc="first")
    piv = piv[[c for c in ["PC1", "PC2", "PC3", "PC4", "PC5"] if c in piv.columns]]

    fig, ax = plt.subplots(figsize=(7.8, max(4.5, 0.42 * len(piv))))
    im = ax.imshow(piv.to_numpy(dtype=float), cmap="YlOrRd", aspect="auto", vmin=0, vmax=max(5.0, float(np.nanmax(piv.to_numpy()))))
    ax.set_xticks(range(len(piv.columns)))
    ax.set_xticklabels(piv.columns)
    ax.set_yticks(range(len(piv.index)))
    ax.set_yticklabels(piv.index, fontsize=8.5)
    for i in range(len(piv.index)):
        for j in range(len(piv.columns)):
            val = piv.iloc[i, j]
            if np.isfinite(val):
                ax.text(j, i, f"{val:.1f}", ha="center", va="center", fontsize=7.5, color="black" if val < 3.5 else "white")
    cbar = fig.colorbar(im, ax=ax)
    cbar.set_label("-log10(p) de associacao")
    ax.set_title("Associacao PC1-PC5 vs Covariaveis (-log10 p)", fontsize=11, fontweight="bold")
    fig.tight_layout()
    fig.savefig(out_path, dpi=300)
    plt.close(fig)


def run_modulo1(m0: Dict[str, object]) -> Dict[str, object]:
    sha_rows = check_sha256_manifest()

    mus_raw: pd.DataFrame = m0["gse133979_mus"]
    sat_raw: pd.DataFrame = m0["gse133979_sat"]
    meta_979: pd.DataFrame = m0["gse133979_meta"]
    expr_835_raw: pd.DataFrame = m0["gse131835_expr"]
    meta_835: pd.DataFrame = m0["gse131835_meta"]

    mus, info_mus = check_matrix_integrity(mus_raw, "GSE133979_musculo", (14175, 34))
    sat, info_sat = check_matrix_integrity(sat_raw, "GSE133979_SAT", (12908, 34))
    expr_835, info_835 = check_matrix_integrity(expr_835_raw, "GSE131835_VAT_SAT", (17710, 48))

    meta_mus = meta_979[meta_979["tecido"] == "MUSCULO"].set_index("title").reindex(mus.columns).rename_axis("title").reset_index()
    meta_sat = meta_979[meta_979["tecido"] == "SAT"].set_index("title").reindex(sat.columns).rename_axis("title").reset_index()
    meta_835 = meta_835.set_index("gsm").reindex(expr_835.columns).rename_axis("gsm").reset_index()

    # Boxplots
    c979_mus = ["#D62728" if g == "PDAC" else "#1F77B4" for g in meta_mus["grupo"]]
    plot_distributions(
        mus,
        [f"{t} ({g[0]})" for t, g in zip(meta_mus["title"], meta_mus["grupo"])],
        c979_mus,
        "Distribuicao de Expressao - GSE133979 Musculo (VST; vermelho=PDAC, azul=CONTROLE)",
        FIG_DIR / "qc_dist_gse133979_musculo.png",
    )

    c979_sat = ["#D62728" if g == "PDAC" else "#1F77B4" for g in meta_sat["grupo"]]
    plot_distributions(
        sat,
        [f"{t} ({g[0]})" for t, g in zip(meta_sat["title"], meta_sat["grupo"])],
        c979_sat,
        "Distribuicao de Expressao - GSE133979 SAT (VST; vermelho=PDAC, azul=CONTROLE)",
        FIG_DIR / "qc_dist_gse133979_sat.png",
    )

    cmap_835 = {"CWL": "#D62728", "CWS": "#FF7F0E", "CONTROL": "#1F77B4"}
    plot_distributions(
        expr_835,
        [f"{t} ({d})" for t, d in zip(meta_835["title"], meta_835["deposito"])],
        [cmap_835[g] for g in meta_835["group"]],
        "Distribuicao de Expressao - GSE131835 VAT/SAT (SCAN; verm=CWL, lar=CWS, azul=CTRL)",
        FIG_DIR / "qc_dist_gse131835.png",
    )

    # Correlacao amostra-amostra + clustering hierarquico
    plot_corr_heatmap(
        mus,
        [f"{t}|{g}" for t, g in zip(meta_mus["title"], meta_mus["grupo"])],
        "Correlacao Spearman Amostra-Amostra - GSE133979 Musculo",
        FIG_DIR / "qc_corr_gse133979_musculo.png",
    )
    plot_corr_heatmap(
        sat,
        [f"{t}|{g}" for t, g in zip(meta_sat["title"], meta_sat["grupo"])],
        "Correlacao Spearman Amostra-Amostra - GSE133979 SAT",
        FIG_DIR / "qc_corr_gse133979_sat.png",
    )
    order_835 = plot_corr_heatmap(
        expr_835,
        [f"{t}|{d}|{g}" for t, d, g in zip(meta_835["title"], meta_835["deposito"], meta_835["group"])],
        "Correlacao Spearman Amostra-Amostra - GSE131835 (VAT vs SAT)",
        FIG_DIR / "qc_corr_gse131835.png",
    )

    # Checar segregacao de deposito no clustering (2 clusters hierarquicos)
    corr_835 = expr_835.corr(method="spearman").to_numpy(dtype=float)
    from scipy.cluster.hierarchy import fcluster
    dist_835 = np.clip(1.0 - corr_835, 0.0, 2.0)
    np.fill_diagonal(dist_835, 0.0)
    Z_835 = linkage(squareform(dist_835, checks=False), method="average")
    cl2 = fcluster(Z_835, t=2, criterion="maxclust")
    ct_dep = pd.crosstab(meta_835["deposito"], cl2)

    # PCA
    pcs_mus, var_mus = run_pca_top_var(mus)
    pcs_sat, var_sat = run_pca_top_var(sat)
    pcs_835, var_835 = run_pca_top_var(expr_835)

    plot_pca_gse133979(
        pcs_mus, var_mus, meta_mus,
        "PCA GSE133979 Musculo Reto Abdominal (Top 2.000 genes variaveis)",
        FIG_DIR / "pca_gse133979_musculo.png",
    )
    plot_pca_gse133979(
        pcs_sat, var_sat, meta_sat,
        "PCA GSE133979 Tecido Adiposo Subcutaneo - SAT (Top 2.000 genes variaveis)",
        FIG_DIR / "pca_gse133979_sat.png",
    )
    plot_pca_gse131835(
        pcs_835, var_835, meta_835,
        FIG_DIR / "pca_gse131835_vat_sat_grupos.png",
    )

    # Associacao PC1-PC5 x covariaveis
    assoc_mus = test_pc_covariates(pcs_mus, meta_mus, ["grupo", "sexo"], [], "GSE133979_musculo")
    assoc_sat = test_pc_covariates(pcs_sat, meta_sat, ["grupo", "sexo"], [], "GSE133979_SAT")
    assoc_835 = test_pc_covariates(
        pcs_835,
        meta_835,
        ["deposito", "group", "sex", "donor_id"],
        ["age", "imc", "weight loss %"],
        "GSE131835_VAT_SAT",
    )
    assoc_mus.to_csv(QC_DIR / "pca_associacoes_gse133979_musculo.tsv", sep="\t", index=False)
    assoc_sat.to_csv(QC_DIR / "pca_associacoes_gse133979_sat.tsv", sep="\t", index=False)
    assoc_835.to_csv(QC_DIR / "pca_associacoes_gse131835.tsv", sep="\t", index=False)

    assoc_all = pd.concat([assoc_mus, assoc_sat, assoc_835], ignore_index=True)
    plot_pca_associations_summary(assoc_all, FIG_DIR / "qc_pca_associacoes.png")

    # Distancia euclidiana no espaco PC1-PC5 do perfil ambiguo e doador 88/115 kg ao centroide CWS x deposito
    dist_diag = []
    for dep in ["VAT", "SAT"]:
        sub = meta_835[(meta_835["group"] == "CWS") & (meta_835["deposito"] == dep)]
        coords = pcs_835.loc[sub["gsm"], ["PC1", "PC2", "PC3", "PC4", "PC5"]].to_numpy(dtype=float)
        centroid = np.mean(coords, axis=0)
        dists = np.linalg.norm(coords - centroid, axis=1)
        med_d = float(np.median(dists))
        max_d = float(np.max(dists))
        for (_, row), dval in zip(sub.iterrows(), dists):
            if row["perfil_ambiguo_4arrays"] or row["peso_divergente_88_115"]:
                dist_diag.append(
                    {
                        "gsm": row["gsm"],
                        "title": row["title"],
                        "donor_id": row["donor_id"],
                        "deposito": dep,
                        "flag": "perfil_ambiguo" if row["perfil_ambiguo_4arrays"] else "peso_88_115",
                        "dist_centroide_CWS_PC1_5": round(float(dval), 3),
                        "mediana_dist_CWS": round(med_d, 3),
                        "max_dist_CWS": round(max_d, 3),
                    }
                )

    resumo_qc = {
        "sha256_verificacao": sha_rows,
        "integridade_matrizes": [info_mus, info_sat, info_835],
        "pca_var_explicada": {
            "GSE133979_musculo": [round(float(x), 4) for x in var_mus],
            "GSE133979_SAT": [round(float(x), 4) for x in var_sat],
            "GSE131835_VAT_SAT": [round(float(x), 4) for x in var_835],
        },
        "gse131835_clustering_deposito_2clusters": ct_dep.to_dict(),
        "gse131835_distancias_outliers_descritivas": dist_diag,
        "associacoes_significativas_q005": assoc_all[assoc_all["q_bh"] < 0.05][
            ["matriz", "pc", "covariavel", "estatistica", "p", "q_bh"]
        ].to_dict(orient="records"),
    }
    save_json(resumo_qc, QC_DIR / "resumo_modulo1_qc.json")

    return {
        "mus": mus,
        "sat": sat,
        "meta_mus": meta_mus,
        "meta_sat": meta_sat,
        "expr_835": expr_835,
        "meta_835": meta_835,
        "resumo_qc": resumo_qc,
    }
