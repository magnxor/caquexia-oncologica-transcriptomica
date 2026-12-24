"""Utilitarios centrais do pipeline piloto de transcriptomica em caquexia oncologica.

Implementacao em Python puro (numpy/scipy/pandas) do estimador OLS + t moderada
empirical Bayes (Smyth 2004 / limma-style), correcao Benjamini-Hochberg,
definicao das 14 assinaturas de vias (Secao 4.1) e funcoes de escore/enriquecimento.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
from scipy import special, stats

ROOT = Path(__file__).resolve().parents[1]
RAW_DIR = ROOT / "dados" / "raw"
AUDIT_DIR = ROOT / "dados" / "auditoria" / "series"
RES_DIR = ROOT / "resultados"

HARM_ENSEMBL_PATH = ROOT / "dados" / "referencia" / "harmonizacao_ensembl116.tsv.gz"

DEFAULT_SEED = 20261224

# 14 assinaturas de vias definidas a partir da literatura de caquexia
PAINEIS_ASSINATURAS: List[Dict[str, object]] = [
    {
        "id": 1,
        "codigo": "S01_proteolise_ups",
        "nome": "Proteolise - ubiquitina-proteassoma",
        "bloco": "proteolise",
        "genes": ["TRIM63", "FBXO32", "FBXO30", "FOXO1", "FOXO3", "FOXP1"],
    },
    {
        "id": 2,
        "codigo": "S02_proteolise_autofagia",
        "nome": "Proteolise - autofagia-lisossomo",
        "bloco": "proteolise",
        "genes": ["MAP1LC3B", "BECN1", "ATG5", "ATG7", "GABARAPL1", "BNIP3", "SQSTM1", "CTSL"],
    },
    {
        "id": 3,
        "codigo": "S03_activina_smad_bmp",
        "nome": "Activina/miostatina-SMAD2/3 vs BMP-SMAD1/5/8",
        "bloco": "proteolise",
        "genes": ["INHBA", "MSTN", "ACVR2B", "SMAD2", "SMAD3", "SMAD1", "SMAD5", "NOG"],
    },
    {
        "id": 4,
        "codigo": "S04_jak_stat3_nfkb",
        "nome": "Inflamacao JAK-STAT3 / NF-kB",
        "bloco": "neuroimune",
        "genes": ["STAT3", "SOCS3", "NFKB1", "RELA", "IL6R", "OSMR", "EDA2R"],
    },
    {
        "id": 5,
        "codigo": "S05_lipolise",
        "nome": "Lipolise",
        "bloco": "lipolise_browning",
        "genes": ["PNPLA2", "LIPE", "MGLL", "ABHD5", "PLIN1"],
    },
    {
        "id": 6,
        "codigo": "S06_beta_adrenergico",
        "nome": "Beta-adrenergico / simpatico",
        "bloco": "lipolise_browning_neuroimune",
        "genes": ["ADRB1", "ADRB2", "ADRB3", "PRKACA"],
    },
    {
        "id": 7,
        "codigo": "S07_browning_termogenese",
        "nome": "Browning / termogenese",
        "bloco": "lipolise_browning",
        "genes": ["UCP1", "PPARGC1A", "PRDM16", "CIDEA", "DIO2", "TMEM26"],
    },
    {
        "id": 8,
        "codigo": "S08_mediadores_pro_lipoliticos",
        "nome": "Mediadores pro-lipoliticos",
        "bloco": "lipolise_browning",
        "genes": ["PTHLH", "AZGP1", "GDF15", "IL6"],
    },
    {
        "id": 9,
        "codigo": "S09_citocinas_quimiocinas",
        "nome": "Citocinas / quimiocinas",
        "bloco": "neuroimune",
        "genes": ["IL6", "TNF", "IL1B", "IFNG", "LIF", "OSM", "CCL2", "CXCL8", "CXCL10", "CXCL12"],
    },
    {
        "id": 10,
        "codigo": "S10_gdf15_gfral",
        "nome": "GDF15-GFRAL",
        "bloco": "neuroimune",
        "genes": ["GDF15", "GFRAL", "RET"],
    },
    {
        "id": 11,
        "codigo": "S11_inervacao_jnm",
        "nome": "Inervacao / JNM / denervacao",
        "bloco": "neuroimune",
        "genes": ["NCAM1", "MUSK", "AGRN", "CHRNA1", "CHRNG", "NGF", "BDNF", "GDNF"],
    },
    {
        "id": 12,
        "codigo": "S12_infiltrado_imune",
        "nome": "Infiltrado imune",
        "bloco": "neuroimune_composicao",
        "genes": ["PTPRC", "CD68", "CD163", "ITGAM", "MRC1"],
    },
    {
        "id": 13,
        "codigo": "S13_celulas_b_ig",
        "nome": "Celulas B / plasmocitos / imunoglobulinas",
        "bloco": "neuroimune",
        "genes": ["MS4A1", "CD79A", "SDC1", "MZB1", "JCHAIN", "IGHG1"],
    },
    {
        "id": 14,
        "codigo": "S14_complemento",
        "nome": "Complemento",
        "bloco": "neuroimune",
        "genes": ["C1QA", "C1QB", "C1QC", "C3", "C3AR1", "C5AR1"],
    },
]

GENES_DESTAQUE_ASSINATURAS = ["PPP1R8", "AEN", "IL15", "PTH1R", "LPL"]

# Aliases explicitamente verificados via prev_symbol (aliases HGNC verificados)
PREV_SYMBOL_ALIASES: Dict[str, List[str]] = {
    "CTSL": ["CTSL1"],
    "CXCL8": ["IL8"],
    "JCHAIN": ["IGJ"],
}

TODOS_GENES_ASSINATURAS = sorted({g for p in PAINEIS_ASSINATURAS for g in p["genes"]})


def ensure_dirs() -> None:
    for sub in ["qc", "de", "vias", "candidatos", "figuras", "logs"]:
        (RES_DIR / sub).mkdir(parents=True, exist_ok=True)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg FDR com preservacao de NaN."""
    p = np.asarray(pvals, dtype=float)
    q = np.full_like(p, np.nan, dtype=float)
    valid = np.isfinite(p)
    m = int(valid.sum())
    if m == 0:
        return q
    pv = np.clip(p[valid], 0.0, 1.0)
    order = np.argsort(pv, kind="mergesort")
    ranked = pv[order]
    ranks = np.arange(1, m + 1, dtype=float)
    raw_q = ranked * (m / ranks)
    # Minimo cumulativo de tras para frente
    monotone_q = np.minimum.accumulate(raw_q[::-1])[::-1]
    monotone_q = np.clip(monotone_q, 0.0, 1.0)
    out = np.empty(m, dtype=float)
    out[order] = monotone_q
    q[valid] = out
    return q


def inv_trigamma(y: float, tol: float = 1e-12, max_iter: int = 100) -> float:
    """Inversa de polygamma(1, x) = y para y > 0 via Newton-Raphson (Smyth 2004)."""
    if not np.isfinite(y) or y <= 0:
        return np.inf
    if y > 1e7:
        return 1.0 / np.sqrt(y)
    if y < 1e-6:
        return 1.0 / y
    # Aproximacao inicial de limma::trigammaInverse
    x = 0.5 + 1.0 / y
    for _ in range(max_iter):
        tri = float(special.polygamma(1, x))
        tetra = float(special.polygamma(2, x))
        delta = (tri - y) / tetra
        # Newton em escala de trigamma conforme limma (garante x > 0)
        x_new = x - delta
        if x_new <= 0:
            x_new = x * 0.5
        if abs(x_new - x) <= tol * max(1.0, abs(x)):
            return float(x_new)
        x = x_new
    return float(x)


def fit_eb_ols(
    Y: np.ndarray,
    X: np.ndarray,
    contrast: np.ndarray,
    gene_names: List[str],
    effect_col: str = "efeito",
) -> Tuple[pd.DataFrame, Dict[str, float]]:
    """OLS + t moderada empirical Bayes (Smyth 2004 / limma-style).

    Y: matriz (n_genes, n_samples)
    X: matriz de desenho (n_samples, p)
    contrast: vetor (p,)
    """
    Y = np.asarray(Y, dtype=float)
    X = np.asarray(X, dtype=float)
    c = np.asarray(contrast, dtype=float).reshape(-1)
    n_genes, n_samples = Y.shape
    rank = int(np.linalg.matrix_rank(X))
    df = n_samples - rank
    if df <= 0:
        raise ValueError(f"Graus de liberdade insuficientes: n={n_samples}, rank={rank}")

    X_pinv = np.linalg.pinv(X)
    B = X_pinv @ Y.T  # (p, n_genes)
    E = Y.T - X @ B   # (n_samples, n_genes)
    s2_g = np.sum(E * E, axis=0) / df

    # Protecao contra variancia numericamente zero
    eps = 1e-12
    positive = s2_g > eps
    s2_safe = np.where(positive, s2_g, eps)

    # Prior empirical Bayes (metodo dos momentos sobre log(s2_g))
    z_g = np.log(s2_safe[positive])
    e_g = z_g - float(special.digamma(df / 2.0)) + np.log(df / 2.0)
    var_e = float(np.var(e_g, ddof=1) - special.polygamma(1, df / 2.0))

    if var_e > 1e-12:
        d0 = 2.0 * inv_trigamma(var_e)
        s0_sq = float(
            np.exp(np.mean(e_g) + float(special.digamma(d0 / 2.0)) - np.log(d0 / 2.0))
        )
        s2_post = (d0 * s0_sq + df * s2_safe) / (d0 + df)
        df_total = df + d0
    else:
        d0 = float(np.inf)
        s0_sq = float(np.exp(np.mean(e_g)))
        s2_post = np.full(n_genes, s0_sq, dtype=float)
        df_total = float(np.inf)

    # Variancia do contraste: c^T (X^T X)^+ c
    XtX_pinv = np.linalg.pinv(X.T @ X)
    c_var = float(c @ XtX_pinv @ c)
    if c_var <= 0:
        raise ValueError(f"Variancia de contraste invalida: {c_var}")

    efeito = c @ B
    se_post = np.sqrt(s2_post * c_var)
    t_mod = efeito / se_post

    if np.isfinite(df_total):
        pvals = 2.0 * stats.t.sf(np.abs(t_mod), df=df_total)
    else:
        pvals = 2.0 * stats.norm.sf(np.abs(t_mod))

    qvals = bh_fdr(pvals)

    res = pd.DataFrame(
        {
            "gene": gene_names,
            effect_col: efeito,
            "se_post": se_post,
            "t_mod": t_mod,
            "p": pvals,
            "q": qvals,
            "detectavel_q010": (qvals < 0.10) & (np.abs(efeito) >= 0.5),
            "detectavel_q005": (qvals < 0.05) & (np.abs(efeito) >= 0.5),
            "sig_q005_qualquer_efeito": qvals < 0.05,
            "sig_p005_nominal": pvals < 0.05,
        }
    )
    meta = {
        "n_genes": int(n_genes),
        "n_samples": int(n_samples),
        "rank": int(rank),
        "df_residual": float(df),
        "d0": float(d0) if np.isfinite(d0) else -1.0,
        "d0_infinite": bool(not np.isfinite(d0)),
        "s0_sq": float(s0_sq),
        "df_total": float(df_total) if np.isfinite(df_total) else -1.0,
        "c_var": float(c_var),
    }
    return res, meta


def verify_eb_ols_null(
    n_samples: int,
    X: np.ndarray,
    contrast: np.ndarray,
    seed: int = DEFAULT_SEED,
    n_genes: int = 5000,
) -> Dict[str, float]:
    """Verifica calibracao de p-valores sob H0 (normais independentes) via KS."""
    rng = np.random.default_rng(seed)
    # Variancias heterogeneas realistas (qui-quadrado inversa)
    sigma = np.sqrt(1.0 / rng.gamma(shape=4.0, scale=0.25, size=(n_genes, 1)))
    Y_null = rng.normal(loc=0.0, scale=1.0, size=(n_genes, n_samples)) * sigma
    res, meta = fit_eb_ols(Y_null, X, contrast, [f"G{i}" for i in range(n_genes)])
    ks_stat, ks_p = stats.kstest(res["p"].to_numpy(), "uniform")
    return {
        "n_genes_sim": int(n_genes),
        "n_samples": int(n_samples),
        "prop_p_lt_005": float((res["p"] < 0.05).mean()),
        "prop_p_lt_001": float((res["p"] < 0.01).mean()),
        "n_q_lt_005": int((res["q"] < 0.05).sum()),
        "ks_stat": float(ks_stat),
        "ks_p": float(ks_p),
        "d0_est": float(meta["d0"]),
    }


def resolve_panel_genes(
    panel_genes: List[str],
    available_genes: set,
) -> Tuple[List[str], Dict[str, str], List[str]]:
    """Resolve genes de um painel contra uma matriz usando simbolos diretos e prev_symbol."""
    found: List[str] = []
    resolved_map: Dict[str, str] = {}
    missing: List[str] = []
    for g in panel_genes:
        if g in available_genes:
            found.append(g)
            resolved_map[g] = g
        else:
            matched_alias = None
            for alias in PREV_SYMBOL_ALIASES.get(g, []):
                if alias in available_genes:
                    matched_alias = alias
                    break
            if matched_alias is not None:
                found.append(matched_alias)
                resolved_map[g] = matched_alias
            else:
                missing.append(g)
    return found, resolved_map, missing


def compute_zscore_matrix(expr: pd.DataFrame) -> pd.DataFrame:
    """Z-score por gene (linha) entre amostras (colunas) da mesma matriz."""
    vals = expr.to_numpy(dtype=float)
    mu = np.mean(vals, axis=1, keepdims=True)
    sd = np.std(vals, axis=1, ddof=1, keepdims=True)
    sd_safe = np.where(sd > 1e-12, sd, np.nan)
    z = (vals - mu) / sd_safe
    return pd.DataFrame(z, index=expr.index, columns=expr.columns)


def compute_rank_score(expr: pd.DataFrame, genes: List[str]) -> pd.Series:
    """Escore rank-based simples: media dos postos percentuais (por amostra) menos 0.5."""
    # Posto percentual dentro de cada amostra (coluna)
    pct_ranks = expr.rank(axis=0, pct=True)
    return pct_ranks.loc[genes].mean(axis=0) - 0.5


def gsea_preranked_simple(
    gene_stats: pd.Series,
    gene_set: List[str],
    n_perm: int = 1000,
    rng: Optional[np.random.Generator] = None,
) -> Dict[str, float]:
    """GSEA pre-ranqueado ponderado (p=1) com permutacao de rotulos de genes."""
    if rng is None:
        rng = np.random.default_rng(DEFAULT_SEED)
    s = gene_stats.dropna().sort_values(ascending=False)
    genes = s.index.to_numpy()
    weights = np.abs(s.to_numpy(dtype=float))
    N = len(genes)
    in_set = np.isin(genes, gene_set)
    Nh = int(in_set.sum())
    if Nh < 3 or Nh >= N:
        return {"es": np.nan, "nes": np.nan, "p_perm": np.nan, "n_hit": Nh}

    def calc_es(mask: np.ndarray) -> float:
        w_hit = weights * mask
        nr = float(w_hit.sum())
        if nr <= 0:
            return 0.0
        p_hit = np.cumsum(w_hit) / nr
        p_miss = np.cumsum(~mask) / (N - Nh)
        diff = p_hit - p_miss
        imax = int(np.argmax(np.abs(diff)))
        return float(diff[imax])

    es_obs = calc_es(in_set)
    perm_es = np.empty(n_perm, dtype=float)
    for b in range(n_perm):
        idx = rng.choice(N, size=Nh, replace=False)
        mask = np.zeros(N, dtype=bool)
        mask[idx] = True
        perm_es[b] = calc_es(mask)

    if es_obs >= 0:
        pos = perm_es[perm_es >= 0]
        mean_pos = float(np.mean(pos)) if len(pos) > 0 else 1.0
        nes = es_obs / mean_pos if mean_pos > 0 else np.nan
    else:
        neg = perm_es[perm_es < 0]
        mean_neg = float(np.mean(np.abs(neg))) if len(neg) > 0 else 1.0
        nes = es_obs / mean_neg if mean_neg > 0 else np.nan

    p_perm = float((np.sum(np.abs(perm_es) >= abs(es_obs)) + 1) / (n_perm + 1))
    return {"es": float(es_obs), "nes": float(nes), "p_perm": p_perm, "n_hit": Nh}


def save_json(data: object, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(data, f, indent=2, ensure_ascii=False)
