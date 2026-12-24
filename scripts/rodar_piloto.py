#!/usr/bin/env python3
"""Orquestrador CLI do Pipeline Piloto Reproduzivel - Transcriptomica em caquexia oncologica.

Uso:
    PYTHONDONTWRITEBYTECODE=1 /usr/bin/python3 scripts/rodar_piloto.py --seed 20261224
"""

from __future__ import annotations

import argparse
import logging
import platform
import shutil
import sys
import time
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd
import scipy

# Garantir importacao dos modulos locais em scripts/
SCRIPTS_DIR = Path(__file__).resolve().parent
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

from piloto_00_metadados import run_modulo0
from piloto_01_qc import run_modulo1
from piloto_02_de import run_modulo2
from piloto_03_vias import run_modulo3
from piloto_04_convergencia import run_modulo4
from piloto_utils import DEFAULT_SEED, RES_DIR, ensure_dirs, save_json


def check_disk_space_gb(path: Path = RES_DIR.parent) -> float:
    usage = shutil.disk_usage(path)
    return usage.free / (1024 ** 3)


def setup_logging(log_path: Path) -> logging.Logger:
    log_path.parent.mkdir(parents=True, exist_ok=True)
    logger = logging.getLogger("piloto_caquexia")
    logger.setLevel(logging.INFO)
    logger.handlers.clear()

    fmt = logging.Formatter("%(asctime)s | %(levelname)s | %(message)s", datefmt="%Y-%m-%d %H:%M:%S")
    fh = logging.FileHandler(log_path, mode="w", encoding="utf-8")
    fh.setFormatter(fmt)
    sh = logging.StreamHandler(sys.stdout)
    sh.setFormatter(fmt)
    logger.addHandler(fh)
    logger.addHandler(sh)
    return logger


def main() -> int:
    parser = argparse.ArgumentParser(description="Pipeline Piloto Caquexia Oncologica (Modulos 0-4)")
    parser.add_argument("--seed", type=int, default=DEFAULT_SEED, help=f"Semente aleatoria fixa (default: {DEFAULT_SEED})")
    args = parser.parse_args()

    ensure_dirs()
    log_path = RES_DIR / "execucao_piloto.log"
    logger = setup_logging(log_path)

    t0 = time.time()
    free_gb = check_disk_space_gb()
    logger.info("=== INICIO PIPELINE PILOTO CAQUEXIA ONCOLOGICA ===")
    logger.info(
        "Ambiente: Python %s | numpy %s | scipy %s | pandas %s | matplotlib %s | OS %s",
        sys.version.split()[0],
        np.__version__,
        scipy.__version__,
        pd.__version__,
        matplotlib.__version__,
        platform.platform(),
    )
    logger.info("Seed fixada: %d | Espaco livre em disco: %.2f GB", args.seed, free_gb)
    if free_gb < 4.0:
        logger.error("Espaco livre abaixo do minimo obrigatorio (4,0 GB). Abortando.")
        return 1

    # Modulo 0
    logger.info("[Modulo 0] Padronizacao de metadados, reconstrucao de doadores e mapeamento ENSG->HGNC...")
    m0 = run_modulo0()
    logger.info(
        "[Modulo 0] Concluido: GSE133979 (mus=%s, sat=%s, C017->C017_Adipose=%s) | GSE131835 (%d arrays, %d perfis doador, mapeamento HGNC=%.2f%%)",
        m0["resumo"]["GSE133979"]["mus_shape"],
        m0["resumo"]["GSE133979"]["sat_shape"],
        m0["resumo"]["GSE133979"]["c017_renamed_to_c017_adipose"],
        m0["resumo"]["GSE131835"]["n_arrays"],
        m0["resumo"]["GSE131835"]["n_donor_profiles"],
        m0["resumo"]["GSE131835"]["mapping_rate_pct"],
    )

    # Modulo 1
    logger.info("[Modulo 1] QC, integridade SHA-256, distribuicoes, correlacao e PCA...")
    m1 = run_modulo1(m0)
    logger.info(
        "[Modulo 1] Concluido: %d arquivos SHA-256 conferidos | PCA var PC1-PC2 GSE131835=%s",
        len(m1["resumo_qc"]["sha256_verificacao"]),
        m1["resumo_qc"]["pca_var_explicada"]["GSE131835_VAT_SAT"][:2],
    )

    # Modulo 2
    logger.info("[Modulo 2] Expressao diferencial exploratoria (OLS + t moderada empirical Bayes + BH)...")
    m2 = run_modulo2(m1, seed=args.seed)
    logger.info(
        "[Modulo 2] Concluido: H0 KS p (979=%.4f, 835=%.4f) | Controle positivo VAT vs SAT aprovado=%s (n_q005=%d)",
        m2["resumo_m2"]["verificacao_estimador_H0"]["desenho_GSE133979"]["ks_p"],
        m2["resumo_m2"]["verificacao_estimador_H0"]["desenho_GSE131835"]["ks_p"],
        m2["resumo_m2"]["controle_positivo_VAT_vs_SAT_aprovado"],
        m2["resumo_m2"]["controle_positivo_n_q005"],
    )

    # Modulo 3
    logger.info("[Modulo 3] Assinaturas e Vias (14 paineis de assinaturas, permutacoes no nivel do doador, GSEA)...")
    m3 = run_modulo3(m1, m2, seed=args.seed)
    logger.info(
        "[Modulo 3] Concluido: %d combinacoes matriz x painel NAO_AVALIAVEL (<3 genes) | %d testes de vias com p_mw < 0,05",
        len(m3["resumo_m3"]["n_paineis_nao_avaliaveis"]),
        len(m3["resumo_m3"]["vias_p_mw_lt_005"]),
    )

    # Modulo 4
    logger.info("[Modulo 4] Convergencia H1-H3 e tabela exploratoria de candidatos...")
    m4 = run_modulo4(m1, m2, m3, seed=args.seed)
    logger.info(
        "[Modulo 4] Concluido: Vereditos -> H1=%s | H2=%s | H3=%s | Candidatos=%d (convergentes SAT=%d)",
        m4["resumo_m4"]["H1"]["veredito"],
        m4["resumo_m4"]["H2"]["veredito"],
        m4["resumo_m4"]["H3"]["veredito"],
        m4["resumo_m4"]["H3"]["n_candidatos_tabela"],
        m4["resumo_m4"]["H3"]["n_candidatos_convergentes_SAT"],
    )

    # Salvar resumo consolidado
    free_end = check_disk_space_gb()
    consolidado = {
        "ambiente": {
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "pandas": pd.__version__,
            "matplotlib": matplotlib.__version__,
            "seed": args.seed,
            "tempo_execucao_s": round(time.time() - t0, 2),
            "espaco_livre_workspace_gb": round(free_end, 2),
        },
        "modulo0": m0["resumo"],
        "modulo1": m1["resumo_qc"],
        "modulo2": m2["resumo_m2"],
        "modulo3": m3["resumo_m3"],
        "modulo4": m4["resumo_m4"],
    }
    save_json(consolidado, RES_DIR / "resumo_piloto_consolidado.json")

    # Copiar log tambem para resultados/logs/
    shutil.copy2(log_path, RES_DIR / "logs" / "execucao_piloto.log")
    logger.info("=== FIM DO PIPELINE (%.2f s) | Espaco livre em disco: %.2f GB ===", time.time() - t0, free_end)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
