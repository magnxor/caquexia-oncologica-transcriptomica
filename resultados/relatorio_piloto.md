# Relatorio Tecnico do Pipeline Piloto — Transcriptomica em caquexia associada ao cancer

**Estudo exploratorio de transcriptomica sobre datasets publicos do GEO (piloto em dois datasets humanos)**  
**Autor:** Mattheus Magno · **Data:** 24/12/2026 (UTC-3, horario de Fortaleza)  
**Status:** execucao completa de ponta a ponta concluida (Modulos 0 a 4), auditavel e deterministica.

> *Todos os parametros, limiares e paineis sao exploratorios.*

---

## 1. Ambiente, Reprodutibilidade e Integridade dos Dados

### 1.1 Ambiente e Comando de Reproducao

- **Python:** `3.13.5` (`/usr/bin/python3`)
- **Bibliotecas (exatas em `requirements.txt`):** `numpy==2.5.5`, `scipy==1.18.1`, `pandas==3.0.6`, `matplotlib==3.11.2` (implementacao 100% em Python puro, sem `statsmodels`, `seaborn`, R ou APIs externas)
- **Semente aleatoria fixada:** `20261224` (`numpy.random.default_rng`)
- **Tempo total de execucao:** `188,02 s`
- **Espaco livre em disco:** `16,01 GB` no inicio → `15,92 GB` ao final (acima do piso obrigatorio de `4,0 GB`)
- **Log da execucao:** gerado em `resultados/execucao_piloto.log` (nao versionado)

**Comando exato para reproduzir:**
```bash
cd caquexia-oncologica-transcriptomica
PYTHONDONTWRITEBYTECODE=1 /usr/bin/python3 scripts/rodar_piloto.py --seed 20261224
```

### 1.2 Verificacao SHA-256 das Entradas Brutas (6/6 conferidos contra `manifesto_piloto.json`)

| Dataset | Arquivo | Bytes | SHA-256 | Confere |
|---|---|---:|---|---|
| `GSE133979` | `GSE133979_Rectus_Abdominis_Muscle_variance_stabilized_counts.txt.gz` | 2.356.880 | `0cad5a6c5b3f739617e4431ece1c2d3881e650ae5489fe6e1082e0012e3cf1f4` | Sim |
| `GSE133979` | `GSE133979_Subcutaneous_adipose_variance_stabilized_counts.txt.gz` | 2.363.687 | `e1aaa2cd470dd712f2a61335d1e79353fc2fd51d6c2e03d11f8648726f232773` | Sim |
| `GSE133979` | `GSE133979_series_matrix.txt.gz` | 5.054 | `0b0359dd3ae6183aef3a0213b5ab15f71e58aeabdf2fb92b7a93db96d26361a6` | Sim |
| `GSE133979` | `GSE133979_family.soft.gz` | 5.844 | `849fd304cdc32f4fae37b57ccf21a415064d886b5b889d21330b6bd85bbd6ceb` | Sim |
| `GSE131835` | `GSE131835_series_matrix.txt.gz` | 4.616.084 | `b9656c8cac110909047ad3305500ae8918e9131fdc3bc199c613e32b014fe4ce` | Sim |
| `GSE131835` | `GSE131835_family.soft.gz` | 7.971.120 | `de6d7be3abfe7fde142435c9f5f587dc2a2f6fef02e4b8e1f8c93a8eea4cefae` | Sim |

---

## 2. Modulo 0 — Saneamento de Metadados, Doadores e Mapeamento ENSG → HGNC

### 2.1 `GSE133979` (bulk RNA-seq AmpliSeq, matrizes VST)
- **Renomeacao aplicada:** coluna `C017` → `C017_Adipose` na matriz de gordura subcutanea (SAT).
- **Dimensoes:** Musculo `14.175 × 34` (23 PDAC / 11 CONTROLE; sexo: PDAC 12 M / 11 F, CONTROLE 5 M / 6 F); SAT `12.908 × 34` (24 PDAC / 10 CONTROLE; sexo: PDAC 12 M / 12 F, CONTROLE 5 M / 5 F).
- **Pareamento confirmado:** `33` doadores pareados (musculo + SAT); `C001` exclusivo de musculo; `S021` exclusivo de SAT.
- **Idade:** `NAO_DISPONIVEL_NO_GEO` (registrado formalmente como confundidor nao ajustavel).
- **Saida:** `resultados/qc/gse133979_metadados.tsv`.

### 2.2 `GSE131835` (microarray Affymetrix Clariom S, normalizacao SCAN)
- **Grafia normalizada:** `CONTROl` (1 amostra, `VIS_CTRL_2`) → `CONTROL`, resultando em `16 CWL`, `16 CWS` e `16 CONTROL` (48 arrays).
- **Reconstrucao de `donor_id`:** chave clinica composta de 8 campos (`Sex`, `age`, `height(cm)`, `tumour`, `sk muscle area`, `visceral adipose area`, `subcutaneous adipose area`, `skeletal muscle density`) gerou **23 perfis clinicos distintos** (`8 CONTROL`, `8 CWL`, `7 CWS`):
  - **22 perfis** com exatamente `1 VAT + 1 SAT`.
  - **1 perfil ambiguo (`D_CWS_06`, flag `perfil_ambiguo_4arrays = True`):** `4` arrays (`2 VAT + 2 SAT`, homem 64 anos, 170 cm, 115 kg: `VIS_CWS_2`, `VIS_CWS_6`, `SC_CWS_5`, `SC_CWS_8`). Na analise primaria, os 2 arrays por deposito foram colapsados pela media (1 VAT + 1 SAT por perfil); na sensibilidade `S1`, o perfil foi excluido.
  - **1 doador com peso divergente intrapessoal (`D_CWS_03`, flag `peso_divergente_88_115 = True`):** homem 51 anos, 178 cm com `88 kg` em `VIS_CWS_1` e `115 kg` em `SC_CWS_1`. Avaliado na sensibilidade `S2` (exclusao) e `S3` (IMC recalculado com 88 kg e 115 kg separadamente).
- **Distribuicao etaria no nivel do doador (confundidor relevante):**
  - `CONTROL` (n=8, 4 M / 4 F): 41–60 anos (mediana **51,0**).
  - `CWS` (n=7 perfis, 5 M / 2 F): 51–65 anos (mediana **58,0**).
  - `CWL` (n=8, 5 M / 3 F): 56–81 anos (mediana **70,0**).
- **Mapeamento `ENSG_at` → HGNC** (fonte: `harmonizacao_ensembl116.tsv.gz`):
  - Total de sondas: `17.710`
  - Mapeadas para simbolo HGNC: **`17.583` (`99,28%`)**
  - Sem simbolo HGNC (mantidas com ENSG): `127` (`0,72%`)
  - Duplicatas de simbolo HGNC resolvidas por IQR: `0`
- **Saidas:** `resultados/qc/gse131835_doadores.tsv`, `resultados/qc/mapeamento_gse131835_ensg_hgnc.tsv`, `resultados/qc/resumo_modulo0.json`.

---

## 3. Modulo 1 — Controle de Qualidade (QC), PCA e Associacoes com Covariaveis

### 3.1 Integridade e Faixas de Expressao

| Matriz | Dimensoes | NAs / Infs | Var = 0 removidos | Min | Mediana | Max |
|---|---|---:|---:|---:|---:|---:|
| `GSE133979_musculo` (VST) | 14.175 × 34 | 0 / 0 | 0 | 3,657 | 6,541 | 18,501 |
| `GSE133979_SAT` (VST) | 12.908 × 34 | 0 / 0 | 0 | 4,283 | 7,870 | 18,896 |
| `GSE131835_VAT_SAT` (SCAN) | 17.710 × 48 | 0 / 0 | 0 | -1,293 | 0,262 | 5,767 |

### 3.2 PCA (Top 2.000 genes mais variaveis) e Associacoes Significativas (`q_BH < 0,05`)

- **Variancia explicada (PC1–PC5):**
  - `GSE133979` Musculo: `19,6%`, `14,4%`, `7,0%`, `5,5%`, `5,2%`
  - `GSE133979` SAT: `20,7%`, `12,2%`, `10,2%`, `7,6%`, `6,1%`
  - `GSE131835` VAT+SAT: `32,3%`, `15,5%`, `9,9%`, `5,2%`, `4,6%`
- **Associacoes `PC1–PC5 × covariaveis` com `q_BH < 0,05`:**
  - `GSE133979` Musculo: **PC2 × sexo** (`p = 0,00041`, `q = 0,0041`), **PC3 × sexo** (`p = 0,0018`, `q = 0,0091`), **PC2 × grupo** (`p = 0,0085`, `q = 0,0283`).
  - `GSE133979` SAT: **PC4 × sexo** (`p = 3,61e-6`, `q = 3,61e-5`), **PC2 × grupo** (`p = 0,0052`, `q = 0,0258`), **PC5 × sexo** (`p = 0,0125`, `q = 0,0417`).
  - `GSE131835` VAT+SAT: **PC1 × deposito** (`p = 7,66e-6`, `q = 0,00027`) e **PC2 × deposito** (`p = 0,00015`, `q = 0,0021`) — confirmando separacao VAT vs SAT como controle positivo de estrutura; **PC3 × IMC** (`ρ = +0,515`, `q = 0,0021`), **PC4 × % perda de peso** (`ρ = -0,777`, `q = 0,0035`), **PC2 × IMC** (`ρ = -0,384`, `q = 0,041`) e **PC3 × idade** (`ρ = -0,389`, `q = 0,041`).
- **Figuras QC/PCA:** `qc_dist_*.png`, `qc_corr_*.png`, `pca_gse133979_musculo.png`, `pca_gse133979_sat.png`, `pca_gse131835_vat_sat_grupos.png`, `qc_pca_associacoes.png`.

---

## 4. Modulo 2 — Expressao Diferencial Exploratoria (OLS + *t* Moderada Empirical Bayes + BH)

### 4.1 Validacao do Estimador sob H0 (5.000 genes simulados)
- Desenho `GSE133979` (n=34): `prop(p < 0,05) = 0,0510`, `0` genes com `q < 0,05`, `KS p = 0,8406`, `d0_est = 7,90`.
- Desenho `GSE131835` (n=23): `prop(p < 0,05) = 0,0502`, `0` genes com `q < 0,05`, `KS p = 0,9015`, `d0_est = 8,05`.
- Conclusao: estimador perfeitamente calibrado sob a hipotese nula.

### 4.2 Controle Positivo Obrigatorio (`GSE131835` VAT vs SAT pareado por doador, n=23)
- **APROVADO:** **`2.756` genes com `q < 0,05`** (`3.505` com `q < 0,10`; `123` detectaveis com `q < 0,10` e `|Δlog2| ≥ 0,5`; `min q = 1,53e-17`). O mesmo sinal robusto ocorre dentro de cada grupo separadamente (`CWL`: 2.022; `CWS`: 1.564; `CONTROL`: 1.575 genes com `q < 0,05`).

### 4.3 Resumo Quantitativo de Todos os Contrastes e Sensibilidades

| Contraste / Modelo | `p < 0,05` (nom.) | `q < 0,10` | `q < 0,05` | Detectavel (`q<0,10 & |ef|≥0,5`) [Up/Dn] | `min q` |
|---|---:|---:|---:|---:|---:|
| `GSE133979` Musculo — PDAC vs CTRL (nao ajustado) | 2.040 | 182 | 53 | 65 (23 / 42) | 0,00275 |
| `GSE133979` Musculo — PDAC vs CTRL (ajust. sexo) | 2.188 | 280 | 77 | 92 (36 / 56) | 0,00295 |
| `GSE133979` Musculo — Estrato M / Estrato F | 1.315 / 1.905 | 0 / 34 | 0 / 3 | 0 / 31 | 0,278 / 0,0131 |
| `GSE133979` SAT — PDAC vs CTRL (nao ajustado) | 4.829 | 4.237 | 3.057 | 880 (251 / 629) | 0,000235 |
| `GSE133979` SAT — PDAC vs CTRL (ajust. sexo) | 4.843 | 4.235 | 3.040 | 875 (250 / 625) | 0,000316 |
| `GSE133979` SAT — Estrato M / Estrato F | 2.722 / 3.177 | 239 / 1.370 | 7 / 276 | 191 / 818 | 0,00474 / 0,00660 |
| `GSE131835` **VAT — CWL vs CWS (primario)** | 1.190 | **0** | **0** | **0** | 0,736 |
| `GSE131835` VAT — CWL vs CWS (ajust. idade+sexo) | 1.719 | 0 | 0 | 0 | 0,228 |
| `GSE131835` VAT — CWL vs CWS (S1 sem amb. / S2 sem 88-115) | 1.346 / 858 | 0 / 0 | 0 / 0 | 0 / 0 | 0,647 / 0,946 |
| `GSE131835` VAT — CWL vs CWS (S3 IMC 88 kg / 115 kg) | 1.895 / 1.824 | 0 / 0 | 0 / 0 | 0 / 0 | 0,174 / 0,242 |
| `GSE131835` **VAT — CWL vs CONTROL (primario / aj. id+sx)** | 4.758 / 3.408 | 3.305 / 1.133 | 2.123 / 523 | 262 / 293 | 1,60e-14 / 8,79e-10 |
| `GSE131835` **VAT — CWS vs CONTROL (primario / aj. id+sx)** | 3.072 / 2.743 | 1.342 / 995 | 886 / 599 | 213 / 202 | 1,12e-13 / 3,23e-12 |
| `GSE131835` **SAT — CWL vs CWS (primario)** | 1.027 | **0** | **0** | **0** | 0,769 |
| `GSE131835` SAT — CWL vs CWS (ajust. idade+sexo) | 1.418 | 0 | 0 | 0 | 0,107 |
| `GSE131835` SAT — CWL vs CWS (S1 sem amb. / S2 sem 88-115) | 1.091 / 931 | 0 / 0 | 0 / 0 | 0 / 0 | 0,757 / 0,924 |
| `GSE131835` SAT — CWL vs CWS (S3 IMC 88 kg / 115 kg) | 1.652 / 1.657 | 1 / 1 | 0 / 0 | 0 / 0 | 0,0856 / 0,0725 |
| `GSE131835` SAT — CWL vs CONTROL / CWS vs CONTROL (prim.) | 1.256 / 510 | 0 / 0 | 0 / 0 | 0 / 0 | 0,160 / 1,000 |
| `GSE131835` Interacao deposito × grupo (CWL vs CWS) | 680 | 0 | 0 | 0 | 1,000 |

**Leitura objetiva do Modulo 2:**
1. Em `GSE133979`, o tecido adiposo subcutaneo (SAT) apresenta resposta transcricional muito mais ampla (`3.057` genes `q < 0,05`) do que o musculo (`53` genes `q < 0,05`), consistente com o padrao descrito pelos autores (PMID 33923976), e o sinal e estavel ao ajuste por sexo.
2. Em `GSE131835`, **nenhum gene individual atingiu `q < 0,10` no contraste especifico de caquexia `CWL vs CWS`** em SAT ou VAT no modelo primario (nem em S1, S2 ou ajuste por idade+sexo). Por outro lado, em VAT ha alteracao massiva tanto em `CWL vs CONTROL` (`2.123` genes `q < 0,05`) quanto em `CWS vs CONTROL` (`886` genes `q < 0,05`), evidenciando forte efeito de neoplasia/cirurgia/idade em VAT frente aos controles de nefrectomia.

---

## 5. Modulo 3 — Assinaturas e Vias (14 Paineis de Assinaturas)

### 5.1 Cobertura dos 14 Paineis (`resultados/vias/cobertura_paineis.tsv`)
Com resolucao via `prev_symbol` (`CTSL→CTSL1`, `CXCL8→IL8`, `JCHAIN→IGJ`):
- **`GSE131835`:** todas as **14/14 assinaturas avaliaveis** (ausentes apenas `CD68` em S12 e `IGHG1` em S13).
- **`GSE133979` Musculo:** **12/14 avaliaveis**; **2 marcadas como `NAO_AVALIAVEL` (< 3 genes):** `S10_gdf15_gfral` (2/3) e `S13_celulas_b_ig` (2/6).
- **`GSE133979` SAT:** **12/14 avaliaveis**; **2 marcadas como `NAO_AVALIAVEL` (< 3 genes):** `S10_gdf15_gfral` (2/3) e `S11_inervacao_jnm` (2/8).

### 5.2 Testes de Escores de Vias Significativos (`p_MW < 0,05`) e Sensibilidades

| Contraste | Assinatura | Δ z-score | `p_MW` | `p_perm` (1000×) | `q_BH` | `p_rank` | `p_cov` | `p_S4` (infilt.) |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `GSE131835_VAT | CWL vs CWS` | **S09 Citocinas / quimiocinas** | **+0,677** | **0,0022** | **0,0020** | 0,0783 | 0,0289 | 0,0232 | 0,0075 |
| `GSE131835_VAT | CWL vs CONTROL` | **S05 Lipolise** | **-1,494** | **0,0002** | **0,0010** | **0,0168** | 0,0006 | 0,0108 | 0,0007 |
| `GSE131835_VAT | CWS vs CONTROL` | **S05 Lipolise** | **-1,234** | **0,0003** | **0,0010** | **0,0168** | 0,0093 | <0,0001 | <0,0001 |
| `GSE131835_VAT | CWS vs CONTROL` | S06 Beta-adrenergico / simpatico | -0,991 | 0,0059 | 0,0130 | 0,1594 | 0,0012 | 0,0672 | 0,0198 |
| `GSE131835_VAT | CWL vs CONTROL` | S06 Beta-adrenergico / simpatico | -0,703 | 0,0499 | 0,0300 | 0,4127 | 0,0281 | 0,4349 | 0,1913 |
| `GSE131835_VAT | CWL vs CONTROL` | S07 Browning / termogenese | -0,730 | 0,0104 | 0,0110 | 0,1874 | 0,0207 | 0,0697 | 0,2454 |
| `GSE131835_VAT | CWS vs CONTROL` | S07 Browning / termogenese | -0,680 | 0,0289 | 0,0200 | 0,3122 | 0,0721 | 0,1092 | 0,2116 |
| `GSE131835_VAT | CWS vs CONTROL` | S09 Citocinas / quimiocinas | -0,573 | 0,0205 | 0,0220 | 0,2462 | 0,0059 | 0,0372 | 0,0018 |
| `GSE131835_VAT | CWL vs CONTROL` | S11 Inervacao / JNM | +0,556 | 0,0104 | 0,0290 | 0,1874 | 0,0650 | 0,0647 | 0,0727 |
| `GSE131835_VAT | CWL vs CONTROL` | S12 Infiltrado imune | +1,002 | 0,0379 | 0,0220 | 0,3723 | 0,0070 | 0,1182 | — |
| `GSE133979_musculo | PDAC vs CTRL` | S03 Activina/miostatina–SMAD/BMP | +0,325 | 0,0151 | 0,0120 | 0,2213 | 0,8540 | 0,0124 | 0,0062 |
| `GSE133979_SAT | PDAC vs CTRL` | S09 Citocinas / quimiocinas | -0,538 | 0,0164 | 0,0539 | 0,2213 | 0,1001 | 0,0507 | 0,1096 |

- **Controle positivo em vias (`VAT vs SAT` pareado, Wilcoxon):** **8/14 assinaturas** diferiram com `q < 0,05`, lideradas por `S14_complemento` (`+1,033`, `q = 6,68e-6`), `S12_infiltrado_imune` (`+0,902`, `q = 0,00035`), `S07_browning` (`+0,527`, `q = 0,0016`) e `S05_lipolise` (`-0,685`, `q = 0,0039`).
- **Interacao deposito × grupo (`CWL vs CWS`):** nenhuma assinatura atingiu `p < 0,05`.
- **Enriquecimento competitivo e GSEA pre-ranqueado:** reforcam `S05_lipolise` reduzida em VAT tanto em `CWL vs CONTROL` (`q_comp = 1,26e-5`, `NES = -1,99`, `q_gsea = 0,027`) quanto em `CWS vs CONTROL` (`q_comp = 8,98e-6`, `NES = -2,01`, `q_gsea = 0,027`), e `S09_citocinas_quimiocinas` aumentada em `VAT CWL vs CWS` (`q_comp = 0,019`, `NES = +1,77`, `q_gsea = 0,072`) e `SAT CWL vs CONTROL` (`q_comp = 0,010`, `NES = +2,07`, `q_gsea = 0,027`).

---

## 6. Modulo 4 — Testes das Hipoteses H1–H3 e Candidatos Exploratorios

### 6.1 H1 — Assinatura adiposa especifica da caquexia (`GSE131835`)
- **Veredito pelos criterios exploratorios pre-definidos:** **`SUPORTE_EXPLORATORIO_H1`** (restrito a **1 assinatura em VAT**, com ressalva interpretativa critica abaixo).
- **Achado positivo:** `S09_citocinas_quimiocinas` em **VAT** (`CWL vs CWS`) satisfez todos os criterios previos: `Δ = +0,677`, `p_MW = 0,0022`, `p_perm = 0,0020`, `p_null_aleatorio = 0,0030`, persistiu em `S1` sem perfil ambiguo (`p = 0,0027`), `S2` sem doador 88/115 kg (`p = 0,0047`), ajuste por idade+sexo (`p = 0,0232`), `S4` ajuste por infiltrado imune (`p = 0,0075`) e ablacao sem o gene de maior `|t|` (`CCL2`: `Δ = +0,634`, `p = 0,0093`).
- **Ressalva critica (transparencia metodologica):** embora a direcao em `CWL vs CONTROL` seja nominalmente positiva (`Δ = +0,105`, `p_MW = 0,798`), o contraste rival `CWS vs CONTROL` em VAT foi significativamente **negativo** (`Δ = -0,573`, `p_MW = 0,0205`). Portanto, a diferenca `CWL > CWS` em VAT reflete em grande parte uma supressao relativa de `S09` em pacientes `CWS` frente a controles saudaveis, e nao uma hiperativacao franca de `CWL` acima dos controles.
- **Achado forte de hipotese rival `H1-R1` (efeito tumoral inespecifico):** em VAT, `S05_lipolise` (`q = 0,0168`), `S06_beta_adrenergico` e `S07_browning_termogenese` reduziram-se de forma quase identica em **`CWS vs CONTROL`** e **`CWL vs CONTROL`**, sem diferenca `CWL vs CWS`. Em SAT, nenhuma assinatura e nenhum gene individual atingiram suporte a H1.

### 6.2 H2 — Coordenacao transcricional musculo ↔ SAT em PDAC (`GSE133979`)
- **Veredito pelos criterios exploratorios pre-definidos:** **`REFUTACAO_EXPLORATORIA_H2`**.
- **Resultado primario (genes compartilhados, `n = 12.653`):** `ρ_Spearman(t_mod) = +0,1208` (`p` assintotico `= 2,38e-42`, mas **`p_perm (1.000× nivel do doador) = 0,7912`**; ajustado por sexo: `ρ = +0,1193`). Isso demonstra a importancia crucial da permutacao no nivel do doador: a correlacao modesta entre `t_mod` dos dois tecidos e totalmente compativel com o nulo devido a estrutura de co-expressao intra-doador.
- **Assinaturas neuroimunes concordantes em PDAC vs CONTROLE nos dois tecidos:** `0` (nenhuma com `p < 0,05` no mesmo sentido em ambos os tecidos).
- **Achado exploratorio secundario positivo (acoplamento intra-doador dentro de PDAC, `n = 23` pareados):** apesar da refutacao global de H2, dentro dos pacientes PDAC os escores individuais de musculo e SAT correlacionaram-se fortemente para 3 assinaturas neuroimunes:
  - `S09_citocinas_quimiocinas`: `ρ = +0,709` (`p = 0,00015`, `p_perm = 0,0010`)
  - `S04_jak_stat3_nfkb`: `ρ = +0,573` (`p = 0,0043`, `p_perm = 0,0050`)
  - `S14_complemento`: `ρ = +0,435` (`p = 0,0381`, `p_perm = 0,0470`)
  - (`S12_infiltrado_imune`: `ρ = +0,227`, `p = 0,297` — nulo, sugerindo que o acoplamento nao e trivialmente explicado por `S12`).

### 6.3 H3 — Convergencia cruzada em SAT (`GSE131835 CWL vs CWS` × `GSE133979 PDAC vs CONTROLE`)
- **Veredito pelos criterios exploratorios pre-definidos:** **`REFUTACAO_EXPLORATORIA_H3`**.
- **Genes comuns em SAT:** `10.246` apos harmonizacao HGNC.
- **Correlacao primaria (`CWL vs CWS` × `PDAC vs CONTROLE`):** `ρ = +0,0858` (`p` assintotico `= 3,30e-18`, mas **`p_perm (1.000× nivel do doador) = 0,3746`**).
- **Contraste rival `H3-R1` (`CWS vs CONTROL` × `PDAC vs CONTROLE`):** `ρ = -0,0350` (`p_perm = 0,6953`); diferenca `Δρ = +0,1209` (`p_perm = 0,4406`).
- **Auxiliar (`CWL vs CONTROL`):** `ρ = +0,0574`.
- **Concordancia de sinal nos `3.372` genes com `q < 0,10` em pelo menos um estudo:** `55,5%` (apenas marginalmente acima de 50%).
- **Sensibilidades (todas consistentes com `ρ` baixo ~0,07–0,09):** VAT (`0,070`), S1 sem ambiguo (`0,082`), S2 sem peso 88/115 (`0,067`), GSE133979 ajustado por sexo (`0,086`), ablacao sem infiltrado imune (`0,086`).

### 6.4 Tabela de Candidatos Exploratorios (`resultados/candidatos/candidatos_superficie_secretoma_exploratorio.tsv`)
- **Total de registros:** `274` genes aumentados e detectaveis (`q < 0,10` e `efeito ≥ 0,5`): `251` provenientes de `GSE133979 SAT`, `23` de `GSE133979 MUSCULO` e `0` de `GSE131835` (pois nenhum gene atingiu `q < 0,10` em `CWL vs CWS`).
- **Convergentes em direcao em SAT (`convergente_SAT = True`):** `100` dos 251 genes de `GSE133979 SAT` tambem apresentaram efeito positivo (`> 0`) em `GSE131835 SAT CWL vs CWS`.
- **Genes presentes nos paineis de assinaturas (2):** `ADRB2` (`GSE133979 SAT`, `ΔVST = +0,784`, `q = 0,0123`, `convergente_SAT = True`) e `FOXO1` (`GSE133979 MUSCULO`, `ΔVST = +0,943`, `q = 0,0820`).
- **Colunas sem anotacao local verificada:** `classe_acessibilidade`, `especificidade_celular` e `evidencia_autoantigeno` mantidas estritamente como **`NAO_ANOTADO`** (zero invencao de anotacoes externas).
- **Ressalva obrigatoria:** candidatos transcriptomicos sao estritamente **hipoteses** para etapas posteriores de validacao; mRNA nao equivale a proteina de superficie/secretada (PMID 27104977) e autoanticorpos naturais/ubiquos exigem validacao sorologica contra controles.

---

## 7. Limitacoes e Ressalvas Metodologicas 

1. **Contraste nao especifico em `GSE133979`:** compara `PDAC` vs controles sem cancer, sem grupo PDAC peso-estavel; mistura efeito tumoral, caquexia e idade.
2. **Idade ausente no GEO em `GSE133979`:** confundidor conhecido (PMID 33923976) nao ajustavel no piloto.
3. **Desequilibrio etario em `GSE131835`:** controles de nefrectomia sao substancialmente mais jovens (mediana 51 anos) do que `CWL` (mediana 70 anos); ainda que o ajuste por idade+sexo tenha sido executado em sensibilidade, o `n = 7–8` por grupo limita o poder estatistico.
4. **Incerteza estrutural de metadados em `GSE131835`:** perfil ambiguo de 4 arrays (`D_CWS_06`) e divergencia intrapessoal de peso (`88` vs `115 kg` em `D_CWS_03`) tratados por bloqueio/colapso primario e sensibilidades `S1`–`S3`.
5. **Plataformas e cobertura incompleta:** AmpliSeq VST (hg19) vs microarray Clariom S (SCAN, Ensembl); 4 combinacoes matriz×painel ficaram `NAO_AVALIAVEL` (< 3 genes) em `GSE133979` por cobertura do painel, nao por ausencia biologica.
6. **Tamanho amostral e mRNA ≠ proteina:** piloto de dois estudos com `n` pequeno; resultados negativos/nulos em `CWL vs CWS` e na convergencia cruzada orientam analises futuras a priorizar coortes maiores, fenotipos continuos (% perda de peso) e controles de cancer peso-estavel.

---

## 8. Mapa de Artefatos Gerados (`86` arquivos em `resultados/`)

- **Scripts e ambiente:** `scripts/rodar_piloto.py`, `scripts/piloto_utils.py`, `scripts/piloto_00_metadados.py`, `scripts/piloto_01_qc.py`, `scripts/piloto_02_de.py`, `scripts/piloto_03_vias.py`, `scripts/piloto_04_convergencia.py`, `requirements.txt`.
- **Logs e resumos JSON:** `resultados/execucao_piloto.log`, `resultados/resumo_piloto_consolidado.json`.
- **QC e metadados (`resultados/qc/`):** `gse133979_metadados.tsv`, `gse131835_doadores.tsv`, `mapeamento_gse131835_ensg_hgnc.tsv`, `pca_associacoes_*.tsv`.
- **Expressao diferencial (`resultados/de/`):** `37` tabelas TSV cobrindo todos os contrastes principais, ajustes por sexo/idade/IMC, estratos por sexo, sensibilidades `S1`–`S3`, controle positivo pareado `VAT vs SAT` e interacao `deposito × grupo`.
- **Vias (`resultados/vias/`):** `cobertura_paineis.tsv`, `escores_z_*.tsv`, `testes_escores_vias.tsv`, `testes_vias_vat_vs_sat_e_interacao.tsv`, `enriquecimento_competitivo_gsea.tsv`.
- **Convergencia e candidatos (`resultados/candidatos/`):** `candidatos_superficie_secretoma_exploratorio.tsv`, `h2_correlacoes_pareadas_escores.tsv`, `resumo_modulo4_convergencia.json`.
- **Figuras PNG 300 dpi (`resultados/figuras/`, 24 arquivos validados):** `qc_dist_*.png` (3), `qc_corr_*.png` (3), `pca_*.png` (3), `qc_pca_associacoes.png` (1), `de_volcano_*.png` (9), `vias_heatmap_*.png` (3), `vias_dotplot.png` (1), `convergencia_h2_h3.png` (1).
