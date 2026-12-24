# Catálogo de datasets públicos — Caquexia associada ao câncer em músculo esquelético e tecido adiposo humanos

**Escopo:** levantamento exploratório de datasets públicos de transcriptômica bulk e single-cell em caquexia associada ao câncer.
**Curadoria:** Mattheus Magno. **Data da verificação ao vivo:** 24/12/2026 (horário de Fortaleza, UTC−3).
**Arquivo tabular:** `dados/catalogo_datasets.csv` (UTF-8, 37 linhas = 14 incluídas + 23 excluídas/bloqueadas; 21 colunas).

---

## 1. Resumo executivo

- **Rastreamento:** 12 consultas ao NCBI E-utilities (`db=gds`: *cachexia*, *cachectic*, câncer + perda de peso + músculo/gordura, *muscle wasting*, single-cell + caquexia, sítios musculares específicos) retornando 183 registros GEO únicos, mais 4 consultas ao BioStudies/ArrayExpress. Logs em `dados/auditoria/log_buscas.json` e `log_buscas_extra.json`.
- **Auditoria ao vivo:** 35 séries do GEO (SOFT completo por GSM + listagem e HEAD de `matrix/` e `suppl/`) e 2 estudos do ArrayExpress (JSON + SDRF) foram inspecionados individualmente. Nenhum `*_RAW.tar` foi baixado.
- **Catalogados como relevantes (humanos, músculo esquelético ou tecido adiposo, caquexia associada ao câncer):** 13 acessos, representados em 14 linhas (GSE133979 aparece uma vez por tecido).

| Tecido | bulk RNA-seq | scRNA-seq/snRNA-seq | microarray | Total de acessos |
|---|---|---|---|---|
| Músculo esquelético | 4 (GSE133979, GSE133523, GSE254877, E-MTAB-12781) | 1 (GSE248800, subconjunto humano) | 4 (GSE130563, GSE85017, GSE18832, GSE34111) | 9 |
| Tecido adiposo | 3 (GSE133979, GSE174128, GSE186466) | 0 | 2 (GSE131835, GSE20571) | 5 |
| **Total** | **7** | **1** | **6** | **14 linhas / 13 acessos** |

- **Lacuna importante:** não foi encontrado nenhum dataset humano de **single-cell ou single-nucleus de tecido adiposo** em caquexia oncológica. O único scRNA-seq humano de músculo (GSE248800) tem **1 doador por grupo**. Os scRNA-seq/espaciais humanos maiores encontrados (GSE304841, GSE343070) são de **tecido tumoral pancreático**.
- **Recomendação para o piloto exploratório:** **GSE133979** (bulk RNA-seq pareado músculo reto abdominal + gordura subcutânea) como piloto principal, e **GSE131835** (microarray de gordura visceral + subcutânea, com rótulo explícito caquexia vs peso estável vs controle saudável e metadados clínicos ricos) como piloto complementar de gordura. Ambos já foram baixados e validados (Seção 5).

## 2. Tabela consolidada dos datasets humanos verificados

Contagens = número de amostras (GSM) salvo indicação; verificadas nos metadados `!Sample_*` do SOFT.

### 2.1 Músculo esquelético

| Acesso | Subtecido | Ensaio / plataforma | n total | Caquexia | Controle peso estável (câncer) | Controle sem câncer | Outros | Matriz processada direta | Metadados clínicos (GEO) |
|---|---|---|---|---|---|---|---|---|---|
| **GSE133979** | reto abdominal | bulk RNA-seq AmpliSeq / GPL17303 | 34 | não rotulado (23 PDAC) | 0 | 11 | 0 | sim — VST DESeq2, 2,36 MB | sexo, diagnóstico |
| GSE133523 | reto abdominal | bulk RNA-seq / GPL20301 | 10 | 5 | 0 | 5 | 0 | sim — voom .xlsx, 0,85 MB | só condição |
| GSE254877 | reto abdominal | bulk RNA-seq / GPL24676 | 84 | não rotulado por amostra | não rotulado | 0 | 84 (46 colorretal, 38 pâncreas) | sim — contagens brutas, 3,48 MB | só tecido/tumor |
| GSE130563 | reto abdominal | microarray / GPL17930 | 46 | 17 | 5 (PDAC não caquético) | 16 | 8 (pancreatite crônica) | sim — series_matrix, 6,09 MB | idade, sexo, TNM, % perda de peso, neoadjuvância, sobrevida |
| GSE85017 | reto abdominal | microarray de éxons / GPL17585 | 40 | 21 | 19 | 0 | 0 | sim — series_matrix, 99,1 MB | só grupo |
| GSE18832 | reto abdominal | microarray / GPL9486 | 21 | não rotulado (perda contínua) | não rotulado | 3 | 18 | sim — series_matrix, 0,86 MB | perda de peso, CRP, idade, sexo, IMC |
| GSE34111 | quadríceps | microarray / GPL570 | 30 | não rotulado (perda contínua) | 12 pós-operatórios | 6 | 12 pré-operatórios | sim — series_matrix, 9,22 MB | idade, sexo, IMC, perda de peso, CRP, força, tumor |
| GSE248800 | músculo (CD45−/CD45+) | scRNA-seq 10x / GPL24676 | 6 bibliotecas / 3 doadores | 1 doador | 1 doador | 1 doador | 11 bibliotecas murinas | sim — .h5 por GSM (3,97–32,61 MB) | idade |
| E-MTAB-12781 | vasto lateral | bulk RNA-seq / NovaSeq 6000 | 16 | 8 (NSCLC) | 0 | 8 | 0 | **não** — só FASTQ no ENA | idade, sexo |

### 2.2 Tecido adiposo

| Acesso | Subtecido | Ensaio / plataforma | n total | Caquexia | Controle peso estável (câncer) | Controle sem câncer | Outros | Matriz processada direta | Metadados clínicos (GEO) |
|---|---|---|---|---|---|---|---|---|---|
| **GSE133979** | subcutâneo | bulk RNA-seq AmpliSeq / GPL17303 | 34 | não rotulado (24 PDAC) | 0 | 10 | 0 | sim — VST DESeq2, 2,36 MB | sexo, diagnóstico |
| **GSE131835** | visceral + subcutâneo | microarray Clariom S / GPL26710 | 48 arrays / 24 doadores | 8 doadores (16 arrays) | 8 doadores (16 arrays) | 8 doadores (16 arrays) | 0 | sim — series_matrix, 4,62 MB | idade, sexo, tumor, altura, peso, % perda de peso, áreas/densidades por TC, índice muscular |
| GSE20571 | subcutâneo abdominal | microarray / GPL6244 | 27 | 13 | 14 | 0 | 0 | sim — series_matrix, 2,56 MB | só status nutricional |
| GSE174128 | subcutâneo | RNA-seq / GPL16791 | 16 registros GSM | 6 (+3 "Deadaptor") | 5 (+2 "Deadaptor") | 0 | 5 "Deadaptor" | **não** — só dentro do `*_RAW.tar` (HTTP 404 fora dele) | sexo, estágio |
| GSE186466 | subcutâneo + visceral | RNA-seq / GPL11154 | 6 | 6 | 0 | 0 | 0 | sim — contagens, 2,28 MB | só status |

## 3. Fichas curtas de qualidade, vieses e limitações

- **GSE133979 (PDAC; Zimmers/OHSU; PMID 33923976, Cancers 2021).** Músculo reto abdominal e gordura subcutânea coletados dos mesmos indivíduos (24 PDAC e 11 controles sem câncer; músculo 23 + 11, gordura 24 + 10; 33 doadores pareados; C001 só músculo, S021 só gordura). *Viéses:* (i) o GEO rotula apenas **PDAC vs controle sem câncer** — o artigo informa que perda de peso autorreferida e composição corporal por TC definiram o status de caquexia, mas isso não está por amostra no GEO; (ii) a idade diferiu significativamente entre controle e PDAC (o próprio artigo analisa o efeito da idade com GSE9676); (iii) painel AmpliSeq (transcriptoma alvo) em Ion Torrent, alinhado a hg19. *Matriz:* valores **não inteiros** (mín. 3,66; máx. 18,50), ou seja, contagens com estabilização de variância do DESeq2, embora o campo do GEO diga "raw counts" → usar **limma/limma-trend**, não DESeq2/edgeR.
- **GSE131835 (câncer esofagogástrico; PMID 32232960, JCSM 2020).** 24 doadores (8 caquéticos com perda de peso = CWL, 8 com câncer e peso estável = CWS, 8 controles saudáveis de nefrectomia de doador), gordura visceral e subcutânea → 48 arrays, 8 por depósito × grupo. Caquexia definida como >2% de perda de peso + baixa muscularidade por TC. *Pontos fortes:* rótulo explícito de caquexia **e** controle com câncer de peso estável; metadados clínicos/TC mais ricos do catálogo. *Limitações:* microarray (não RNA-seq); depósitos pareados exigem bloqueio por doador; um doador CWS aparece com peso 115 kg (SC_CWS_1, VIS_CWS_2) e 88 kg (VIS_CWS_1) — possível duplicata ou erro de digitação, verificar antes de modelar; grafia "CONTROl" em uma amostra. Normalização SCAN com CDF Brainarray Ensembl (valores log).
- **GSE133523 (PDAC; PMID 31390573).** Bulk RNA-seq com rótulo explícito (5 caquéticos vs 5 controles sem câncer), matriz voom em .xlsx. n pequeno e nenhum metadado clínico.
- **GSE130563 (PDAC; PMID 31769424).** Microarray com 4 grupos bem definidos e clínica rica (perda de peso, TNM, sobrevida). Melhor alternativa de **músculo** caso se aceite microarray ou quiser validação com rótulo explícito. Controles sem câncer são pacientes cirúrgicos benignos, alguns com perda de peso.
- **GSE85017 (PMID 28058815/28984045).** Microarray de éxons, 21 caquéticos vs 19 não caquéticos (com câncer). Sobreposição de 40 pacientes com a série de miRNA GSE75473 → não são coortes independentes.
- **GSE18832 e GSE34111.** Microarrays clássicos com perda de peso contínua, sem rótulo binário de caquexia; GSE34111 é pareado pré/pós-resseção.
- **GSE254877 (PMID 40931079, Nature 2025).** Maior bulk RNA-seq de músculo (n=84) com contagens brutas, mas sem controle e sem rótulo de caquexia por amostra (subtipos moleculares definidos no artigo).
- **GSE248800 (PMID 39475511).** Único scRNA-seq humano de músculo; 1 doador por grupo (idades 68/76/86), cada um em frações CD45− e CD45+; sem replicação biológica.
- **E-MTAB-12781.** Bulk RNA-seq de vasto lateral (8 NSCLC caquéticos vs 8 controles saudáveis), mas só FASTQ brutos depositados.
- **GSE20571 (PMID 20407445).** Gordura subcutânea, 13 caquexia vs 14 peso estável, só status nutricional como metadado.
- **GSE174128.** RNA-seq de gordura subcutânea; matriz processada só dentro do `*_RAW.tar` → bloqueado pelas regras.
- **GSE186466.** 6 amostras de 3 pacientes caquéticos, sem comparador; anotação de genoma cita mm9 (provável erro).
- **Alertas de batch/plataforma para meta-análise:** mistura de AmpliSeq, RNA-seq Illumina e cinco plataformas de microarray; controles heterogêneos (sem câncer cirúrgico, saudável, câncer com peso estável); músculos diferentes (reto abdominal, quadríceps, vasto lateral); sobreposição de pacientes entre GSE85017 e GSE75473.

## 4. Recomendação para o piloto exploratório

### 4.1 Piloto principal — **GSE133979** (bulk RNA-seq, músculo + gordura pareados)
- **Por quê:** único acesso bulk RNA-seq humano que cobre **os dois tecidos de interesse** (músculo e gordura) nos mesmos doadores, com n razoável (músculo 23 PDAC vs 11 controles; gordura 24 PDAC vs 10 controles), matrizes processadas pequenas e diretamente baixáveis, e permite explorar o eixo músculo–gordura (proteólise/lipólise) de forma pareada. É adequado para QC, PCA/checagem de lote (sexo, tecido), expressão diferencial exploratória com limma e enriquecimento de vias.
- **Duas ressalvas que devem ficar explícitas no relatório do piloto:**
  1. **Rótulo no GEO = PDAC vs controle sem câncer**, não "caquexia vs peso estável". Não há grupo de câncer com peso estável; o status de caquexia por paciente só pode ser recuperado do artigo/suplementos, se disponível.
  2. **Valores transformados (VST do DESeq2)**, não contagens brutas → não usar métodos que exigem contagens inteiras.
- **Harmonização necessária:** na matriz de gordura, a coluna do controle C017 está nomeada apenas `C017` (corresponde a `C017_Adipose` no SOFT).

### 4.2 Piloto complementar — **GSE131835** (microarray, gordura visceral + subcutânea)
- **Por quê:** rótulo explícito de **caquexia (CWL) vs câncer com peso estável (CWS) vs controle saudável**, 8 doadores por grupo, dois depósitos adiposos pareados e os metadados clínicos mais completos do catálogo (% perda de peso, IMC derivável, áreas e densidades por TC, índice muscular). Serve para testar o contraste específico de caquexia que falta em GSE133979 e para análises de vias de lipólise com covariáveis clínicas.
- **Limitações:** microarray; medidas repetidas por doador (bloqueio); checar o doador CWS com peso divergente.

### 4.3 Alternativas consideradas
- **GSE130563** (músculo, microarray): melhor opção de músculo com rótulo explícito de caquexia e clínica rica; recomendado como validação se microarray for aceito.
- **GSE133523** (músculo, bulk RNA-seq): rótulo explícito, mas apenas 5 vs 5 e sem metadados clínicos.
- **GSE20571** (gordura, microarray): 13 vs 14, útil como validação independente.

## 5. Arquivos do piloto baixados e validados

Download executado com `scripts/baixar_datasets.py` (bloqueio de `*_RAW.tar`, espaço livre ≥ 4,0 GB, HEAD prévio, SHA-256). Validação estrutural em `dados/raw/validacao_piloto.json` (sem análise de desfecho).

| Arquivo | Bytes | SHA-256 |
|---|---|---|
| `dados/raw/GSE133979/GSE133979_Rectus_Abdominis_Muscle_variance_stabilized_counts.txt.gz` | 2.356.880 | `0cad5a6c5b3f739617e4431ece1c2d3881e650ae5489fe6e1082e0012e3cf1f4` |
| `dados/raw/GSE133979/GSE133979_Subcutaneous_adipose_variance_stabilized_counts.txt.gz` | 2.363.687 | `e1aaa2cd470dd712f2a61335d1e79353fc2fd51d6c2e03d11f8648726f232773` |
| `dados/raw/GSE133979/GSE133979_series_matrix.txt.gz` | 5.054 | `0b0359dd3ae6183aef3a0213b5ab15f71e58aeabdf2fb92b7a93db96d26361a6` |
| `dados/raw/GSE133979/GSE133979_family.soft.gz` | 5.844 | `849fd304cdc32f4fae37b57ccf21a415064d886b5b889d21330b6bd85bbd6ceb` |
| `dados/raw/GSE131835/GSE131835_series_matrix.txt.gz` | 4.616.084 | `b9656c8cac110909047ad3305500ae8918e9131fdc3bc199c613e32b014fe4ce` |
| `dados/raw/GSE131835/GSE131835_family.soft.gz` | 7.971.120 | `de6d7be3abfe7fde142435c9f5f587dc2a2f6fef02e4b8e1f8c93a8eea4cefae` |

Resultado da validação:
- **GSE133979 músculo:** 14.175 genes × 34 amostras; 34/34 colunas casam com os títulos do SOFT; 0 genes duplicados; 0 valores ausentes ou não numéricos.
- **GSE133979 gordura:** 12.908 genes × 34 amostras; 33/34 colunas casam diretamente e a 34ª é `C017` = `C017_Adipose`; 0 ausentes.
- **GSE131835:** 17.710 sondas × 48 amostras; 48/48 colunas GSM casam com o SOFT; 0 ausentes.
- Todos os tamanhos conferem com o HEAD, todos os gzip estão íntegros e os SHA-256 recalculados conferem com o manifesto.

## 6. Séries relevantes excluídas ou com bloqueio de acesso

| Acesso | Motivo |
|---|---|
| GSE174128 | matriz processada apenas dentro de `GSE174128_RAW.tar` (arquivos por GSM retornam HTTP 404 fora do tar) — bloqueio pelas regras |
| E-MTAB-12781 | sem matriz processada; apenas FASTQ (ENA) |
| GSE304841 | scRNA-seq de **tumor** pancreático (Rds de 2,03 GB) |
| GSE343070 | transcriptômica espacial Xenium de **tumor** pancreático (h5ad de 17,6 GB) |
| GSE304842 | 3 registros agregados; RDS de músculo humano sem metadados de grupo por amostra |
| GSE248800 (parte murina) | 11 bibliotecas de camundongo |
| GSE292052 / GSE292053 | rato / super-série |
| GSE183613 / GSE184829 | camundongo / xenoenxerto de melanoma |
| GSE254878, GSE75473, GSE239524, GSE221666 | miRNA/small RNA (GSE75473 sobreposta a GSE85017) |
| GSE80080, GSE151591, GSE80142, GSE113110, GSE210541, GSE210542, GSE253054, GSE289579, GSE342699 | in vitro / linhagens celulares / cardiomiócitos iPSC |
| GSE267846 | tecido tumoral de cólon |
| GSE84954 | doença hepática terminal pediátrica (não oncológica) |
| E-MTAB-15063 | camundongo, obesidade |

Nenhuma série relevante exigiu acesso controlado dbGaP/EGA. Os depositantes de GSE304841/GSE304842 informam que dados brutos humanos irão para o GSA (China).

## 7. Reprodutibilidade

- Busca: `scripts/busca_geo.py`, `scripts/busca_geo_extra.py`, `scripts/listar_sumarios.py`.
- Auditoria por série: `scripts/auditar_series.py` (SOFT + listagens + HEAD), `scripts/tabela_amostras.py`, `scripts/contar_grupos.py`, `scripts/resumir_amostras.py`. Saídas em `dados/auditoria/`.
- Catálogo: `scripts/gerar_catalogo.py` → `dados/catalogo_datasets.csv`.
- Download do piloto: `python3 scripts/baixar_datasets.py --datasets GSE133979 GSE131835 --outdir dados/raw`.
- Validação: `scripts/validar_piloto.py` → `dados/raw/validacao_piloto.json`.
- Manifesto com SHA-256: `dados/raw/manifesto_piloto.json`.
- Licença/termos: dados do GEO/NCBI são de acesso público; o NCBI não impõe restrição geral de uso, mas a citação dos estudos originais (PMIDs acima) é obrigatória. Dados de pacientes são desidentificados nos metadados públicos.
- Limitações da curadoria: contagens de grupo baseadas nos rótulos do GEO; definições clínicas de caquexia vêm dos artigos quando citadas; não foi feita nenhuma análise de expressão.
