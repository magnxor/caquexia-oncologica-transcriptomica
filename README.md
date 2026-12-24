# Caquexia oncológica: datasets públicos e pipeline piloto de transcriptômica

Levantamento de **datasets públicos de transcriptômica de músculo esquelético e tecido adiposo humanos em caquexia associada ao câncer**, acompanhado de um **piloto exploratório reproduzível em Python** sobre dois desses datasets, `GSE133979` e `GSE131835`.

Trabalho de **Mattheus Magno** (Engenharia Elétrica, UFMA).

> **Todos os parâmetros, filtros, painéis de genes e contrastes deste repositório são exploratórios.** Nada aqui é resultado confirmatório, e nenhuma interpretação biológica é proposta como definitiva.

---

## 1. O que há neste repositório

1. **Catálogo curado** de datasets públicos humanos de músculo esquelético e tecido adiposo em caquexia associada ao câncer: [`dados/catalogo_datasets.md`](dados/catalogo_datasets.md) e [`dados/catalogo_datasets.csv`](dados/catalogo_datasets.csv).
2. **Piloto exploratório reproduzível** em dois datasets: `GSE133979` (bulk RNA-seq, músculo reto abdominal e gordura subcutânea pareados) e `GSE131835` (microarray, gordura visceral e subcutânea).
3. **Resultados completos do piloto** em [`resultados/`](resultados/): controle de qualidade, tabelas de expressão diferencial, escores de assinaturas de vias, convergência entre tecidos e estudos, e 24 figuras em 300 dpi. O relatório técnico detalhado está em [`resultados/relatorio_piloto.md`](resultados/relatorio_piloto.md).

## 2. Catálogo de datasets

Verificação ao vivo no GEO/NCBI e no ArrayExpress em 24/12/2026.

- 12 consultas ao NCBI E-utilities (`db=gds`) retornaram 183 registros GEO únicos, mais 4 consultas ao BioStudies/ArrayExpress. Foram inspecionadas individualmente 35 séries do GEO e 2 estudos do ArrayExpress.
- **13 acessos humanos** foram catalogados como relevantes, em 14 linhas (o `GSE133979` aparece uma vez por tecido):
  - **Músculo esquelético (9 acessos):** bulk RNA-seq `GSE133979`, `GSE133523`, `GSE254877`, `E-MTAB-12781`; scRNA-seq `GSE248800` (subconjunto humano); microarray `GSE130563`, `GSE85017`, `GSE18832`, `GSE34111`.
  - **Tecido adiposo (5 acessos):** bulk RNA-seq `GSE133979`, `GSE174128`, `GSE186466`; microarray `GSE131835`, `GSE20571`.
- **Lacuna registrada:** não foi encontrado dataset humano de single-cell ou single-nucleus de tecido adiposo em caquexia oncológica, e o único scRNA-seq humano de músculo (`GSE248800`) tem 1 doador por grupo.
- Nenhum arquivo `*_RAW.tar` foi baixado; o script de download recusa esse tipo de arquivo.
- As exclusões (séries de tumor, murinas, de miRNA, in vitro, ou sem matriz processada direta) estão documentadas no catálogo.

## 3. Figuras do piloto

**PCA do `GSE131835`:** separação clara entre gordura visceral (VAT) e subcutânea (SAT), usada como controle positivo.

![PCA GSE131835 VAT vs SAT](resultados/figuras/pca_gse131835_vat_sat_grupos.png)

**Volcano do `GSE133979`, gordura subcutânea, PDAC vs controle.** Os genes em vermelho pertencem às 14 assinaturas de vias avaliadas no piloto.

![Volcano GSE133979 SAT](resultados/figuras/de_volcano_gse133979_sat_nao_ajustado.png)

**Convergência entre tecidos (H2) e entre estudos (H3):** em ambos os casos a correlação observada fica dentro da distribuição nula obtida por permutação no nível do doador.

![Convergência H2 e H3](resultados/figuras/convergencia_h2_h3.png)

## 4. Principais resultados do piloto

Os números vêm de [`resultados/resumo_piloto_consolidado.json`](resultados/resumo_piloto_consolidado.json) e do [relatório técnico](resultados/relatorio_piloto.md).

### 4.1 Controles de qualidade
- Os 6 arquivos de entrada conferem em SHA-256 com o manifesto de download.
- O estimador (OLS + *t* moderada empirical Bayes) ficou calibrado sob hipótese nula simulada (KS p = 0,8406 no desenho do `GSE133979` e 0,9015 no do `GSE131835`).
- Controle positivo no `GSE131835`: a comparação pareada VAT vs SAT por doador deu 2.756 genes com q < 0,05.

### 4.2 `GSE133979` (PDAC vs controle sem câncer)
- SAT: 3.057 genes com q < 0,05 (3.040 com ajuste por sexo). Músculo: 53 genes com q < 0,05 (77 com ajuste por sexo).
- **Ressalva:** no GEO, o contraste é PDAC vs controle sem câncer, e não caquexia vs câncer com peso estável. Ele mistura efeito do tumor, da caquexia e da idade, e a idade não está disponível por amostra.

### 4.3 `GSE131835` (CWL = câncer com perda de peso; CWS = câncer com peso estável; CONTROL = controles saudáveis)
- No contraste específico de caquexia, **CWL vs CWS**, nenhum gene individual atingiu q < 0,10 em VAT ou SAT (menor q: 0,736 em VAT e 0,769 em SAT), inclusive nas análises de sensibilidade e com ajuste por idade e sexo.
- Em VAT, há alterações amplas contra os controles: CWL vs CONTROL com 2.123 genes com q < 0,05 e CWS vs CONTROL com 886.

### 4.4 Hipóteses exploratórias H1, H2 e H3
- **H1 (assinatura adiposa específica da caquexia): não sustentada como assinatura específica de caquexia.** O único achado apontado foi o escore da assinatura S09 (citocinas/quimiocinas) em VAT, CWL vs CWS (Δ = +0,677, p_perm = 0,0020, q global = 0,078). Porém, a diferença vem principalmente de S09 estar **mais baixo em CWS** (média −0,435) do que em CONTROL (+0,138), enquanto CWL (+0,242) não difere de CONTROL (p = 0,798). Leitura adotada: resultado exploratório ambíguo, dirigido pela supressão de S09 em CWS. A saída do pipeline ainda registra o rótulo `SUPORTE_EXPLORATORIO_H1`, porque ele segue apenas o critério operacional; a leitura acima prevalece.
- **H2 (coordenação músculo ↔ SAT em PDAC, `GSE133979`): refutação exploratória.** ρ = +0,121 em 12.653 genes compartilhados, p permutado no nível do doador = 0,791.
- **H3 (convergência em SAT entre `GSE131835` CWL vs CWS e `GSE133979`): refutação exploratória.** ρ = +0,086 em 10.246 genes comuns, p_perm = 0,375.

### 4.5 Lista de genes aumentados
A tabela [`resultados/candidatos/candidatos_superficie_secretoma_exploratorio.tsv`](resultados/candidatos/candidatos_superficie_secretoma_exploratorio.tsv), apesar do nome do arquivo, **não é uma lista de candidatos de superfície ou secretoma**. É uma lista bruta de 274 genes aumentados e detectáveis (q < 0,10 e efeito ≥ 0,5), dos quais 100 estão marcados como convergentes em SAT. Qualquer gene dessa lista é, no máximo, uma hipótese para etapas posteriores, já que mRNA não equivale a proteína de superfície ou secretada.

## 5. Limitações e ressalvas

1. **Confundidor anatômico no `GSE131835`.** O protocolo de amostra no GEO diz: *"Visceral fat was sampled from the greater omentum in cancer patients and perinephric fat from the transplant donors"*. Em VAT, as comparações contra CONTROL confundem câncer e idade com o **sítio anatômico** (omento nos pacientes com câncer vs gordura perirrenal nos doadores de rim). Isso **não afeta o contraste CWL vs CWS**.
2. **Idade.** No `GSE131835`, os controles são mais jovens (mediana 51 anos) que CWL (mediana 70 anos), com n = 7–8 por grupo. No `GSE133979`, a idade não está no GEO.
3. **Metadados do `GSE131835`.** Há um perfil ambíguo de 4 arrays (`D_CWS_06`) e um doador com peso divergente (88 vs 115 kg, `D_CWS_03`), tratados por colapso e pelas sensibilidades S1–S3.
4. **Plataformas diferentes** (AmpliSeq VST vs microarray Clariom S).
5. **Tamanho amostral.** O piloto usa dois estudos com n pequeno. Os resultados nulos sugerem priorizar coortes maiores, fenótipos contínuos (% de perda de peso) e controles com câncer e peso estável.
6. **Figura `vias_dotplot.png`.** Os rótulos do eixo x se sobrepõem; a figura precisa de ajuste antes de ser usada em apresentações.

## 6. Estrutura do repositório

```
.
├── README.md
├── requirements.txt              numpy, scipy, pandas, matplotlib (versões fixadas)
├── dados/
│   ├── catalogo_datasets.md      catálogo curado (texto)
│   ├── catalogo_datasets.csv     catálogo tabular (37 linhas, 21 colunas)
│   ├── auditoria/series/         metadados por amostra de GSE131835 e GSE133979 usados pelo piloto
│   ├── referencia/               tabela Ensembl 116 → símbolo HGNC usada no mapeamento
│   └── raw/                      matrizes do GEO (não versionadas; geradas pelo script de download)
├── scripts/
│   ├── baixar_datasets.py        download das matrizes processadas do piloto
│   ├── validar_piloto.py         validação estrutural das matrizes
│   ├── rodar_piloto.py           orquestrador do piloto (módulos 0 a 4)
│   ├── piloto_00_metadados.py … piloto_04_convergencia.py, piloto_utils.py
│   └── busca_geo*.py, auditar_series.py, gerar_catalogo.py, …   curadoria do catálogo
└── resultados/
    ├── relatorio_piloto.md       relatório técnico do piloto
    ├── resumo_piloto_consolidado.json
    ├── qc/  de/  vias/  candidatos/
    └── figuras/                  24 figuras PNG (300 dpi)
```

## 7. Como reproduzir

Ambiente usado: Python 3.13.5 com as versões fixadas em `requirements.txt`.

```bash
git clone https://github.com/magnxor/caquexia-oncologica-transcriptomica.git
cd caquexia-oncologica-transcriptomica
python3 -m pip install -r requirements.txt

# 1. Baixar as matrizes processadas do piloto (GSE133979 e GSE131835) para dados/raw
python3 scripts/baixar_datasets.py --datasets GSE133979 GSE131835 --outdir dados/raw

# 2. (Opcional) Validar a estrutura das matrizes
python3 scripts/validar_piloto.py

# 3. Rodar o piloto completo
PYTHONDONTWRITEBYTECODE=1 python3 scripts/rodar_piloto.py --seed 20261224
```

O script de download recusa arquivos `*_RAW.tar`, aborta se o espaço livre em disco ficar abaixo de 4,0 GB, recusa arquivos acima de 200 MB e grava o SHA-256 de cada arquivo em `dados/raw/manifesto_piloto.json`. A execução completa leva cerca de 3 minutos e gera os resultados em `resultados/`. Os caminhos são relativos à raiz do repositório, e a tabela de referência Ensembl/HGNC já está incluída em `dados/referencia/`.

## 8. Dados e citação

Os dados vêm do GEO/NCBI, de acesso público. Ao reutilizar, cite os estudos originais indicados no catálogo (por exemplo, PMID 33923976 para `GSE133979` e PMID 32232960 para `GSE131835`).
