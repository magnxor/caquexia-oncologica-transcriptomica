#!/usr/bin/env python3
"""Gera dados/catalogo_datasets.csv a partir da curadoria auditada ao vivo (GEO SOFT/FTP, BioStudies/ArrayExpress).
Contagens = verificadas nos metadados de amostra (SOFT !Sample_*) em 24/12/2026. Tamanhos = Content-Length via HEAD."""
import os
import csv
GEO_S = "https://ftp.ncbi.nlm.nih.gov/geo/series/"
GEO_G = "https://ftp.ncbi.nlm.nih.gov/geo/samples/"
MB = lambda b: f"{b/1e6:.2f}"
cols = ["accession","repositorio","status_curadoria","tecido","subtecido","tipo_cancer","tipo_ensaio","plataforma","n_total",
        "n_caquexia","n_controle_peso_estavel","n_controle_nao_cancer","n_outros","metadados_clinicos_disponiveis",
        "matriz_processada_direta","arquivo_matriz_url","tamanho_matriz_mb","pmid","ano","recomendado_piloto","observacoes_qc"]
R = []
def add(**k):
    R.append({c: k.get(c, "") for c in cols})

# ---------------- INCLUIDOS: musculo esqueletico humano ----------------
add(accession="GSE133979 (musculo)", repositorio="GEO/NCBI", status_curadoria="incluido", tecido="musculo esqueletico", subtecido="reto abdominal",
    tipo_cancer="adenocarcinoma ductal pancreatico (PDAC)", tipo_ensaio="bulk RNA-seq (Ion AmpliSeq Transcriptome, alvo de ~20 mil genes)", plataforma="GPL17303 (Ion Torrent Proton)",
    n_total=34, n_caquexia="nao_rotulado_no_GEO (23 PDAC)", n_controle_peso_estavel=0, n_controle_nao_cancer=11, n_outros=0,
    metadados_clinicos_disponiveis="GEO: sexo, diagnostico, tecido. Artigo (PMID 33923976): perda de peso autorreferida e composicao corporal por TC definiram caquexia; idade diferiu entre controle e PDAC",
    matriz_processada_direta="sim", arquivo_matriz_url=GEO_S+"GSE133nnn/GSE133979/suppl/GSE133979_Rectus_Abdominis_Muscle_variance_stabilized_counts.txt.gz",
    tamanho_matriz_mb=MB(2356880), pmid="33923976", ano="2021", recomendado_piloto="sim (musculo; pareado com a gordura da mesma serie)",
    observacoes_qc="34 colunas x 14.175 genes; 100% das colunas casam com titulos SOFT. Valores NAO inteiros (min 3,66; max 18,50) = contagens com estabilizacao de variancia do DESeq2, apesar de o GEO dizer 'raw counts': usar limma, nao DESeq2/edgeR. Ressalva 1: no GEO o contraste e PDAC vs controle sem cancer. Ressalva 2: valores transformados. Doador C001 so tem musculo (33 doadores pareados musculo-gordura). Plataforma AmpliSeq (painel) difere de RNA-seq de transcriptome total.")
add(accession="GSE133523", repositorio="GEO/NCBI", status_curadoria="incluido", tecido="musculo esqueletico", subtecido="reto abdominal",
    tipo_cancer="cancer pancreatico (PDAC, conforme resumo da serie)", tipo_ensaio="bulk RNA-seq", plataforma="GPL20301 (Illumina HiSeq 4000)",
    n_total=10, n_caquexia=5, n_controle_peso_estavel=0, n_controle_nao_cancer=5, n_outros=0,
    metadados_clinicos_disponiveis="apenas condicao (control/cachectic); sem idade/sexo/perda de peso no GEO",
    matriz_processada_direta="sim", arquivo_matriz_url=GEO_S+"GSE133nnn/GSE133523/suppl/GSE133523_TalbertHumanVoom.xlsx",
    tamanho_matriz_mb=MB(850812), pmid="31390573", ano="2019", recomendado_piloto="nao (alternativa: rotulo explicito, mas n=5 vs 5 e sem metadados clinicos)",
    observacoes_qc="Planilha 'Voom' com 13.407 genes x 10 amostras (MC1-5 controles nao oncologicos; ML1-5 caqueticos). Valores voom (log2), nao contagens brutas. Controle descrito como 'non cancer control patient'.")
add(accession="GSE254877", repositorio="GEO/NCBI", status_curadoria="incluido_com_ressalva", tecido="musculo esqueletico", subtecido="reto abdominal",
    tipo_cancer="colorretal (46) e pancreatico (38)", tipo_ensaio="bulk RNA-seq (transcriptoma total)", plataforma="GPL24676 (Illumina NovaSeq 6000)",
    n_total=84, n_caquexia="nao_rotulado_por_amostra", n_controle_peso_estavel="nao_rotulado_por_amostra", n_controle_nao_cancer=0, n_outros=84,
    metadados_clinicos_disponiveis="apenas tecido e tipo de tumor no titulo; subtipos moleculares e dados clinicos nao depositados por amostra",
    matriz_processada_direta="sim", arquivo_matriz_url=GEO_S+"GSE254nnn/GSE254877/suppl/GSE254877_raw_counts.txt.gz",
    tamanho_matriz_mb=MB(3482510), pmid="40931079", ano="2025", recomendado_piloto="nao (sem grupo comparador rotulado)",
    observacoes_qc="Contagens brutas (inteiras), colunas AB_1..AB_84 + coluna 'type'; primeira linha traz nomes de BAM. Todos pacientes com cancer; caquexia definida no artigo por subtipo molecular (intNMF), nao por amostra no GEO. Subserie de GSE292053. Util para heterogeneidade/subtipos, nao para contraste caquexia vs controle.")
add(accession="GSE130563", repositorio="GEO/NCBI", status_curadoria="incluido", tecido="musculo esqueletico", subtecido="reto abdominal",
    tipo_cancer="adenocarcinoma ductal pancreatico (PDAC)", tipo_ensaio="microarray", plataforma="GPL17930 (Affymetrix HG U133 Plus 2 com CDF Brainarray Entrez)",
    n_total=46, n_caquexia=17, n_controle_peso_estavel=5, n_controle_nao_cancer=16, n_outros="8 (pancreatite cronica)",
    metadados_clinicos_disponiveis="diagnostico, sexo, TNM, % perda de peso em 6 meses, idade, terapia neoadjuvante, sobrevida pos-cirurgia",
    matriz_processada_direta="sim (series_matrix)", arquivo_matriz_url=GEO_S+"GSE130nnn/GSE130563/matrix/GSE130563_series_matrix.txt.gz",
    tamanho_matriz_mb=MB(6087845), pmid="31769424; 33527776; 40349340", ano="2019", recomendado_piloto="nao (forte alternativa de musculo: rotulo explicito + clinica rica, mas microarray)",
    observacoes_qc="Grupos pelo titulo da amostra: 17 'Cachectic PDAC', 5 'Non-cachectic PDAC' (perda de peso 0), 16 'Non-cancer control', 8 'Pancreatitis'. RMA gene-level. 2 caqueticos com TNM Stage IV. Controles sem cancer sao pacientes cirurgicos benignos (IPMN, colecistite etc.), alguns com perda de peso (ate 11,1%). RAW.tar de 354 MB existe e NAO foi baixado.")
add(accession="GSE85017", repositorio="GEO/NCBI", status_curadoria="incluido", tecido="musculo esqueletico", subtecido="reto abdominal",
    tipo_cancer="pancreas e colorretal (tipos informados na serie irma GSE75473)", tipo_ensaio="microarray de exons (splicing alternativo)", plataforma="GPL17585 (Affymetrix Human Exon 1.0 ST)",
    n_total=40, n_caquexia=21, n_controle_peso_estavel=19, n_controle_nao_cancer=0, n_outros=0,
    metadados_clinicos_disponiveis="apenas grupo no titulo; sem idade/sexo/perda de peso no GEO",
    matriz_processada_direta="sim (series_matrix em nivel de exon/transcrito)", arquivo_matriz_url=GEO_S+"GSE850nnn/GSE85017/matrix/GSE85017_series_matrix.txt.gz",
    tamanho_matriz_mb=MB(99099675), pmid="28058815; 28984045", ano="2017", recomendado_piloto="nao",
    observacoes_qc="21 'Cachectic cases' vs 19 'Non-Cachectic controls' (controles = pacientes com cancer nao caqueticos). Series_matrix de 99 MB em nivel de exon. Os 40 IDs de paciente entre colchetes coincidem com GSE75473 (miRNA) -> coorte sobreposta, nao independente.")
add(accession="GSE18832", repositorio="GEO/NCBI", status_curadoria="incluido_com_ressalva", tecido="musculo esqueletico", subtecido="reto abdominal",
    tipo_cancer="cancer do trato gastrointestinal alto (UGI)", tipo_ensaio="microarray", plataforma="GPL9486 (Affymetrix HG U133 Plus 2.0)",
    n_total=21, n_caquexia="nao_rotulado (perda de peso continua)", n_controle_peso_estavel="nao_rotulado", n_controle_nao_cancer=3, n_outros=18,
    metadados_clinicos_disponiveis="status da doenca, % perda de peso, CRP, idade, sexo, IMC",
    matriz_processada_direta="sim (series_matrix)", arquivo_matriz_url=GEO_S+"GSE188nnn/GSE18832/matrix/GSE18832_series_matrix.txt.gz",
    tamanho_matriz_mb=MB(863080), pmid="20193046", ano="2010", recomendado_piloto="nao",
    observacoes_qc="18 pacientes UGI com perda de peso de -0,5% a 22,4% e 3 controles sem cancer. Sem rotulo binario de caquexia; util como analise continua por perda de peso/CRP. RMA.")
add(accession="GSE34111", repositorio="GEO/NCBI", status_curadoria="incluido_com_ressalva", tecido="musculo esqueletico", subtecido="quadriceps (vasto lateral)",
    tipo_cancer="esofago, pancreas, estomago (trato gastrointestinal alto)", tipo_ensaio="microarray", plataforma="GPL570 (Affymetrix HG U133 Plus 2.0)",
    n_total=30, n_caquexia="nao_rotulado (perda de peso continua)", n_controle_peso_estavel="12 pos-operatorios (livres de doenca)", n_controle_nao_cancer=6, n_outros="12 pre-operatorios",
    metadados_clinicos_disponiveis="condicao, idade, sexo, IMC, perda de peso em relacao ao habitual, CRP, altura, peso, forca de quadriceps, passos/dia, tumor",
    matriz_processada_direta="sim (series_matrix)", arquivo_matriz_url=GEO_S+"GSE34nnn/GSE34111/matrix/GSE34111_series_matrix.txt.gz",
    tamanho_matriz_mb=MB(9221732), pmid="22452944", ano="2012", recomendado_piloto="nao",
    observacoes_qc="Desenho pareado pre/pos-resseccao (12+12) + 6 controles saudaveis. Medidas repetidas exigem modelo pareado. Sem rotulo binario de caquexia.")
add(accession="GSE248800 (subconjunto humano)", repositorio="GEO/NCBI", status_curadoria="incluido_com_ressalva", tecido="musculo esqueletico", subtecido="musculo esqueletico (fracoes CD45- e CD45+)",
    tipo_cancer="adenocarcinoma ductal pancreatico (PDAC)", tipo_ensaio="scRNA-seq (10x Genomics)", plataforma="GPL24676 (Illumina NovaSeq 6000)",
    n_total="6 bibliotecas humanas (3 doadores)", n_caquexia="1 doador (2 bibliotecas)", n_controle_peso_estavel="1 doador PDAC estavel (2 bibliotecas)", n_controle_nao_cancer="1 doador controle (2 bibliotecas)", n_outros="11 bibliotecas murinas",
    metadados_clinicos_disponiveis="idade (68, 76, 86 anos), tecido",
    matriz_processada_direta="sim (HDF5 por GSM em geo/samples; nao exposto em geo/series/.../suppl, que so lista o RAW.tar)",
    arquivo_matriz_url=GEO_G+"GSM7920nnn/GSM7920254/suppl/GSM7920254_S70_raw_feature_bc_matrix.h5", tamanho_matriz_mb="6 arquivos; 3,97 a 32,61 MB cada",
    pmid="39475511", ano="2024", recomendado_piloto="nao",
    observacoes_qc="Unico scRNA-seq humano de musculo em caquexia encontrado, mas n=1 doador por grupo -> sem replicacao biologica. Serie mista humano/camundongo. RAW.tar de 411 MB NAO baixado.")
add(accession="E-MTAB-12781", repositorio="ArrayExpress/BioStudies", status_curadoria="incluido_com_bloqueio_de_matriz", tecido="musculo esqueletico", subtecido="vasto lateral",
    tipo_cancer="cancer de pulmao de nao pequenas celulas (NSCLC), recem-diagnosticado e sem tratamento", tipo_ensaio="bulk RNA-seq", plataforma="Illumina NovaSeq 6000",
    n_total=16, n_caquexia=8, n_controle_peso_estavel=0, n_controle_nao_cancer=8, n_outros=0,
    metadados_clinicos_disponiveis="idade, sexo, doenca (SDRF)",
    matriz_processada_direta="nao", arquivo_matriz_url="(somente FASTQ no ENA: ERR11039720-ERR11039735)", tamanho_matriz_mb="NA",
    pmid="", ano="2023", recomendado_piloto="nao",
    observacoes_qc="8 NSCLC com caquexia vs 8 controles saudaveis pareados por idade e sexo. Diretorio Files/ do BioStudies contem apenas IDF e SDRF (MINSEQE 'Processed' = '-'): exigiria quantificacao a partir de FASTQ, fora do escopo do piloto.")

# ---------------- INCLUIDOS: tecido adiposo humano ----------------
add(accession="GSE133979 (gordura)", repositorio="GEO/NCBI", status_curadoria="incluido", tecido="tecido adiposo", subtecido="subcutaneo",
    tipo_cancer="adenocarcinoma ductal pancreatico (PDAC)", tipo_ensaio="bulk RNA-seq (Ion AmpliSeq Transcriptome)", plataforma="GPL17303 (Ion Torrent Proton)",
    n_total=34, n_caquexia="nao_rotulado_no_GEO (24 PDAC)", n_controle_peso_estavel=0, n_controle_nao_cancer=10, n_outros=0,
    metadados_clinicos_disponiveis="GEO: sexo, diagnostico, tecido. Artigo: perda de peso e composicao corporal por TC",
    matriz_processada_direta="sim", arquivo_matriz_url=GEO_S+"GSE133nnn/GSE133979/suppl/GSE133979_Subcutaneous_adipose_variance_stabilized_counts.txt.gz",
    tamanho_matriz_mb=MB(2363687), pmid="33923976", ano="2021", recomendado_piloto="sim (gordura pareada ao musculo da mesma serie)",
    observacoes_qc="34 colunas x 12.908 genes; valores transformados (VST DESeq2). A coluna do controle C017 aparece como 'C017' (sem sufixo '_Adipose') -> harmonizar nome. Doador S021 so tem gordura. Mesmas duas ressalvas do musculo.")
add(accession="GSE131835", repositorio="GEO/NCBI", status_curadoria="incluido", tecido="tecido adiposo", subtecido="visceral (intra-abdominal) e subcutaneo",
    tipo_cancer="cancer esofagogastrico (adenocarcinoma esofagico, CEC esofagico, gastrico)", tipo_ensaio="microarray", plataforma="GPL26710 (Affymetrix Clariom S Human, CDF Brainarray Ensembl)",
    n_total="48 arrays (24 doadores)", n_caquexia="8 doadores / 16 arrays (CWL)", n_controle_peso_estavel="8 doadores / 16 arrays (CWS)", n_controle_nao_cancer="8 doadores / 16 arrays (controles saudaveis, nefrectomia de doador)", n_outros=0,
    metadados_clinicos_disponiveis="grupo, tecido, sexo, idade, tumor, altura, peso, % perda de peso (CWL), areas e densidades (TC) de musculo, gordura visceral e subcutanea, indice de musculo esqueletico",
    matriz_processada_direta="sim (series_matrix)", arquivo_matriz_url=GEO_S+"GSE131nnn/GSE131835/matrix/GSE131835_series_matrix.txt.gz",
    tamanho_matriz_mb=MB(4616084), pmid="32232960", ano="2020", recomendado_piloto="sim (gordura com rotulo explicito de caquexia vs peso estavel; piloto secundario/sensibilidade)",
    observacoes_qc="8 arrays por combinacao deposito x grupo (2 depositos x 3 grupos). 48 colunas GSM = 48 amostras SOFT. Normalizado por SCAN (Brainarray), valores log. Depositos pareados por doador -> usar bloqueio por doador (limma duplicateCorrelation). Um doador CWS aparece com peso 115 kg em SC_CWS_1/VIS_CWS_2 e 88 kg em VIS_CWS_1: possivel duplicata tecnica/biologica ou erro de digitacao -> checar antes de modelar. Grafia 'CONTROl' em 1 amostra. Caquexia definida no artigo como >2% de perda de peso + baixa muscularidade por TC.")
add(accession="GSE20571", repositorio="GEO/NCBI", status_curadoria="incluido", tecido="tecido adiposo", subtecido="subcutaneo abdominal",
    tipo_cancer="cancer gastrointestinal", tipo_ensaio="microarray", plataforma="GPL6244 (Affymetrix Human Gene 1.0 ST)",
    n_total=27, n_caquexia=13, n_controle_peso_estavel=14, n_controle_nao_cancer=0, n_outros=0,
    metadados_clinicos_disponiveis="apenas status nutricional (cachexia / weight stable control)",
    matriz_processada_direta="sim (series_matrix)", arquivo_matriz_url=GEO_S+"GSE20nnn/GSE20571/matrix/GSE20571_series_matrix.txt.gz",
    tamanho_matriz_mb=MB(2559881), pmid="20407445", ano="2010", recomendado_piloto="nao (bom conjunto de validacao em gordura)",
    observacoes_qc="13 caquexia vs 14 peso estavel, ambos com cancer GI. PLIER/GCOS.")
add(accession="GSE174128", repositorio="GEO/NCBI", status_curadoria="incluido_com_bloqueio_de_matriz", tecido="tecido adiposo", subtecido="subcutaneo",
    tipo_cancer="gastrico", tipo_ensaio="RNA-seq (inclui ncRNA)", plataforma="GPL16791 (Illumina HiSeq 2500)",
    n_total="16 registros GSM (inclui amostras 'Deadaptor')", n_caquexia="6 titulos Cachexia (+3 'Deadaptor Cachexia')", n_controle_peso_estavel="5 titulos Noncachexia (+2 'Deadaptor Noncachexia')", n_controle_nao_cancer=0, n_outros="5 registros 'Deadapator/Deadaptor'",
    metadados_clinicos_disponiveis="sexo (todos masculinos), estagio tumoral (II/III), status (parcial)",
    matriz_processada_direta="nao", arquivo_matriz_url="(arquivos por GSM listados em filelist.txt estao apenas dentro de GSE174128_RAW.tar; URL direta retorna HTTP 404)", tamanho_matriz_mb="NA",
    pmid="34311131; 34563222", ano="2021", recomendado_piloto="nao",
    observacoes_qc="Desenho declara 3 vs 3; registros adicionais de 2022 incluem duplicatas rotuladas 'Deadaptor'. Matriz so acessivel via RAW.tar (8,7 MB), proibido baixar -> nao utilizavel sob as regras atuais.")
add(accession="GSE186466", repositorio="GEO/NCBI", status_curadoria="incluido_com_ressalva", tecido="tecido adiposo", subtecido="subcutaneo (3) e visceral (3)",
    tipo_cancer="colon", tipo_ensaio="RNA-seq", plataforma="GPL11154 (Illumina HiSeq 2000)",
    n_total=6, n_caquexia=6, n_controle_peso_estavel=0, n_controle_nao_cancer=0, n_outros=0,
    metadados_clinicos_disponiveis="tecido, status (todos caqueticos)",
    matriz_processada_direta="sim", arquivo_matriz_url=GEO_S+"GSE186nnn/GSE186466/suppl/GSE186466_gene_count.txt.gz", tamanho_matriz_mb=MB(2284125),
    pmid="36316707", ano="2022", recomendado_piloto="nao",
    observacoes_qc="Sem grupo comparador (so 3 pacientes caqueticos, SAT vs VAT pareados). Campo de processamento cita genoma mm9 (provavel erro de anotacao; IDs ENSG humanos).")

# ---------------- EXCLUIDOS / BLOQUEADOS ----------------
EXC = [
 ("GSE254878","GEO/NCBI","musculo esqueletico","reto abdominal","colorretal e pancreatico","small RNA-seq (miRNA)","GPL24676",84,"miRNA, nao mRNA; mesmos pacientes de GSE254877",GEO_S+"GSE254nnn/GSE254878/suppl/GSE254878_smallRNAs_raw_counts.txt.gz",MB(228406),"40931079","2025"),
 ("GSE75473","GEO/NCBI","musculo esqueletico","reto abdominal","pancreas e colorretal","small RNA-seq (miRNA)","GPL15520",43,"miRNA; 40 dos 43 pacientes sobrepostos a GSE85017 (23 caqueticos, 20 nao caqueticos)",GEO_S+"GSE754nnn/GSE75473/suppl/GSE75473_miR_RPKM_normalised_counts_CC.txt.gz",MB(40348),"28058815","2017"),
 ("GSE292052","GEO/NCBI","musculo esqueletico (rato)","-","modelo tumoral em rato","bulk RNA-seq","GPL20084",17,"murino/rato (Rattus norvegicus)","","","40931079","2025"),
 ("GSE292053","GEO/NCBI","superSerie","-","-","superSerie","GPL20084; GPL24676",185,"superSerie que agrega GSE254877, GSE254878 e GSE292052 (rato); usar as subseries","","","40931079","2025"),
 ("GSE304841","GEO/NCBI","tumor pancreatico","pancreas","pancreatico","scRNA-seq","GPL24676",43,"tecido tumoral (microambiente tumoral), nao musculo/gordura; objeto Rds de 2,03 GB",GEO_S+"GSE304nnn/GSE304841/suppl/GSE304841_sc_RNA_data.Rds",MB(2033690798),"","2025"),
 ("GSE343070","GEO/NCBI","tumor pancreatico","pancreas","pancreatico","transcriptomica espacial (Xenium)","GPL33762",66,"tecido tumoral; h5ad de 17,6 GB",GEO_S+"GSE343nnn/GSE343070/suppl/GSE343070_adata_spatial.h5ad",MB(17611644457),"","2026"),
 ("GSE304842","GEO/NCBI","tumor pancreatico + musculo (humano) e tumor (camundongo)","-","pancreatico","bulk RNA-seq","GPL24247; GPL24676",3,"3 registros agregados (1 humano tumoral, 1 humano muscular, 1 murino); RDS de musculo GSM9158015 (2,88 MB, fora do RAW.tar) sem metadados de grupo por amostra -> nao utilizavel para contraste","https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9158nnn/GSM9158015/suppl/GSM9158015_patient_muscle_RNA_seq.Rds",MB(2875499),"","2025"),
 ("GSE183613","GEO/NCBI","multiplos tecidos murinos + xenoenxerto","-","melanoma (xenoenxerto)","bulk RNA-seq","GPL24247; GPL24676",683,"murino; amostras humanas sao celulas de melanoma em estroma murino","","","36640353","2023"),
 ("GSE184829","GEO/NCBI","xenoenxerto","-","melanoma (xenoenxerto)","bulk RNA-seq","GPL24676",26,"xenoenxerto de melanoma humano em camundongo (tumor), nao musculo/gordura humana",GEO_S+"GSE184nnn/GSE184829/suppl/GSE184829_all.tpm.txt.gz",MB(3609832),"36640353","2023"),
 ("GSE253054","GEO/NCBI","linhagens celulares tumorais","-","colon, hipofaringe, colo uterino","bulk RNA-seq","GPL24676",30,"in vitro (linhagens HCT116, FaDu, SiHa sob acidose)","","","38570069","2024"),
 ("GSE80080","GEO/NCBI","miotubos humanos primarios","-","-","microarray","GPL10558",6,"in vitro (miotubos expostos a meio condicionado)","","","",""),
 ("GSE151591","GEO/NCBI","miotubos humanos","-","-","microarray","GPL23159",6,"in vitro (knockdown de COPS2)","","","32408015","2020"),
 ("GSE80142","GEO/NCBI","superSerie","-","-","microarray","GPL6887; GPL10558",12,"superSerie de experimentos in vitro humano + murino","","","",""),
 ("GSE113110","GEO/NCBI","linhagens de cancer gastrico","-","gastrico","microarray","GPL13497",6,"linhagens celulares","","","30410674","2018"),
 ("GSE210541","GEO/NCBI","linhagens de cancer de pulmao","-","pulmao de pequenas celulas","bulk RNA-seq","GPL16791",34,"linhagens celulares tratadas com farmaco","","","37495707","2023"),
 ("GSE210542","GEO/NCBI","superSerie","-","-","superSerie","GPL16791; GPL18573",88,"superSerie de linhagens/cardiomiocitos","","","37495707","2023"),
 ("GSE289579","GEO/NCBI","linhagem de cancer renal","-","renal","bulk RNA-seq","GPL24676",12,"linhagem celular OS-RC-2","","","41315757","2026"),
 ("GSE342699","GEO/NCBI","cardiomiocitos derivados de iPSC","-","colon (HCT116, modelo)","bulk RNA-seq","GPL34295",9,"in vitro; musculo cardiaco, nao esqueletico","","","43001583","2026"),
 ("GSE239524","GEO/NCBI","vesiculas extracelulares","-","-","small RNA-seq (miRNA)","GPL18573",2,"miRNA de vesiculas extracelulares, n=2","","","37620316","2023"),
 ("GSE221666","GEO/NCBI","plasma (exossomos)","-","gastrico","small RNA-seq (miRNA)","GPL16791",5,"miRNA exossomal plasmatico, nao tecido-alvo","","","",""),
 ("GSE267846","GEO/NCBI","colon (tumor)","-","colon","microarray","GPL23159",107,"tecido tumoral de colon","","","",""),
 ("GSE84954","GEO/NCBI","figado, musculo, gordura (pediatrico)","reto abdominal / subcutaneo","nao oncologico","microarray","GPL16686",37,"doenca hepatica terminal pediatrica, nao caquexia por cancer","","","",""),
 ("E-MTAB-15063","ArrayExpress/BioStudies","tecido adiposo (camundongo)","epididimal","-","bulk RNA-seq","Illumina NovaSeq 6000",30,"murino; obesidade, nao caquexia","","","",""),
]
for a,repo,tec,sub,ca,ens,plat,n,motivo,url,mb,pmid,ano in EXC:
    add(accession=a, repositorio=repo, status_curadoria="excluido", tecido=tec, subtecido=sub, tipo_cancer=ca, tipo_ensaio=ens, plataforma=plat, n_total=n,
        matriz_processada_direta="", arquivo_matriz_url=url, tamanho_matriz_mb=mb, pmid=pmid, ano=ano, recomendado_piloto="nao", observacoes_qc="EXCLUIDO: "+motivo)

with open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "dados", "catalogo_datasets.csv"),"w",newline="",encoding="utf-8") as f:
    w=csv.DictWriter(f, fieldnames=cols); w.writeheader(); w.writerows(R)
print(len(R), "linhas;", sum(r["status_curadoria"]!="excluido" for r in R), "incluidas;", sum(r["status_curadoria"]=="excluido" for r in R), "excluidas")
