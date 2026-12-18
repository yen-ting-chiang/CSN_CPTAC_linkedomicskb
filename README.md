# CSN_CPTAC_linkedomicskb

R analysis scripts accompanying the manuscript:

> **Multi-omics identify paralog-specific COP9 signalosome signatures across cancers: metabolic reprogramming, epithelial mesenchymal transition, and immune remodeling**

This repository distributes the R analysis scripts only. Raw external input datasets and generated outputs are not redistributed and can be obtained from their respective public sources documented below.

*Scope note:* Web-portal analyses also reported in the manuscript—TCGA PanCancer Atlas alteration profiling via cBioPortal, COPS7A/COPS7B protein sequence alignment via InterPro and ESPript, and breast cancer neoadjuvant chemotherapy pathological complete response (pCR) analysis via ROC Plotter—were performed directly on those web platforms and are outside the scope of the R scripts in this repository.

---

## Data Sources, Versions, and Provenance

### Summary Table

| Resource | Release / Version | Official Source / URL | Acquisition & Date Information |
|---|---|---|---|
| **CPTAC Pan-Cancer Multi-Omics (LinkedOmicsKB)** | `data_freeze_v1.2_reorganized` (10 cohorts) | Portal: https://kb.linkedomics.org/<br>Cohort archives: `https://cptac-pancancer-data.s3.us-west-2.amazonaws.com/data_freeze_v1.2_reorganized/zip_files/<COHORT>.zip` | Upstream archive member timestamps: `2023-05-02` (`LUAD_meta.txt`: `2023-05-11`). Exact local download date was not recorded. |
| **GENCODE Human Basic Annotation** | Release 34 (`gencode.v34.basic.annotation.gtf.gz`, GRCh38) | https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_34/gencode.v34.basic.annotation.gtf.gz<br>Mirror: `ftp://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_34/gencode.v34.basic.annotation.gtf.gz` | Frozen Release 34 is downloaded automatically at runtime from EMBL-EBI by `CSN_subunits_mRNA_TPM_cross_dataset_heatmap.R`. |
| **PTMsigDB** | `v2.0.0` (`data_PTMsigDB_all_sites_v2.0.0.xlsx`) | https://proteogenomics.shinyapps.io/ptmsigdb/ | Upstream Excel workbook metadata timestamp (`docProps/core.xml`): `2022-10-27`. Exact local download date was not recorded. |
| **MSigDB** | `2026.1.Hs` (Human, Hallmark `H` collection) | CRAN package `msigdbr` (`v26.1.1`) | Bundled with `msigdbr` `v26.1.1` (CRAN date: `2026-08-20`); accessed programmatically without a separate manual download. |
| **Human Gene Annotation (`org.Hs.eg.db`)** | `v3.23.1` (with `AnnotationDbi` `v1.74.0`) | Bioconductor package `org.Hs.eg.db` | Packaged `2026-03-23`; accessed programmatically without a separate manual download. |

---

### Detailed Data Source Descriptions

#### 1. CPTAC Pan-Cancer Harmonized Multi-Omics Datasets (LinkedOmicsKB)

- **Source portal:** LinkedOmicsKB (https://kb.linkedomics.org/)
- **Release / Data freeze:** `data_freeze_v1.2_reorganized`
- **Direct archive pattern:** `https://cptac-pancancer-data.s3.us-west-2.amazonaws.com/data_freeze_v1.2_reorganized/zip_files/<COHORT>.zip`
- **Cohorts (10):** `BRCA`, `CCRCC`, `COAD`, `GBM`, `HNSCC`, `LSCC`, `LUAD`, `OV`, `PDAC`, and `UCEC`.
- **Timestamps & download date:** Archive member modification timestamps in the LinkedOmicsKB ZIP distributions are `2023-05-02` across all 10 cohorts, except `LUAD_meta.txt` (`2023-05-11`). The exact date on which these archives were originally downloaded was not recorded; reproducibility is anchored to the immutable `data_freeze_v1.2_reorganized` release.
- **Per-cohort input files read by the R scripts:**
  - `<COHORT>_proteomics_gene_abundance_log2_reference_intensity_normalized_Tumor.txt` — global tumor proteomics (log2 reference-intensity-normalized gene-level abundance)
  - `<COHORT>_phospho_site_abundance_log2_reference_intensity_normalized_Tumor.txt` — tumor phosphoproteomics (log2 reference-intensity-normalized site-level abundance)
  - `<COHORT>_RNAseq_gene_RSEM_coding_UQ_1500_log2_Tumor.txt` — tumor gene-level RNA-seq (log2 upper-quartile-normalized RSEM, protein-coding genes)
  - `<COHORT>_RNAseq_isoform_FPKM_log2_Tumor.txt` — tumor isoform-level RNA-seq (`log2(FPKM + 1)`)
  - `<COHORT>_RNAseq_gene_fusion_Tumor.txt` — tumor RNA-seq gene fusion calls
  - `<COHORT>_WES_CNV_gene_gistic_level.txt` — WES GISTIC2 five-tier gene-level copy-number calls (`-2` to `+2`)
  - `<COHORT>_WES_CNV_gene_ratio_log2.txt` — WES gene-level log2 copy-number ratios
  - `<COHORT>_somatic_mutation.maf` — WES somatic mutation annotation format (MAF) file
  - `<COHORT>_meta.txt` — clinical metadata (including `Sex` and `Age`)
  - `<COHORT>_phenotype.txt` — sample-level phenotype table containing pre-computed tumor purity (`WES_purity`) and immune/stromal cell-type deconvolution scores (`CIBERSORT_*`, `ESTIMATE_*`, and `xCell_*`) bundled directly within the LinkedOmicsKB release (no separate deconvolution download is required)

#### 2. GENCODE Release 34 (Human Basic Gene Annotation)

- **Source & version:** GENCODE Release 34 human basic annotation on GRCh38 (`gencode.v34.basic.annotation.gtf.gz`).
- **Official EMBL-EBI URLs:**
  - Primary HTTPS: https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_34/gencode.v34.basic.annotation.gtf.gz
  - FTP mirror: `ftp://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_34/gencode.v34.basic.annotation.gtf.gz`
- **Acquisition:** Frozen Release 34 is downloaded automatically at runtime from EMBL-EBI by `CSN_subunits_mRNA_TPM_cross_dataset_heatmap.R` (`DOWNLOAD_GENCODE_V34_GTF <- TRUE`), parsed into a local transcript annotation cache (`CSN_subunits_mRNA_TPM_cross_dataset_heatmap/annotation_cache/gencode_v34_basic_transcript_annotation.tsv`), and used to classify nuclear vs. mitochondrial (`chrM`) protein-coding transcripts when converting isoform `log2(FPKM + 1)` matrices to TPM and mapping transcripts to the 10 CSN subunits. For offline execution, users may place `gencode.v34.basic.annotation.gtf.gz` in the cache directory or set `LOCAL_GENCODE_V34_GTF` inside the script.

#### 3. PTMsigDB (`v2.0.0`)

- **Source portal:** PTMsigDB web application (https://proteogenomics.shinyapps.io/ptmsigdb/)
- **Release / Version & file:** `v2.0.0`, file name `data_PTMsigDB_all_sites_v2.0.0.xlsx` (upstream Excel workbook creation/modification timestamp in `docProps/core.xml`: `2022-10-27`).
- **Download date:** The exact local download date was not recorded; analyses use the fixed `v2.0.0` release.
- **Usage:** Phosphosite enrichment and phosphosite-set visualization scripts (`CSN_subunits_phosphoprotein_abundance_GSEA.R`, `CSN_subunits_phosphoprotein_abundance_limma_DPS_meta_GSEA.R`, and `CSN_subunits_phosphoprotein_abundance_DPS_meta_geneset_heatmap.R`) read the `human` worksheet and retain human phosphorylation sites (`site.ptm == "p"`) with valid 15-mer flanking sequences and directionality (`u` / `d`).

#### 4. MSigDB (`2026.1.Hs` via `msigdbr`)

- **Source & version:** Molecular Signatures Database (MSigDB) release `2026.1.Hs` (*Homo sapiens*), accessed programmatically via CRAN package `msigdbr` `v26.1.1` (CRAN date: `2026-08-20`). No separate manual flat-file download is required.
- **Collection used:** Hallmark (`H`) collection (50 gene sets, 4,384 unique HGNC gene symbols), used in proteomic, transcriptomic, and gene-level phosphoproteomic preranked GSEA (`fgsea`) and gene-set member heatmaps.

#### 5. Bioconductor Human Gene Annotation (`org.Hs.eg.db`)

- **Source & version:** Bioconductor package `org.Hs.eg.db` `v3.23.1` (packaged `2026-03-23`) queried via `AnnotationDbi` `v1.74.0`. No separate manual download is required.
- **Usage:** Ensembl-to-HGNC gene symbol and gene biotype mapping across multi-omics scripts (with canonical GRCh38 Ensembl IDs pinned for the 10 CSN subunits: `GPS1`, `COPS2`, `COPS3`, `COPS4`, `COPS5`, `COPS6`, `COPS7A`, `COPS7B`, `COPS8`, and `COPS9`).

---

## Expected Local Directory Layout

Place the unzipped LinkedOmicsKB cohort directories and `data_PTMsigDB_all_sites_v2.0.0.xlsx` in the project root alongside the `.R` scripts (no manual placement is needed for `gencode.v34.basic.annotation.gtf.gz`, MSigDB, or `org.Hs.eg.db`):

```text
CSN_CPTAC_linkedomicskb/
├── README.md
├── *.R
├── data_PTMsigDB_all_sites_v2.0.0.xlsx
├── BRCA/
│   ├── BRCA_meta.txt
│   ├── BRCA_phenotype.txt
│   ├── BRCA_proteomics_gene_abundance_log2_reference_intensity_normalized_Tumor.txt
│   ├── BRCA_phospho_site_abundance_log2_reference_intensity_normalized_Tumor.txt
│   ├── BRCA_RNAseq_gene_RSEM_coding_UQ_1500_log2_Tumor.txt
│   ├── BRCA_RNAseq_isoform_FPKM_log2_Tumor.txt
│   ├── BRCA_RNAseq_gene_fusion_Tumor.txt
│   ├── BRCA_WES_CNV_gene_gistic_level.txt
│   ├── BRCA_WES_CNV_gene_ratio_log2.txt
│   └── BRCA_somatic_mutation.maf
├── CCRCC/
├── COAD/
├── GBM/
├── HNSCC/
├── LSCC/
├── LUAD/
├── OV/
├── PDAC/
└── UCEC/
```

### Execution Notes

- All scripts resolve the project root automatically from the working directory (`getwd()`), `Rscript --file=`, or the active RStudio document path (no hardcoded machine-specific paths).
- Run `classify_TP53_mutation_for_linkedomicskb.R` first to generate `TP53_mutation_classification/<COHORT>_TP53_classification.csv`, which is required by downstream TP53-stratified and TP53-interaction scripts.
- Per-cohort differential association / correlation scripts must be executed before their corresponding `*_meta.R`, `*_GSEA.R`, and plotting (`*_heatmap.R`, `*_bubble_plot.R`, `*_enrichment_plot.R`) scripts.
- Proteomic analyses reported in the revised manuscript (`>= 75%` non-missingness completeness filter) correspond to the `*_75pct.R` scripts.

---

## Software Environment

Analyses were executed under:

- **R:** `4.6.1` (`2026-06-24`), `aarch64-apple-darwin23`
- **Required CRAN packages:**
  - `cowplot` `1.2.0`
  - `data.table` `1.18.6.1`
  - `dplyr` `1.2.1`
  - `ggplot2` `4.0.5`
  - `msigdbr` `26.1.1` (bundles MSigDB `2026.1.Hs`)
  - `openxlsx` `4.2.9`
  - `readr` `2.2.0`
  - `scales` `1.4.0`
  - `stringr` `1.6.0`
  - `tidyr` `1.3.2`
- **Required Bioconductor packages:**
  - `AnnotationDbi` `1.74.0`
  - `BiocParallel` `1.46.0`
  - `fgsea` `1.38.0`
  - `limma` `3.68.5`
  - `org.Hs.eg.db` `3.23.1`

```r
# Install required CRAN packages
install.packages(c(
  "cowplot", "data.table", "dplyr", "ggplot2", "msigdbr",
  "openxlsx", "readr", "scales", "stringr", "tidyr"
))

# Install required Bioconductor packages
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c(
  "AnnotationDbi", "BiocParallel", "fgsea", "limma", "org.Hs.eg.db"
))
```

---

## References

1. **LinkedOmicsKB:** Liao, Y., Savage, S. R., Dou, Y., Shi, Z., Yi, X., Jiang, W., Lei, J. T., and Zhang, B. (2023) A proteogenomics data-driven knowledge base of human cancer. *Cell Syst* 14, 777–787 e775.
2. **CPTAC Pan-Cancer Resource:** Li, Y., et al., and Clinical Proteomic Tumor Analysis Consortium (2023) Proteogenomic data and resources for pan-cancer analysis. *Cancer Cell* 41, 1397–1406.
3. **PTMsigDB:** Krug, K., Mertins, P., Zhang, B., Hornbeck, P., Raju, R., Ahmad, R., Szucs, M., Mundt, F., Forestier, D., Jane-Valbuena, J., Keshishian, H., Gillette, M. A., Tamayo, P., Mesirov, J. P., Jaffe, J. D., Carr, S. A., and Mani, D. R. (2019) A Curated Resource for Phosphosite-specific Signature Analysis. *Mol Cell Proteomics* 18, 576–593.
4. **MSigDB & `msigdbr`:** Subramanian et al. (2005) doi:10.1073/pnas.0506580102; Liberzon et al. (2015) doi:10.1016/j.cels.2015.12.004; Castanza et al. (2023) doi:10.1038/s41592-023-02014-7; Dolgalev, I. (2025) `msigdbr`: MSigDB Gene Sets for Multiple Organisms in a Tidy Data Format.
5. **`limma`:** Ritchie, M. E., Phipson, B., Wu, D., Hu, Y., Law, C. W., Shi, W., and Smyth, G. K. (2015) limma powers differential expression analyses for RNA-sequencing and microarray studies. *Nucleic Acids Res* 43, e47.
6. **`fgsea`:** Korotkevich, G., Sukhov, V., Budin, N., Shpak, B., Artyomov, M. N., and Sergushichev, A. (2021) Fast gene set enrichment analysis. *bioRxiv*, 060012.
