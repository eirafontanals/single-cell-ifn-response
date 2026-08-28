# Dissecting Cellular Heterogeneity in Immune Activation

Single-cell RNA-seq analysis of the lineage-resolved response of human PBMCs to
interferon-β (IFN-β) stimulation, using the Seurat ecosystem: from raw count matrices,
through quality control, clustering and cell-type annotation, to differential expression
and pathway-level interpretation of the IFN-β response across immune lineages.

## Dataset

- **Part A** — `pbmc3k` (10x Genomics), used to build up the core scRNA-seq workflow:
  QC, normalization, dimensionality reduction, clustering, and marker-based annotation.
- **Part B** — `ifnb` (Kang et al., 2018, *Nature Biotechnology*): PBMCs from patients
  with Systemic Lupus Erythematosus, unstimulated (CTRL) vs. IFN-β-stimulated for 6
  hours (STIM). Used for batch integration and the downstream comparison of innate vs.
  adaptive transcriptional responses.

Both datasets install automatically via the `SeuratData` R package — no manual download
needed (see [`requirements.R.txt`](requirements.R.txt)).

## Why this matters

Bulk RNA-seq measures the average transcriptome of millions of cells at once, which
hides exactly the thing that matters most in an immune response: different cell types
react to the same stimulus in completely different ways. Single-cell RNA-seq resolves
that heterogeneity, cell by cell. This project asks a concrete version of that question:
when PBMCs are exposed to interferon-β — the cytokine at the center of antiviral defense
and, when dysregulated, autoimmune disease — does every immune cell type respond the
same way, or does the innate arm (monocytes) and the adaptive arm (T cells) of the
immune system rewire their transcriptomes differently?

## Methods

**Part A — core workflow (pbmc3k).** Cells were filtered on unique gene counts
(`nFeature_RNA`), total transcript counts (`nCount_RNA`), and mitochondrial content
(`percent.mt`) to remove empty droplets, doublets, and dying cells. Data was normalized,
restricted to ~2,000 highly variable genes, and reduced via PCA (10 PCs, chosen from the
elbow plot) before UMAP embedding and graph-based clustering. Clusters were annotated
using canonical PBMC marker genes (CD14/LYZ for monocytes, MS4A1/CD79A for B cells,
etc.) and cross-checked against the dataset's published annotations.

**Part B — integration and the IFN-β response (ifnb).** The same QC-to-clustering
workflow was applied, but with an added step: cells segregate strongly by condition
(CTRL vs. STIM) in the unintegrated embedding, a batch effect that would confound any
downstream comparison. **Harmony** was used to integrate the two conditions, after which
cells cluster by cell type rather than by condition, letting the same cell type be
compared directly across conditions. After Harmony, cells were re-clustered (resolution
0.5, chosen to resolve functionally distinct sub-populations like CD14+ vs. FCGR3A+
monocytes) and annotated the same way as Part A, benchmarked against the published Kang
et al. annotations.

**Downstream analysis.** For one innate (CD14+ monocyte) and one adaptive (naive CD4+ T)
cell type, STIM-vs-CTRL differential expression was run *within* each cell type
(`FindMarkers`) to isolate genuine condition effects from cell-type composition
differences. Gene Set Enrichment Analysis (GSEA, via `fgsea`) against MSigDB Hallmark
pathways translated the resulting gene lists into pathway-level conclusions, and a
per-cell IFN module score (union of the Hallmark IFN-α and IFN-γ response gene sets) was
computed to visualize response magnitude across all lineages at once.

## Key findings

- **The IFN-β response is innate-dominant.** CD14+ monocytes show ~5× more
  significantly differentially expressed genes than naive CD4+ T cells (2,387 vs. 487
  genes at |log2FC| > 0.5, padj < 0.05) — a large, asymmetric transcriptional response
  dominated by *downregulation* (metabolic and proliferative programs being suppressed)
  alongside antiviral gene induction. T cells mount a smaller, more focused response
  dominated by *induction* of interferon-stimulated genes (ISGs), without the large-scale
  gene repression seen in monocytes.

- **This asymmetry is why monocytes integrate less cleanly than other cell types** —
  after Harmony correction, most cell types mix well between CTRL and STIM, but the
  monocyte population shows residual separation, which reflects a real, large biological
  difference rather than a failure of the integration itself.

- **GSEA confirms the same lineage-specificity at the pathway level.** Both lineages
  share core interferon-alpha/gamma response induction, but monocytes uniquely show
  significant *negative* enrichment of oxidative phosphorylation and MYC target genes —
  a metabolic rewiring that's essentially absent in T cells.

- **A single per-cell IFN module score recovers the same hierarchy** seen in the DE and
  GSEA results (monocytes > NK/CD8 T > B cells > naive CD4 T), validating gene-set
  scoring as a fast, dropout-robust way to summarize pathway activity at single-cell
  resolution without inspecting individual ISGs one at a time.

- **Cell-type composition barely shifts between CTRL and STIM** at this 6-hour
  timepoint, consistent with IFN-β acting as a transcriptional reprogrammer rather than
  a driver of rapid proliferation or cell-population turnover — the biology is happening
  within existing populations, not between them.

## Figures

| | |
|---|---|
| ![QC violin plots](figures/01_qc_violin_pbmc3k.png) QC metrics (nFeature_RNA, nCount_RNA, percent.mt) used to filter low-quality cells in pbmc3k. | ![PBMC3k clusters](figures/02_pbmc3k_clusters.png) Graph-based clusters on the pbmc3k UMAP, before annotation. |
| ![PBMC3k annotated](figures/03_pbmc3k_annotated.png) The same clusters after marker-based cell-type annotation. | ![Unintegrated vs Harmony](figures/04_unintegrated_vs_harmony.png) The batch effect this project needed to fix: cells split by condition before Harmony (left), mix by cell type after (right). |
| ![IFNB annotated vs published](figures/05_ifnb_annotated_vs_published.png) Final annotated clusters (left) vs. the published Kang et al. 2018 annotation (right) — strong agreement. | ![Volcano innate vs adaptive](figures/06_volcano_innate_vs_adaptive.png) STIM-vs-CTRL volcano plots for CD14+ monocytes vs. naive CD4+ T cells — the innate response is visibly larger and more repression-heavy. |
| ![IFN module score](figures/07_ifn_module_score.png) Per-cell interferon module score in CTRL vs. STIM — monocytes show the strongest induction. | |

## Repository structure

```
.
├── notebook/
│   └── scRNAseq_seurat_analysis.Rmd   # full analysis: Part A (pbmc3k workflow) + Part B (ifnb integration, DE, GSEA)
├── figures/                            # exported plots referenced above
├── requirements.R.txt
└── README.md
```

## Running it yourself

```r
# See requirements.R.txt for full setup
install.packages(c("remotes", "tidyverse", "patchwork", "Seurat", "harmony", "msigdbr"))
remotes::install_github("ctlab/fgsea")
remotes::install_github("satijalab/seurat-data")

rmarkdown::render("notebook/scRNAseq_seurat_analysis.Rmd")
```

Both `pbmc3k` and `ifnb` are fetched automatically by `SeuratData::LoadData()` the first
time the notebook runs.

## Tools & references

- Kang, H.M. et al., 2018. *Multiplexed droplet single-cell RNA-sequencing using natural
  genetic variation.* [Nature Biotechnology](https://doi.org/10.1038/nbt.4042).
- Luecken, M.D. & Theis, F.J., 2019. *Current best practices in single-cell RNA-seq
  analysis: a tutorial.* [Molecular Systems Biology](https://doi.org/10.15252/msb.20188746).
- Heumos, L. et al., 2023. *Best practices for single-cell analysis across modalities.*
  [Nature Reviews Genetics](https://doi.org/10.1038/s41576-023-00586-w).
- [Seurat](https://satijalab.org/seurat/) — Hao et al., 2021, Cell.
- [Harmony](https://github.com/immunogenomics/harmony) — Korsunsky et al., 2019, Nature
  Methods.
- [fgsea](https://bioconductor.org/packages/fgsea/) — Korotkevich et al., 2021.
- [MSigDB Hallmark gene sets](https://www.gsea-msigdb.org/gsea/msigdb) via `msigdbr`.

## License

Code in this repository is released under the MIT License (see [`LICENSE`](LICENSE)).
The `pbmc3k` and `ifnb` datasets belong to their original sources (10x Genomics; Kang et
al., 2018) and are fetched at runtime via `SeuratData` rather than redistributed here.
The three background reading papers referenced above are not included in this repo;
follow the DOI links to access them from their publishers.
