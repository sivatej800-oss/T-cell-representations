# Figure gallery

Every completed figure, grouped by analysis. Sections 1–7 are the current comparison
between the authors' published pipeline and scGPT used out of the box. The last
section is the earlier Harmony-based design, kept as a record. Methods, reasoning and
caveats for each section are in the
[analysis walkthrough](docs/analysis_walkthrough.md), and the section numbers match.

All figures are in [`Age_trajectory/results/figures/`](Age_trajectory/results/figures/).
The two arms:
- **Authors' pipeline:** SCTransform v1 per patient, anchor integration across
  patients, PCs 1–15, Louvain at resolution 0.3.
- **scGPT raw:** the frozen whole-human scGPT embedding (512 dimensions), no
  fine-tuning and no batch correction, clustered with the same Louvain settings.

Contents:
1. [Reproducing the published clustering](#1-reproducing-the-published-clustering)
2. [scGPT out of the box](#2-scgpt-out-of-the-box)
3. [Marker gene expression](#3-marker-gene-expression)
4. [Broad cell types and arm agreement](#4-broad-cell-types-and-arm-agreement)
5. [Biology vs. patient](#5-biology-vs-patient)
6. [Silhouette of reference labels](#6-silhouette-of-reference-labels)
7. [T-cell and monocyte subtypes, and Figure 1D](#7-t-cell-and-monocyte-subtypes-and-figure-1d)
8. [Superseded: the earlier Harmony comparison](#superseded-the-earlier-harmony-comparison)

---

## 1. Reproducing the published clustering

![Authors' pipeline UMAP, 12 clusters](Age_trajectory/results/figures/03_seurat_umap_clusters.png)

*The authors' Figure 1D workflow re-run on the public matrix: 70,391 cells in 12
clusters (the paper reports 13), from 18,533 cells down to 787. Stage 03.*

![Authors' pipeline cluster numbers](Age_trajectory/results/figures/14_clusters_authors_pipeline_cluster.png)

*The same partition with cluster numbers, as used for marker reading and annotation.*

The published figure is in [`references/paper/`](references/paper/).

## 2. scGPT out of the box

![scGPT raw, 12 clusters](Age_trajectory/results/figures/14_clusters_scgpt_raw_cluster.png)

*The same cells clustered on the frozen scGPT embedding: 12 clusters, from 28,722
cells down to 103. This `scgpt_raw` partition (Stage 06) is the arm used throughout.*

![scGPT UMAP from Stage 04](Age_trajectory/results/figures/04_scgpt_raw_umap_clusters.png)

*Stage 04's earlier clustering of the identical embedding: 13 clusters, ARI 0.979
with the arm above. It splits out one 344-cell group, probably because the
linear-algebra library changed between the two runs.*

| scGPT vocabulary | genes | share of expression |
| --- | --- | --- |
| kept | 15,960 (81.1%) | 98.862% |
| dropped | 3,729 (18.9%) | 1.138% |

None of 65 canonical immune markers is dropped.

## 3. Marker gene expression

![Canonical markers, authors' pipeline](Age_trajectory/results/figures/14_featureplots_authors_pipeline_cluster.png)

*The authors' marker panel on the authors' pipeline UMAP.*

![Canonical markers, scGPT raw](Age_trajectory/results/figures/14_featureplots_scgpt_raw_cluster.png)

*The same panel on the scGPT UMAP. Expression is from one shared log-normalized RNA
matrix, so only the layout differs.*

Single-gene plots for all 14 markers in every partition are in
[`14_feature_plots/`](Age_trajectory/results/figures/14_feature_plots/).

## 4. Broad cell types and arm agreement

![Broad cell types, authors' pipeline](Age_trajectory/results/figures/15_celltypes_authors_pipeline_cluster.png)

![Broad cell types, scGPT raw](Age_trajectory/results/figures/15_celltypes_scgpt_raw_cluster.png)

*Clusters assigned by hand to the authors' broad categories, from marker evidence
alone.*

| identity | authors' pipeline | scGPT raw |
| --- | --- | --- |
| T Cells | 54,553 | 54,709 |
| Monocytes | 7,124 | 7,359 |
| DC | 5,478 | 4,969 |
| NK Cells | 2,449 | 2,336 |
| B Cells | 0 | 215 |
| Undetermined | 787 | 803 |

![Cross-tabulation of the two partitions](Age_trajectory/results/figures/19_arm_crosstab_heatmap.png)

*Where each authors' pipeline cluster lands in scGPT raw, cell by cell. Outside the
T cells the clusters match almost one to one; the arms divide the T cells
differently. Stage 19.*

## 5. Biology vs. patient

![Patient NMI against biology NMI](Age_trajectory/results/figures/17_patient_vs_biology_scatter.png)

*How much each arm's clusters follow SingleR cell types (biology NMI) against the
patient a cell came from (patient NMI). Only the authors' pipeline corrects for
patient, so its lower patient NMI is expected.*

| arm | patient NMI | biology NMI | biology NMI, myeloid merged |
| --- | --- | --- | --- |
| Authors' pipeline | **0.039** | 0.501 | 0.507 |
| scGPT raw | 0.072 | **0.587** | **0.597** |

![Annotation vs. SingleR, authors' pipeline](Age_trajectory/results/figures/17_agreement_heatmap_authors_pipeline.png)

![Annotation vs. SingleR, scGPT raw](Age_trajectory/results/figures/17_agreement_heatmap_scgpt_raw.png)

*Hand annotation against independent SingleR labels (Monaco reference).*

| agreement with SingleR | authors' pipeline | scGPT raw |
| --- | --- | --- |
| overall | 95.3% | 95.8% |
| myeloid merged | 98.9% | 99.7% |
| T / NK / DC / Monocytes | 99.8 / 87.9 / 91.2 / 65.6% | 99.9 / 93.5 / 98.1 / 63.8% |
| B cells | no cluster | 96.7% |

![SingleR, annotation and disagreements, authors' pipeline](Age_trajectory/results/figures/17_umap_singler_vs_annotation_authors_pipeline.png)

![SingleR, annotation and disagreements, scGPT raw](Age_trajectory/results/figures/17_umap_singler_vs_annotation_scgpt_raw.png)

*Each arm's UMAP coloured by SingleR, by the hand annotation, and by disagreeing
cells only. In both arms most disagreement is about 2,400–2,600 CD14+ cells
annotated as monocytes that SingleR calls DC; they express FCER1A and CD1C at about
half the DC level.*

## 6. Silhouette of reference labels

No figure; the result is a table. Silhouette width of SingleR's cell types and of
each arm's clusters, scored in each space. Compare down a column only, because
distances in 15 and 512 dimensions are different quantities.

| labels scored | in authors' PCA (15) | in scGPT raw (512) |
| --- | --- | --- |
| SingleR cell types | −0.078 | **0.243** |
| SingleR, myeloid merged | −0.092 | **0.289** |
| authors' pipeline clusters | **0.203** | 0.071 |
| scGPT raw clusters | 0.126 | 0.198 |

## 7. T-cell and monocyte subtypes, and Figure 1D

Each arm's T cells and monocytes reclustered on their own, as the authors did
(Stage 20), then labelled by hand into the Figure 1D categories (Stage 21).

![Figure 1D labels, both arms](Age_trajectory/results/figures/21_figure1d.png)

*The final Figure 1D labels written back onto the full dataset, in the authors'
colours. scGPT finds no regulatory T cells and a separate B-cell cluster.*

![T-cell subtypes, both arms](Age_trajectory/results/figures/21_subtypes_t_cells.png)

![Monocyte subtypes, both arms](Age_trajectory/results/figures/21_subtypes_monocytes.png)

*Subtype labels on each arm's reclustered UMAP.*

![T-cell subtype cross-tabulation](Age_trajectory/results/figures/21_crosstab_t_cells.png)

*T-cell subtype labels, authors' pipeline (rows) against scGPT raw (columns): 67.0%
of shared cells get the same label. 98% of the authors' Treg cells fall into scGPT's
CD4+ group, and most of the authors' CD4+/CD8+ cells into its CD8+ group.*

![Monocyte subtype cross-tabulation](Age_trajectory/results/figures/21_crosstab_monocytes.png)

*Monocyte subtypes agree for 78.0% of shared cells; most disagreement is on the
CD68mid/CD68hi boundary.*

| subtype | authors' pipeline | scGPT raw |
| --- | --- | --- |
| CD4+ T Cells | 31,947 | 31,946 |
| CD8+ T Cells | 11,173 | 20,173 |
| CD4+/CD8+ T Cells | 6,059 | 2,590 |
| T Regulatory Cells | 5,374 | 0 |
| CD68lo / mid / hi Monocytes | 2,092 / 2,443 / 2,589 | 1,998 / 2,034 / 3,164 |

| | T cells | monocytes |
| --- | --- | --- |
| same subtype label (shared cells) | 67.0% | 78.0% |
| patient NMI, authors' / scGPT subclusters | 0.012 / 0.110 | 0.039 / 0.106 |
| CD8A in the CD8+ label, authors' / scGPT | 88% / 58% | — |

Subclusters before labelling, with the marker panel each label was read from:

![T-cell subclusters, authors' pipeline](Age_trajectory/results/figures/20_subclusters_authors_pipeline_t_cells.png)

![T-cell subclusters, scGPT raw](Age_trajectory/results/figures/20_subclusters_scgpt_raw_t_cells.png)

![T-cell markers, authors' pipeline](Age_trajectory/results/figures/20_featureplots_authors_pipeline_t_cells.png)

![T-cell markers, scGPT raw](Age_trajectory/results/figures/20_featureplots_scgpt_raw_t_cells.png)

![Monocyte subclusters, authors' pipeline](Age_trajectory/results/figures/20_subclusters_authors_pipeline_monocytes.png)

![Monocyte subclusters, scGPT raw](Age_trajectory/results/figures/20_subclusters_scgpt_raw_monocytes.png)

![Monocyte markers, authors' pipeline](Age_trajectory/results/figures/20_featureplots_authors_pipeline_monocytes.png)

![Monocyte markers, scGPT raw](Age_trajectory/results/figures/20_featureplots_scgpt_raw_monocytes.png)

---

## Superseded: the earlier Harmony comparison

This was the project's first design. Both representations were given the same
patient correction (Harmony) instead of comparing scGPT with the published pipeline.
It was set aside because its PCA arm was not the authors' pipeline, "equal
correction" proved hard to define, and adding Harmony no longer tests scGPT as
shipped. The figures are complete and kept as a record; nothing in Sections 1–7
depends on them. The reasoning is in the
[walkthrough appendix](docs/analysis_walkthrough.md#appendix-a-the-earlier-harmony-comparison).

The PCA arm here is PCA on per-patient SCT residuals, merged without anchor
integration. Residuals are centred within each patient, so "no Harmony" is partly
donor-adjusted rather than raw.

### Batch correction

![PCA without Harmony](Age_trajectory/results/figures/06_pca_raw_umap.png)

![PCA without Harmony, coloured by patient](Age_trajectory/results/figures/06_pca_raw_umap_by_donor.png)

![PCA after Harmony](Age_trajectory/results/figures/06_pca_harmony_umap.png)

![scGPT after Harmony](Age_trajectory/results/figures/06_scgpt_harmony_umap.png)

*PCA before and after Harmony (the second panel coloured by patient), and scGPT
after Harmony.*

| arm | dims | clusters | smallest | donor mixing | donor NMI |
| --- | --- | --- | --- | --- | --- |
| PCA, per patient, no Harmony | 15 | 10 | 206 | 0.883 | 0.049 |
| PCA + Harmony | 15 | 12 | 217 | **0.969** | **0.038** |
| PCA + Harmony, 30 PCs | 30 | 12 | 226 | 0.967 | 0.038 |
| scGPT raw | 512 | 12 | 103 | 0.806 | 0.072 |
| scGPT + Harmony | 512 | 11 | 105 | 0.866 | 0.051 |

### Silhouette at native width

![Per-cluster silhouette](Age_trajectory/results/figures/07_silhouette_per_cluster.png)

*Per-cluster silhouette, both Harmony partitions scored in both spaces. Each scores
best in its own space.*

| partition | scored in PCA-15 | scored in scGPT-512 |
| --- | --- | --- |
| PCA labels (12) | **0.176** | 0.100 |
| scGPT labels (11) | 0.151 | **0.220** |

### Dimension control (PCA-512)

![PCA-512 after Harmony](Age_trajectory/results/figures/10_pca512_harmony_umap.png)

![Silhouette at matched width](Age_trajectory/results/figures/11_silhouette_matched.png)

![Per-cluster silhouette at matched width](Age_trajectory/results/figures/11_silhouette_matched_per_cluster.png)

*PCA extended to 512 components to match scGPT's width. The own-space pattern holds,
so dimensionality does not explain it. PCA-512 gives 8 clusters.*

| partition | scored in PCA-512 | scored in scGPT-512 |
| --- | --- | --- |
| PCA-512 labels (8) | **0.053** | 0.136 |
| scGPT labels (11) | −0.022 | **0.221** |

### Compactness across resolutions

![WCSS against cluster count](Age_trajectory/results/figures/08_wcss_compactness.png)

![Dispersion explained against cluster count](Age_trajectory/results/figures/08_wcss_dispersion_explained.png)

*Within-cluster sum of squares across a resolution sweep. The curves are in
different spaces, so compare their shape, not their height.*

### Markers and annotation on the Harmony arms

![PCA + Harmony cluster numbers](Age_trajectory/results/figures/14_clusters_pca15_harmony_cluster.png)

![scGPT + Harmony cluster numbers](Age_trajectory/results/figures/14_clusters_scgpt_harmony_cluster.png)

![Canonical markers, PCA + Harmony](Age_trajectory/results/figures/14_featureplots_pca15_harmony_cluster.png)

![Canonical markers, scGPT + Harmony](Age_trajectory/results/figures/14_featureplots_scgpt_harmony_cluster.png)

![Broad cell types, PCA + Harmony](Age_trajectory/results/figures/15_celltypes_pca15_harmony_cluster.png)

![Broad cell types, scGPT + Harmony](Age_trajectory/results/figures/15_celltypes_scgpt_harmony_cluster.png)

| identity | PCA + Harmony | scGPT + Harmony |
| --- | --- | --- |
| T Cells | 54,803 | 54,684 |
| Monocytes | 7,387 | 7,470 |
| DC | 4,794 | 4,849 |
| NK Cells | 2,369 | 2,305 |
| B Cells | 217 | 208 |
| Undetermined | 821 | 875 |

### SingleR comparison on the Harmony arms

![Patient and biology NMI, scGPT with and without Harmony](Age_trajectory/results/figures/17_nmi_patient_vs_biology.png)

*Harmony lowers scGPT's patient NMI from 0.072 to 0.051 and leaves biology NMI
about the same (0.587 to 0.605).*

| arm | clusters | patient NMI | biology NMI |
| --- | --- | --- | --- |
| PCA + Harmony | 12 | 0.038 | 0.540 |
| scGPT + Harmony | 11 | 0.051 | 0.605 |

![Annotation vs. SingleR, PCA + Harmony](Age_trajectory/results/figures/17_agreement_heatmap_pca_harmony.png)

![Annotation vs. SingleR, scGPT + Harmony](Age_trajectory/results/figures/17_agreement_heatmap_scgpt_harmony.png)

![Agreement per cell type, scGPT + Harmony](Age_trajectory/results/figures/17_agreement_per_celltype_scgpt_harmony.png)

![SingleR, annotation and disagreements, PCA + Harmony](Age_trajectory/results/figures/17_umap_singler_vs_annotation_pca_harmony.png)

![SingleR, annotation and disagreements, scGPT + Harmony](Age_trajectory/results/figures/17_umap_singler_vs_annotation_scgpt_harmony.png)
