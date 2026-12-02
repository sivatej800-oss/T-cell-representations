# Can a frozen single-cell foundation model match a published clustering pipeline?

A comparison of scGPT embeddings with the Seurat workflow behind Figure 1D of Piehl
et al. (2022, *Cell*), on 70,391 cerebrospinal fluid (CSF) immune cells.

## Question

Single-cell foundation models such as scGPT are proposed as a replacement for the
usual PCA-based representation of cells. I asked whether a frozen scGPT embedding,
used out of the box with no fine-tuning and no batch correction, organizes cells as
well as a carefully tuned, batch-corrected published pipeline, at the level of
broad cell types and at the finer T-cell and monocyte subtypes shown in Figure 1D.

The published pipeline includes patient correction and scGPT does not. That is
deliberate: the question is how far the model gets on its own, and the gap in
patient effects is part of the answer.

## Data

[GSE200164](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE200164): single-cell
RNA-seq of CSF immune cells from 59 people (Piehl et al. 2022). The public matrix is
already QC-filtered, SoupX-corrected for ambient RNA and doublet-filtered by the
authors, so no further filtering was applied.

## Methods

1. **Reproduce the published clustering.** SCTransform v1 per patient, anchor
   integration across patients, PCs 1–15, Louvain at resolution 0.3, following the
   authors' code. One documented departure: the full integration-feature pool is
   used, because the 2,000-gene cut in current Seurat discards rare-cell markers.
2. **scGPT arm.** The frozen whole-human scGPT model gives each cell a 512-dimension
   embedding, clustered with the same Louvain settings.
3. **Same evaluation for both arms.** Marker genes on one shared RNA matrix, hand
   annotation into the authors' cell types, and scoring against independent SingleR
   reference labels (biology NMI) and against patient of origin (patient NMI).
4. **Subtypes.** Each arm's T cells and monocytes are reclustered as the authors did
   and labelled into the Figure 1D categories, then compared cell by cell and
   checked against raw marker counts.

The pipeline is 21 stages in Python and R. Each stage resumes from checkpoints and
checks its inputs at every hand-off, including that the embedding rows are in the
same cell order as the expression data, since a mistake there would produce a
plausible but wrong figure rather than an error.

## Findings so far

- **The published clustering reproduces:** 12 clusters against the paper's 13,
  with the rare populations kept.
- **Broad cell types: scGPT matches or beats the published pipeline.** Its clusters
  follow SingleR cell types more closely (biology NMI 0.587 against 0.501), its hand
  annotation agrees with SingleR as often (95.8% against 95.3%), and it resolves a
  B-cell population that the published pipeline merges into plasmacytoid DCs.
- **scGPT carries more patient identity** (patient NMI 0.072 against 0.039), as
  expected without correction.
- **Subtypes: the published pipeline is better.** The arms give the same T-cell
  subtype for 67% of cells, and where they disagree the raw marker counts side with
  the published pipeline. scGPT finds no regulatory T cells, its CD8+ group is less
  pure (CD8A in 58% of cells against 88%), and its T-cell subclusters carry nine
  times more patient identity (0.110 against 0.012). Monocyte subtypes largely
  agree (78%).

So far, an uncorrected foundation-model embedding is competitive for broad cell
types, but without patient correction, patient effects swamp the small differences
between T-cell subtypes.

![Figure 1D labels, both arms](Age_trajectory/results/figures/21_figure1d.png)

*Figure 1D labels, reproduced with the authors' pipeline (left) and with scGPT
(right). scGPT separates B cells (orange) but finds no regulatory T cells (red).*

![T-cell subtype cross-tabulation](Age_trajectory/results/figures/21_crosstab_t_cells.png)

*T-cell subtype labels from the two arms on the same cells. scGPT puts 98% of the
regulatory T cells into CD4+ and most mixed CD4+/CD8+ cells into CD8+.*

<img src="Age_trajectory/results/figures/17_patient_vs_biology_scatter.png" alt="Patient NMI against biology NMI" width="480">

*Broad clusters: scGPT follows cell type more closely but keeps more patient
signal.*

All figures, grouped by analysis, are in the **[figure gallery](FIGURES.md)**.

## Status

**Completed:** the reproduction, the scGPT arm, marker and broad cell-type
annotation, the SingleR comparison, the silhouette of reference labels, and T-cell
and monocyte subclustering with the Figure 1D comparison (gallery Sections 1–7).

**In progress:** writing up the results. A paper draft exists but predates the
current design and is archived.

**Superseded:** an earlier design that gave both representations the same Harmony
correction. It was set aside because its PCA arm was not the published pipeline.
Its figures are kept in the gallery's
[last section](FIGURES.md#superseded-the-earlier-harmony-comparison).

**Out of scope:** the paper's aging and cognitive-impairment analyses, and re-running
the authors' upstream preprocessing.

## Repository

| path | contents |
| --- | --- |
| [`FIGURES.md`](FIGURES.md) | Every figure, grouped by analysis, with captions and result tables |
| [`docs/analysis_walkthrough.md`](docs/analysis_walkthrough.md) | Full methods, results and caveats, section by section |
| [`docs/reproducing.md`](docs/reproducing.md) | Environment, run commands and a map of all 21 stages |
| [`code/`](code/) | The pipeline, one numbered file (or `.py`/`.R` pair) per stage |
| [`references/`](references/) | The paper, its published figure, and the authors' code |
| [`archive/`](archive/) | Superseded notebooks, analysis logs and the earlier paper draft |
| [`Age_trajectory/`](Age_trajectory/) | Pipeline workspace (the name is historical); only its figures are tracked in git |

To run the first three stages, which reproduce the published clustering:

```bash
python code/01_download_audit_build_anndata.py
python code/02_prepare_figure1d.py
python code/03_reproduce_figure1d.py
```

The remaining stages and their requirements are in
[`docs/reproducing.md`](docs/reproducing.md).

## Reference

Piehl N, et al. Cerebrospinal fluid immune dysregulation during healthy brain aging
and cognitive impairment. *Cell* (2022). doi:10.1016/j.cell.2022.11.019.
Author code: [gatelabNW/csf_aging](https://github.com/gatelabNW/csf_aging).
