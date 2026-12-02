# Reproducing the analysis

The pipeline is 21 numbered stages in [`code/`](../code/). Each stage reads the
previous stages' saved output from a shared workspace and resumes from its own
checkpoints, so any stage can be re-run on its own and an interrupted run is cheap
to restart. Run everything from the repository root.

## Environment

- **Python 3.11+** with the packages in [`requirements.txt`](../requirements.txt),
  plus `h5py` for Stage 05. A virtual environment at `.venv/` is assumed.
- **R 4.5** with Seurat 5.5.1, harmony, presto, SingleR, celldex, BiocParallel,
  cluster, Matrix, ggplot2, patchwork, ggrepel and jsonlite.
- **Disk.** A run from scratch needs 60–80 GB free. The workspace from the full run
  is about 63 GB, most of it the 59 per-patient SCTransform objects.
- **scGPT embedding.** The 512-dimension embedding was computed separately on a GPU
  with the frozen whole-human scGPT model, and arrives as a bundle
  (`X_scgpt.npy`, a cell manifest, run metadata and checksums) unpacked into
  `Age_trajectory/data/scgpt/`. Stage 04 checks that the bundle's cell order matches
  Stage 03's cells before anything is clustered.

## Running the stages

Most stages are a Python driver that sets up paths, validates inputs and calls the
matching `.R` script. Stages 09, 15 and 18–21 are R-only.

```bash
# Reproduce the published clustering (authors' pipeline)
python code/01_download_audit_build_anndata.py    # download GSE200164, build AnnData, verify sparse conversion
python code/02_prepare_figure1d.py                # QC measures (removes nothing), sample mapping, R hand-off
python code/03_reproduce_figure1d.py              # SCTransform v1, anchor integration, PCs 1-15, Louvain 0.3

# scGPT arm
python code/04_scgpt_figure1d.py                  # verify the embedding bundle, cluster it
python code/05_audit_scgpt_gene_coverage.py       # which genes scGPT's vocabulary drops
python code/06_benchmark_representations.py       # scgpt_raw partition (plus the superseded Harmony arms)

# Markers, annotation, reference labels
python code/12_freeze_cluster_labels.py
python code/13_marker_discovery.py
python code/14_marker_evidence.py
Rscript code/15_annotate_clusters.R \
  Age_trajectory/results/12_frozen_labels \
  Age_trajectory/results/14_marker_evidence \
  Age_trajectory/results/06_harmony_benchmark \
  Age_trajectory/results/15_annotation \
  Age_trajectory/results/figures
python code/16_singler_reference_labels.py
python code/17_cluster_structure_vs_singler.py
Rscript code/18_singler_silhouette.R Age_trajectory
Rscript code/19_arm_agreement.R Age_trajectory

# Subclustering and Figure 1D
Rscript code/20_subcluster_lineages.R Age_trajectory authors_pipeline
Rscript code/20_subcluster_lineages.R Age_trajectory scgpt_raw
Rscript code/21_subtype_labels_and_comparison.R Age_trajectory
```

The superseded Harmony comparison (see the
[walkthrough appendix](analysis_walkthrough.md#appendix-a-the-earlier-harmony-comparison))
is produced by Stages 06–11:

```bash
python code/07_silhouette_comparison.py
python code/08_wcss_resolution_sweep.py
Rscript code/09_pca_raw_umap.R \
  Age_trajectory/results/06_harmony_benchmark \
  Age_trajectory/results/figures 42
python code/10_pca512_arm.py
python code/11_silhouette_dimension_matched.py
```

To redo part of Stage 03, use `--restart-from {none,clustering,pca,integration,all}`
rather than `--force`. Re-running clustering takes minutes; `all` redoes 59
SCTransform runs and takes hours. To run in a different workspace, pass the same
`--workspace PATH` to every Python stage and the same path to the R-only stages.

## Stage map

| stage | what it does | output folder in `Age_trajectory/results/` |
| --- | --- | --- |
| 01 | Download GSE200164, build the AnnData object, confirm the sparse conversion kept every value | `../data/`, `../logs/`, `../tables/` |
| 02 | Measure QC (the matrix is already filtered, so nothing is removed); map GEO samples to the authors' names | `03_seurat_reproduction/` |
| 03 | The authors' Figure 1D clustering | `03_seurat_reproduction/` |
| 04 | Verify and cluster the scGPT embedding | `04_scgpt_embedding/` |
| 05 | scGPT gene-vocabulary coverage audit | `04_scgpt_embedding/` |
| 06 | The `scgpt_raw` partition; also the Harmony arms (superseded) | `06_harmony_benchmark/` |
| 07–11 | Silhouette, WCSS sweep, PCA-512 control (superseded Harmony comparison) | `07_silhouette/`, `08_wcss_sweep/`, `06_harmony_benchmark/`, `11_silhouette_matched/` |
| 12 | Freeze and checksum every partition | `12_frozen_labels/` |
| 13 | Marker genes for every partition on one shared RNA matrix | `13_marker_discovery/` |
| 14 | Marker evidence table and feature plots | `14_marker_evidence/` |
| 15 | Hand annotation into the authors' broad cell types | `15_annotation/` |
| 16 | SingleR reference labels (Monaco) for every cell | `16_singler_labels/` |
| 17 | Patient NMI, biology NMI, annotation vs. SingleR | `17_biology_vs_donor/` |
| 18 | Silhouette of SingleR labels in each space | `18_singler_silhouette/` |
| 19 | Cell-by-cell cross-tabulation of the two partitions | `19_arm_agreement/` |
| 20 | Recluster each arm's T cells and monocytes | `20_subclusters/` |
| 21 | Subtype labels, arm comparison, Figure 1D | `21_subtypes/` |

All figures go to `Age_trajectory/results/figures/`, which is the only part of the
workspace tracked in git. The tables, checkpoints and audit records stay local.
The `results/NN_*` folder names are read by the scripts and must not be renamed.

## Checks built into the pipeline

Mistakes in single-cell data rarely crash anything; they produce a plausible, wrong
figure. So the stages check:
- dataset dimensions at every hand-off between stages;
- that the sparse conversion preserved every value exactly, and that the
  SoupX-corrected fractional values were never rounded;
- one patient's metadata against hand-verified values;
- that the scGPT embedding's rows are in the same cell order as the expression data
  (by a hash recorded when it was embedded);
- that frozen partitions are unchanged between stages (by checksum).

Before committing, `python code/check_repository.py` checks that no generated data
or oversized file has entered git.
