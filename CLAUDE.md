# Notes for Claude

A bioinformatics reproduction: rebuild Figure 1D of Piehl et al. 2022 (*Cell*) from
the public GSE200164 data. The scientific result is the deliverable; the code exists
to produce it. Read `README.md` first (question, findings, status), then
`docs/analysis_walkthrough.md` — it explains the biology and the analysis.

## Working here

Judge changes by whether they make the analysis more correct, more reproducible, or
easier to follow. This is not a deployed system and has no users but its author, so
speculative error handling, extra options, and abstraction layers are not wanted.

**Checks that protect scientific correctness are the exception and should stay.** The
pipeline verifies dataset dimensions at every boundary, confirms the sparse conversion
preserved values exactly, and compares one known patient's metadata against
hand-verified values. A mistake in single-cell data rarely crashes anything — it
produces a plausible-looking, wrong figure. That is the failure mode worth guarding.

**Replicate the authors' steps wherever possible.** Every processing choice should
match the authors' workflow (`references/author_code/figure1d_author_workflow.R`)
unless the new analysis — the PCA-vs-scGPT comparison and what follows from it —
cannot be done that way. A departure is justified only by that need, never by
preference or convention, and each one is stated in the code and the walkthrough
with its reason. When adding or changing a step, check what the authors did first.
For example, Stage 06 built the PCA arm from the SCT `data` layer, which the
authors' workflow never uses, and the whole arm came out dominated by depth and gene
count; it was rebuilt from SCT residuals, which is what their integration
consumes.

Comments explain the data and the science, never Python or R syntax. The `.py` files
are organized as notebook-style blocks with a purpose header above each step.

## Facts that are easy to get wrong

**The GEO matrix is already filtered.** It is the *output* of the authors'
preprocessing, not the input. `percent.mt` maxes at 9.9979 and `nFeature_RNA` bottoms
at 202 — the fingerprints of their `percent.mt < 10` and `min.features = 200` filters
having already run. Doublets were removed before publication too. Do not add QC
filtering; Stage 02 measures and reports, deliberately removing nothing.

**Expression values are fractional on purpose.** The data is SoupX-corrected for
ambient RNA, which leaves non-integer values. Never round or cast to int — much
single-cell tooling assumes whole counts, and that assumption is wrong here. Stage 01
verifies this survived conversion.

**`vst.flavor = "v1"` in the R script is load-bearing.** The authors wrote their code
in October 2021, before v2 existed, so their unspecified call ran v1. Modern Seurat
defaults to v2. Removing this line would look like a closer match to their script but
would actually break the reproduction.

**Cluster count is a diagnostic, not a target.** The paper reports 13, and matching
that exactly is not expected — clustering and layout both shifted across Seurat
versions. What the count does reveal is whether rare populations survived. An earlier
Stage 03 returned 11 clusters with nothing smaller than 671 cells; that was not
version drift but the integration feature request cutting the candidate pool to
2,000, which discards markers of rare cell types (see below). Taking the whole pool
recovers a 120-cell cluster. A run with no small clusters means the rare cell types
were lost during feature selection. Do not chase the count by tuning `resolution`.

**Two Stage 03 numbers deliberately depart from the authors' code.** They requested
2,000 integration features and 50 PCs, both by leaving the arguments unwritten; Stage
03 requests 3,000 and 30. The 3,000 is load-bearing. `SelectIntegrationFeatures`
keeps only genes present in every sample, and the smallest sample has 151 cells, so
the candidate pool here is about 2,816 — meaning 3,000 requests all of them while
2,000 discards ~800. Candidates rank by how many samples a gene varies in, so the
discarded 800 are precisely the rare-cell-type markers, which can only look variable
in the few samples containing those cells. The authors' 2021 software left them a
larger pool to take 2,000 from.

**Stage 03 numbers that do match Seurat defaults** are defaults written out for
readability — `dims = 1:30`, `algorithm = 1`, and `ncells = 10000` (inert either way;
the largest sample is 4,645 cells). The authors' genuine choices are 1,000 variable
features, resolution 0.3, and `dims = 1:15`, all unchanged.

**Stage 03 reseeds before every stochastic step.** `FindIntegrationAnchors` and
`IntegrateData` use randomness but take no seed argument, so they inherit whatever
state preceded them. Because the script resumes from checkpoints, that state depends
on how much of the run was recomputed. The `set.seed` calls before those steps are
what make a resumed run and a fresh run agree; they are not redundant.

**Stage 06 builds the PCA arm from SCT residuals, not the `data` layer.** The authors'
integration consumes the Pearson residuals `PrepSCTIntegration` builds (stored
`scale.data` for each sample's 1,000 variable genes, model-derived residuals for the
rest), and never touches the log-scale `data` layer. A PCA on `data` came out dominated
by sequencing depth and gene count, not cell type. Stage 06 now stacks those residuals
into `scale.data` and runs `RunPCA` directly, with no `ScaleData` call; Stage 10 reads
the same checkpoint. The main PCA arm is `pca_harmony` on 15 PCs, as the authors used.
The uncorrected arm is "normalized per patient, no Harmony", not raw: residuals are
centred within each patient, so it is partly donor-adjusted. `percent.mt` is reduced
in this arm, not removed.

**The stages repeat their path and validation helpers on purpose.** The pipeline has
15 stages and they import nothing from each other, so each file can be read and run on
its own. This trades some duplication for the ability to understand one stage without
tracing across files.
Factoring the shared parts into a module would be the conventional move; it is not
wanted here.

## Environment

- Python: `.venv/` in this directory. Note `~/.venvs/jupyter` also exists and is the
  notebook kernel — not the pipeline environment.
- R: system install, packages under `~/R`. Seurat 5.5.1.
- Disk is tight (~39 GB free of 99 GB). The workspace is already ~39 GB, and a
  from-scratch run needs 60–80 GB free. Do not delete anything under
  `Age_trajectory/` without asking.

## Running it

```bash
python code/01_download_audit_build_anndata.py
python code/02_prepare_figure1d.py
python code/03_reproduce_figure1d.py
```

Stages 04 and 05 are the scGPT comparison arm and are independent of the three above (all 21 stages and their commands are in `docs/reproducing.md`).
Stage 04 needs the unpacked embedding bundle in `Age_trajectory/data/scgpt/` and Stage
03's `seurat_input/` to check the two arms describe the same cells; Stage 05 reads
finished artifacts only and can be run at any time.

```bash
python code/04_scgpt_figure1d.py
python code/05_audit_scgpt_gene_coverage.py
```

All stages must share a workspace (default `Age_trajectory/`). Every stage resumes
from saved work, so re-running after an interruption is cheap.

To redo part of Stage 03, use `--restart-from {none,clustering,pca,integration,all}`
rather than `--force`. Re-tuning clustering costs minutes; `all` redoes 59
SCTransform runs and costs hours.

## Layout

- `README.md` — the landing page: question, data, methods, findings, status, and the
  key figures. Keep its numbers in step with the walkthrough.
- `FIGURES.md` — the figure gallery, every figure grouped by analysis, current work
  first and the superseded Harmony comparison last. It embeds the PNGs from
  `Age_trajectory/results/figures/` directly; never copy figures elsewhere or link
  them through symlinks, which do not render on GitHub. Add new figures here.
- `docs/` — `analysis_walkthrough.md` (the full scientific write-up) and
  `reproducing.md` (environment, run commands, stage map).
- `code/` — the pipeline; the only code that runs. Stages 03 and 04 do their real
  work in a `.R` file, started automatically by the matching `.py` file. Scripts find
  the repo root as their parent's parent, so they must stay one level deep.
- `references/` — the paper, its published figure, and the authors' own code
  (`author_code/figure1d_author_workflow.R`). Reference only, except
  `scgpt_vocab/default_census_vocab.json`, the gene vocabulary Stage 05 audits against.
- `Age_trajectory/` — the pipeline workspace: generated output, resumable,
  git-ignored. Its `results/NN_*` stage directory names are read by the scripts and
  must not be renamed.
- `archive/` — superseded work: old notebooks, analysis logs, the earlier paper
  draft (written for the Harmony design, to be rewritten), a legacy data README.
  Nothing in the pipeline reads it.

## Before committing

```bash
python3 code/check_repository.py
```

Guards against generated data entering git.
