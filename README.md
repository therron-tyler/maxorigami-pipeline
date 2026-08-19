# MaxOrigami Pipeline

**Predicting 3D genome architecture (TADs / Hi-C-like contact maps) from ATAC-seq, end-to-end, on SLURM.**

MaxOrigami is a Nextflow (DSL2) pipeline that takes ATAC-seq BAMs and produces
deep-learning–predicted chromatin-accessibility tracks ([maxATAC](https://github.com/MiraldiLab/maxATAC))
and 3D contact maps ([C.Origami](https://github.com/tanjimin/C.Origami)) for the
mouse genome (mm10), then renders publication-style condition comparisons
(browser tracks, TAD tiles, ROI panels). It was built to reproduce
**Bentz et al. 2023**, *"Monocyte subpopulations exhibit distinct TNF-dependent
aging signatures"* ([bioRxiv 2023.11.17.567601](https://www.biorxiv.org/content/10.1101/2023.11.17.567601))
at the *Abcc2* locus on chr19, comparing two myeloid populations across a 2 × 2
(group × treatment) design.

> **Configuring your own comparisons:** the shipped `nextflow.config` and
> `MaxOrigami_bam_basenames.csv` use **generic, self-documenting group names** so
> it is obvious where each sample goes — the convention is
> `<CellType>_<Group>_<Treatment>`, where `Treatment` is `Control` or
> `Experimental`. Swap these for your own design. Reference files in the config
> are listed by name (no absolute paths); the example loci (e.g. *Abcc2*) in
> `atac_browser_rois` come from Bentz et al. and can be replaced with yours.

---

## What it does

```mermaid
flowchart TD
    A[ATAC-seq BAMs] --> B[BamChrAppend<br/>chr-name normalization]
    B --> C[ATACFilterBam<br/>MAPQ≥30, drop chrM,<br/>ENCODE blacklist]
    C --> D[MergeGroupBams<br/>pool replicates by condition]
    D --> E{run_downsample?}
    E -->|yes| F[DownsampleGroupBam<br/>match read depth across groups]
    E -->|no| G
    F --> G[maxATAC prepare<br/>signal track normalization]
    G --> H[maxATAC predict<br/>CTCF-binding bigWig]
    G --> I[HOMER peak branch<br/>tagdir → findPeaks → mergePeaks<br/>→ featureCounts → FPKM<br/>→ quantile-norm → ≥2-rep filter<br/>→ annotatePeaks]
    H --> J[C.Origami predict<br/>Hi-C contact map .npy]
    I --> K[PeaksBigWig<br/>quantile-normalized peak tracks]
    J --> L[Tile / Hi-C / ROI visualizers]
    K --> L
    H --> L
    L --> M[Condition-comparison figures<br/>TAD tiles · ATAC browser · ROI panels]
```

| Stage | Process(es) | Purpose |
|-------|-------------|---------|
| BAM prep | `BamChrAppend`, `ATACFilterBam` | Normalize contig names, MAPQ≥30 filter, strip chrM + ENCODE blacklist |
| Group merge | `MergeGroupBams`, `DownsampleGroupBam` | Pool replicates per condition; optionally equalize read depth for fair comparison |
| Accessibility model | maxATAC `prepare` / `predict` | Normalize signal and predict CTCF-binding tracks |
| 3D structure | C.Origami `predict` | Predict Hi-C-like contact maps (`.npy`) from sequence + ATAC + CTCF |
| Peak quantification | HOMER branch + `PeaksBigWig` | Manuscript-exact peak calling and quantile normalization |
| Visualization | `ATACBrowserVizPanel`, tile/ROI viz | Stacked browser figures, TAD tiles, locus ROI panels |
| Hi-C QC | insulation/CTCF, P(s) decay, replicate concordance | Soundness checks: distance-decay curves, insulation vs CTCF, and within-group replicate agreement (`run_replicate_hic`) |

## Three ATAC signal representations (important)

Peak heights are only comparable across samples if the right normalization is used.
This pipeline deliberately maintains three tracks, each for one job:

| Track suffix | Normalization | Use for |
|--------------|---------------|---------|
| `_IS_slop20_RP20M_minmax01.bw` | per-sample min-max (0–1) | **C.Origami model input only** — *not* cross-sample comparison |
| `_IS_slop20_RP20M.bw` | RP20M (reads per 20M) | cross-sample **browser figures** |
| `*.peaks_qn.bw` | HOMER quantile-normalized peaks | **manuscript-matched peak comparison** |

Using the min-max track for cross-sample browser views was the source of the
"peaks don't match the manuscript" discrepancy — every sample's max is forced to 1,
so relative magnitudes are lost. The RP20M and quantile-normalized tracks fix this.

## Repository layout

```
MaxOrigami_Pipeline_v1-1/
├── TAD_PredictionPipeline_NextflowMain_v1-1.nf   # main DSL2 workflow
├── nextflow.config                               # all params, paths, conda envs, viz pairs
├── BAM_Prep/                # chr_edit_bam.sh — contig renaming
├── maxATAC/                 # prepare / predict / benchmarking shell wrappers (mm10)
├── C_origami/               # Corigami_predict_mm10.sh + sbatch wrapper
├── TileTrack_Visualizer/    # ATAC_Browser_Viz.py, ATAC_Peak_Barplot.py,
│                            #   HiC_Lamina_AB_Viz.py, HiC_CTCF_ATAC_Viz_v2.py,
│                            #   HiC_Insulation_CTCF_Viz.py, HiC_DistanceDecay_Ps.py,
│                            #   quantile_norm_bigwigs.py
├── assets/                  # NO_SCALES.json — track-scaling preset for the viz steps
└── Output_CleanupHelpers/   # flatten / prune nested output directories
```

## Inputs

- **ATAC-seq BAMs** matching `params.input_pattern` (one per replicate).
- **`MaxOrigami_bam_basenames.csv`** — maps BAM basenames to sample/condition/group.
- **mm10 references** (see `nextflow.config`): genome FASTA, chrom sizes,
  per-chromosome DNA sequence dir, C.Origami model checkpoint, maxATAC data dir,
  ENCODE blacklist BED, CTCF motif (JASPAR).
- **Conda/mamba environments**: maxATAC, C.Origami, deepTools, (optional) TOBIAS.

## Running

```bash
module load nextflow
nextflow run TAD_PredictionPipeline_NextflowMain_v1-1.nf \
  -c nextflow.config \
  --input_pattern '/path/to/ATAC_BAMs/*.bam' \
  --outdir results \
  --chroms chr19            # restrict to a locus's chromosome to iterate fast
```

Toggle behavior from `nextflow.config` or the CLI:
- `--run_downsample true --group_downsample_reads 0` → equalize depth to the smallest group.
- `--run_tobias true` → add TOBIAS footprinting (BINDetect on CTCF motif).

## Notes / things to verify

- `atac_browser_rois[*].highlight_start/end` (the per-locus highlight box) has an
  inline "adjust after first render if the peak shifts" note — confirm it lands on
  the real peak for your data.
- Example loci (*Abcc2*, *Cd38*, *Meis1*, *Cxcl2*, *Spg21*) and their coordinates
  come from Bentz et al. 2023 Fig 3 and are rounded to the nearest kb; replace with
  your loci of interest.

## Citation / credit

This pipeline orchestrates and builds on **maxATAC** (Cazares et al.) and
**C.Origami** (Tan et al.); please cite those tools and **Bentz et al. 2023**
(*Monocyte subpopulations exhibit distinct TNF-dependent aging signatures*,
bioRxiv 2023.11.17.567601) when using results derived from this workflow.
