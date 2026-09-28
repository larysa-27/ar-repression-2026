# Methods

## p300 regional signal quantification with Bamliquidator

This project quantifies p300 signal across predefined androgen-response BED files using local BAM files and the `bioliquidator/bamliquidator` Docker image.

### Input files

BED files used for regional quantification were stored in:

- `BAM/AR_activated_6h.bed`
- `BAM/AR_repressed_6h.bed`
- `BAM/AR_activated_24h.bed`
- `BAM/AR_repressed_24h.bed`

Nine BAM replicates were quantified:

- `VC_p300_DMSO_1_sorted_marked_bl_mapped.q30.bam`
- `VC_p300_DMSO_2_sorted_marked_bl_mapped.q30.bam`
- `VC_p300_DMSO_3_sorted_marked_bl_mapped.q30.bam`
- `VC_p300_Enz_1_sorted_marked_bl_mapped.q30.bam`
- `VC_p300_Enz_2_sorted_marked_bl_mapped.q30.bam`
- `VC_p300_Enz_3_sorted_marked_bl_mapped.q30.bam`
- `VC_p300_DHT_1_sorted_marked_bl_mapped.q30.bam`
- `VC_p300_DHT_2_sorted_marked_bl_mapped.q30.bam`
- `VC_p300_DHT_3_sorted_marked_bl_mapped.q30.bam`

Each BAM had a matching index file (`.bam.bai`).

### Containerized Bamliquidator execution

Bamliquidator was run locally with Docker. The project directory was mounted read-only as `/input`, and a unique output directory was mounted as `/output` for each `BED x sample` combination.

The working command pattern was:

```bash
docker run --rm --user $(id -u):$(id -g) \
  --platform linux/amd64 \
  -v $PWD/BAM:/input:ro \
  -v $PWD/BAM_liquidator/<bed_name>/<sample_name>:/output \
  bioliquidator/bamliquidator \
  /input/<sample_name>.bam \
  -r /input/<bed_name>.bed \
  -o /output \
  -f
```

The `--platform linux/amd64` flag was used because the local machine runs on Apple silicon while the Bamliquidator image is `linux/amd64`.

### Batch execution across all BED files and replicates

All 4 BED files were run against all 9 BAM replicates with:

```bash
bash scripts/helpers/run_bamliquidator_all.sh
```

This created 36 independent Bamliquidator runs under:

```text
BAM_liquidator/<bed_name>/<sample_name>/
```

Each run produced:

- `counts.h5`
- `log.txt`
- chromosome-specific region tables such as `region_counts_chr1.tab`

Separate output folders were required so that `counts.h5` files did not overwrite one another.

## Construction of normalized count matrices

The Bamliquidator `counts.h5` files were parsed in R with the `hdf5r` package. Inspection of the HDF5 structure showed that region-level values were stored in the `region_counts` dataset, with fields:

- `chromosome`
- `start`
- `stop`
- `strand`
- `region_name`
- `count`
- `normalized_count`

For each BED file, the `normalized_count` column was extracted from all 9 replicate files and merged by region metadata into a single matrix.

The matrix-building script was:

```bash
Rscript scripts/helpers/build_bamliquidator_matrices.R
```

This generated 4 normalized count matrices under:

```text
BAM_liquidator_matrices/
```

with one file per BED set:

- `AR_activated_6h_normalized_counts.tsv`
- `AR_repressed_6h_normalized_counts.tsv`
- `AR_activated_24h_normalized_counts.tsv`
- `AR_repressed_24h_normalized_counts.tsv`

Each matrix contained 5 region metadata columns followed by 9 sample columns.

## Region-level statistics

Region-level comparisons were performed in R using the normalized count matrices.

For each BED-specific matrix:

1. replicate means were calculated within each condition:
   - `DMSO_mean`
   - `Enz_mean`
   - `DHT_mean`
2. region-level differences were calculated:
   - `DMSO_minus_Enz`
   - `DHT_minus_Enz`
   - `DHT_minus_DMSO`
3. paired Wilcoxon signed-rank tests were run across regions for:
   - `DMSO vs Enz`
   - `DHT vs Enz`
   - `DHT vs DMSO`

The statistics script was:

```bash
Rscript scripts/helpers/run_region_stats.R
```

Outputs were written to:

```text
stats/
```

including:

- one `*_region_stats.tsv` file per BED set
- `summary_region_tests.tsv`
- `replicate_signal_summary.tsv`

## Plotting

Two styles of region-distribution plots were generated in R:

1. condition-level plots using one value per region per condition (`DMSO_mean`, `Enz_mean`, `DHT_mean`)
2. replicate-level plots using all 9 replicate columns separately

Plots were generated with:

```bash
Rscript scripts/helpers/plot_region_distributions.R
```

This script produced both linear-scale and log-scale PDFs and annotated condition-level plots with significance brackets using the convention:

- `ns` for `p >= 0.05`
- `*` for `p < 0.05`
- `**` for `p < 0.01`
- `***` for `p < 0.001`
- `****` for `p < 0.0001`

Plots were written to:

```text
stats/region_distribution_plots/
```

### Plot interpretation

For the region-distribution figures:

- each point represents one BED region
- colored boxes represent the interquartile range (`Q1` to `Q3`)
- the colored line inside each box is the median
- whiskers indicate the boxplot spread beyond the interquartile range
- the black horizontal line indicates the mean

Significance brackets were drawn from the paired Wilcoxon signed-rank tests across regions for:

- `DMSO vs Enz`
- `DHT vs Enz`
- `DHT vs DMSO`

## deepTools-based signal profiling

In parallel with the Bamliquidator workflow, the project also generated averaged p300 bigWig tracks across biological triplicates and used deepTools to compute metaprofile matrices and visualization-ready signal summaries.

### Averaged bigWigs

Triplicate bigWigs for `DMSO`, `Enz`, and `DHT` were averaged with `wiggletools mean`, then converted from WIG to bigWig with `wigToBigWig`.

The averaging manifest was:

- `config/p300_average_samples.tsv`

and the SLURM script was:

- `scripts/slurm/p300_average_bw.sh`

This produced:

- `results/tracks/p300_VCaP_DMSO.wig.bw`
- `results/tracks/p300_VCaP_Enz.wig.bw`
- `results/tracks/p300_VCaP_DHT.wig.bw`

### computeMatrix jobs

Metaprofile matrices were generated with `computeMatrix reference-point` using:

- the averaged `DMSO`, `Enz`, and `DHT` bigWigs
- the same hg19 AR BED files described above
- the global p300 BED file:
  - `${PROJECT_ROOT}/p300/MACS3/VC_p300_DMSO_merged.bed`

The job manifest was:

- `config/p300_matrix_jobs.tsv`

and the reusable batch script was:

- `scripts/slurm/p300_compute_matrix.sh`

Jobs were submitted with:

```bash
bash scripts/helpers/submit_p300_matrix_jobs.sh config/p300_matrix_jobs.tsv
```

This generated `computeMatrix` outputs under:

```text
results/matrices/
```

including:

- `matrix_p300_global.gz`
- `matrix_p300_AI_RI.gz`
- `matrix_p300_AII_RII.gz`
- `matrix_p300_AI_RI_global.gz`
- `matrix_p300_AII_RII_global.gz`

A separate one-off matrix for the DHT global BED set was also generated with:

- `scripts/slurm/p300_global_DHT.sh`

which produced:

- `results/matrices/matrix_p300_global_DHT.gz`

### Profile plots and heatmaps

Manual plotting scripts based on deepTools were kept separate from matrix generation:

- `scripts/manual/plotprofile_p300.sh`
- `scripts/manual/plotheatmap_p300.sh`

These scripts consumed the `computeMatrix` outputs and wrote PDFs to:

```text
results/plots/
```

The `plotProfile` script generated both grouped and per-sample views for AR-linked and global p300 matrices. The `plotHeatmap` script generated heatmaps for the same matrices using the averaged `DMSO`, `Enz`, and `DHT` tracks.
