# AR DHT / Enza VCaP Signal Over 3 Region Sets

This project is a separate O2-ready workspace for generating one deepTools matrix and downstream plots over three VCaP AR region subsets using two signal tracks.

## Inputs

Put these files in `input/` on O2:

- `AR_DHT_only_VCaP.bed`
- `AR_DHT_Enz_overlap_VCaP.bed`
- `AR_Enz_only_VCaP.bed`
- `FL_DHT_VCaP.wig.bw`
- `FL_Enza_VCaP.wig.bw`

The scripts use relative paths so the project can be copied to O2 without editing cluster-specific absolute paths.

## Logic

We follow the same pattern used in `${PROJECT_ROOT}/plots`:

1. Use `computeMatrix reference-point` centered on each BED interval.
2. Combine all three BED files into one matrix so deepTools keeps them as three region groups.
3. Use both bigWigs in the same matrix so the DHT and Enza signals are directly comparable.
4. Plot a profile with one panel per region group and two lines per panel.
5. Plot a heatmap from the same matrix for the same three grouped region sets.

Current settings:

- reference point: region center
- upstream window: 2000 bp
- downstream window: 2000 bp
- missing data: treated as zero
- zero-only bins: skipped

## Project Layout

- `config/ar_vcap_matrix_jobs.tsv`: region groups and output prefix
- `scripts/slurm/ar_vcap_compute_matrix.sh`: reusable O2 SLURM job
- `scripts/helpers/submit_ar_vcap_matrix_jobs.sh`: submits matrix jobs from the manifest
- `scripts/manual/plotprofile_ar_vcap.sh`: manual `plotProfile` reference command
- `scripts/manual/plot_profile_from_deeptools_matrix.py`: custom profile plotting script with the legend outside the panels
- `scripts/manual/plotprofile_ar_vcap_custom.sh`: wrapper for the custom Python profile plot
- `scripts/manual/plotheatmap_ar_vcap.sh`: manual `plotHeatmap` reference command
- `results/ar_vcap_3regions/matrices/`: `computeMatrix` outputs
- `results/ar_vcap_3regions/plots/`: PDF outputs
- `results/ar_vcap_3regions/logs/`: SLURM stdout and stderr

## Run On O2

From this project directory:

```bash
bash scripts/helpers/submit_ar_vcap_matrix_jobs.sh config/ar_vcap_matrix_jobs.tsv
```

This uses the default bigWig locations:

- `input/FL_DHT_VCaP.wig.bw`
- `input/FL_Enza_VCaP.wig.bw`

If needed, override them:

```bash
bash scripts/helpers/submit_ar_vcap_matrix_jobs.sh \
  config/ar_vcap_matrix_jobs.tsv \
  /path/to/FL_DHT_VCaP.wig.bw \
  /path/to/FL_Enza_VCaP.wig.bw
```

After the matrix job finishes, generate the plots manually:

```bash
bash scripts/manual/plotprofile_ar_vcap.sh
bash scripts/manual/plotprofile_ar_vcap_custom.sh
bash scripts/manual/plotheatmap_ar_vcap.sh
```

If the matrix lives outside the project directory on O2, pass its path explicitly. For the current scratch location:

```bash
bash scripts/manual/plotprofile_ar_vcap_custom.sh \
  ${PROJECT_ROOT}/ARdht_ARenz_VCaP_plot_3regions/results/ar_vcap_3regions/matrices/matrix_AR_DHT_Enza_VCaP_3regions.gz \
  ${PROJECT_ROOT}/ARdht_ARenz_VCaP_plot_3regions/results/ar_vcap_3regions/plots/Profile_matrix_AR_DHT_Enza_VCaP_3regions_custom.pdf
```

## Outputs

The manifest currently creates one matrix with three region groups:

- DHT only
- DHT and Enza overlap
- Enza only

Expected matrix outputs:

- `results/ar_vcap_3regions/matrices/matrix_AR_DHT_Enza_VCaP_3regions.gz`
- `results/ar_vcap_3regions/matrices/matrix_AR_DHT_Enza_VCaP_3regions.gz.tab`
- `results/ar_vcap_3regions/matrices/matrix_AR_DHT_Enza_VCaP_3regions.gz.bed`

Expected plot outputs:

- `results/ar_vcap_3regions/plots/Profile_matrix_AR_DHT_Enza_VCaP_3regions_per_group.pdf`
- `results/ar_vcap_3regions/plots/Profile_matrix_AR_DHT_Enza_VCaP_3regions_custom.pdf`
- `results/ar_vcap_3regions/plots/Heatmap_matrix_AR_DHT_Enza_VCaP_3regions.pdf`

## Notes

- The BED file order in `config/ar_vcap_matrix_jobs.tsv` controls the region group order in the plots.
- If you want a different window size, edit `scripts/slurm/ar_vcap_compute_matrix.sh`.
- If you later want single-region-set matrices in addition to the combined plot, add more rows to the manifest.
- The custom Python profile plot uses the same styling choices as the `re-plot/` AR AI/RI figure:
  large black labels, no grid lines, boxed panels, `BPM` on the y-axis, and the legend outside the axes so it cannot overlap curves.
