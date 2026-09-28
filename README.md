# Analysis code — AR repression paper (2026)

Code for the analyses and figures in *Androgen receptor acts as a transcriptional repressor at a subset of highly accessible enhancers by impairing transcriptional elongation* (Poluben & Balk).

Sequencing data are deposited in GEO (GSE348383, GSE348384). AR ChIP-seq, ATAC-seq and MNase-seq from our previous study are under GSE252902. Published datasets reanalysed here are listed in the paper's Methods.

## Requirements

Command-line tools: BWA, samtools, BEDTools, MACS2/MACS3, HOMER, deepTools, wiggletools, wigToBigWig, bowtie2, fastp, STAR, featureCounts, BETA, pyGenomeTracks, bamliquidator (Docker image `bioliquidator/bamliquidator`).
R: DESeq2, hdf5r, ggplot2. Python 3: numpy, scipy, pandas, matplotlib, matplotlib-venn, openpyxl.
Versions are given in the paper's Methods.

Scripts refer to inputs through `${PROJECT_ROOT}`; set it to your working directory before running:

```bash
export PROJECT_ROOT=/path/to/working/directory
```

Cluster scripts were written for SLURM (HMS O2) and load tools through `module load` / conda environments; adjust for your site.

## Layout

| Directory | Contents |
|---|---|
| `chipseq/` | ChIP-seq, ATAC-seq and MNase-seq signal processing: SLURM jobs for `computeMatrix`, replicate track averaging, and manual `plotProfile`/`plotHeatmap` commands per assay |
| `chipseq/ar_three_regions/` | AR signal over DHT-only, shared and ENZ-only AR site sets |
| `chipseq/p300/` | p300 matrices, bamliquidator quantification and region-level statistics |
| `groseq/` | GRO-seq pipeline: rRNA/tRNA/rDNA depletion reference, alignment, strand-specific tracks, pausing index, metagene profiles (see `METHODS_groseq.md`) |
| `rnaseq/` | DESeq2 and PCA for the VCaP ENZ / ARD / DHT RNA-seq |
| `downstream/` | EnrichR pathway heatmap; Hi-C and HiChIP loop panels |
| `figures/` | Scripts that generate individual paper panels |
| `data/gene_sets/` | Gene lists used by the figure scripts (genes within ±50 kb of AR-activated and AR-repressed sites; the 207 ENZ-specific genes) |

## Figure map

| Figure | Script |
|---|---|
| 2B, 2C, 2H, 2I | `chipseq/ar_three_regions/`, `figures/plot_profile_from_deeptools_matrix.py` |
| 3A–D | `chipseq/slurm/{atac,mnase,h3k27ac,p300}_compute_matrix.sh`, `chipseq/manual/plotprofile_*.sh` |
| 4A, 4B | `chipseq/slurm/{foxa1,nfib}_compute_matrix.sh`, `chipseq/manual/plot*_{foxa1,nfib}.sh` |
| 5C, 6A, S13, S14, S16, S19 | `figures/plot_single_locus_from_refflat.sh`, `figures/plot_single_locus_pygenometracks.sh` |
| 6B, S17 | `downstream/plot_chr4_hichip_loops_only.R`, `downstream/plot_chr4_ctcf_gse200168_loops_only.R`, `downstream/plot_chr4_gene_panel.R`, `downstream/plot_chr4_hichip_composite.R` |
| 7A | `figures/analyze_UGT2B15_doses.py`, `figures/analyze_UGT2B15_doses_LNCaP.py` |
| 7B | `figures/plot_ugt2b15_cpm.py` |
| 7C, 7D | `figures/plot_cs_section_bars.py` |
| 7G, 7H | `chipseq/p300/` (matrices, `run_bamliquidator_all.sh`, `run_region_stats.R`, `plot_region_distributions.R`) |
| 8D | `groseq/PausingIndex_calculation.sh`, `groseq/PausingIndex_gene_sets_50kb.sh`, `groseq/PausingIndex_plotting.sh` |
| 8E, 8F | `groseq/gro_seq_pipeline.sh`, `figures/plot_scale_regions_profile_from_deeptools_matrix.py` |
| S7, S8 | `chipseq/slurm/atac_compute_matrix.sh`, `figures/plot_profile_overlay_groups_from_deeptools_matrix.py` |
| S15 | `downstream/plot_combined_enrichr_heatmap.R` |
| S21B | `rnaseq/run_pca.R`, `figures/plot_pca.py` |
| S21C | `figures/plot_cs_enz_vs_ard.py` |
| S21D | `figures/plot_hallmark_207_scatter.py` |
| S21E | `figures/plot_hallmark_sets_CS_only.py` |
| S21F | `figures/plot_enz_unique_venn.py` |
| S4, S9–S11, S23, S26 | `chipseq/slurm/*_compute_matrix.sh` with the corresponding public datasets |

Definition of the AR-activated and AR-repressed site sets, differential H3K27Ac calling and BETA analysis are described in the paper's Methods; the resulting site BED files are deposited with the sequencing data in GEO.

## Citation

If you use this code, please cite the paper and this repository (Zenodo DOI to be added on release).
