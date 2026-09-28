# Methods

## GRO-seq Dataset

Public GRO-seq data from VCaP cells were analyzed to quantify nascent transcription and promoter-proximal pausing after androgen stimulation. The dataset included ethanol-treated controls and R1881-treated samples collected after 30 min and 2 h, with two biological replicates per condition. FASTQ files were obtained from BioProject PRJNA329137 for GEO accessions GSM2235679-GSM2235684.

The analyzed samples were: VCaP_GROseq_EtOH_rep1 (SRR3923617), VCaP_GROseq_EtOH_rep2 (SRR3923618), VCaP_GROseq_R1881_30min_rep1 (SRR3923619), VCaP_GROseq_R1881_30min_rep2 (SRR3923620), VCaP_GROseq_R1881_2h_rep1 (SRR3923621), and VCaP_GROseq_R1881_2h_rep2 (SRR3923622). Raw FASTQ files were downloaded using `wget` from the EBI SRA FTP server.

## Reference Preparation for rRNA, tRNA, and rDNA Depletion

To remove reads derived from abundant structural RNAs, a depletion reference was prepared from GRCh37. The Homo sapiens GRCh37 primary assembly FASTA and Ensembl GRCh37.87 GTF annotation were downloaded from Ensembl. Transcript records annotated as rRNA, mitochondrial rRNA, rRNA pseudogene, tRNA, mitochondrial tRNA, or tRNA pseudogene were extracted from the GTF annotation. These transcript annotations were converted to FASTA sequences using `gffread` with the GRCh37 genome sequence.

The human 45S/47S ribosomal DNA sequence U13369.1 was downloaded from NCBI E-utilities and concatenated with the rRNA/tRNA FASTA file. A Bowtie2 index was then built from the combined rRNA/tRNA/rDNA reference using `bowtie2-build`.

## Read Processing and Alignment

Raw FASTQ files were organized into one directory per sample. Adapter and low-quality read trimming was performed with `fastp`. Poly-X tails were trimmed using `--trim_poly_x --poly_x_min_len 10`, reads were quality filtered with `-q 20`, and reads shorter than 18 nt were discarded. HTML and JSON reports were generated for each sample.

Trimmed reads were aligned first to the custom rRNA/tRNA/rDNA depletion reference with Bowtie2 using `--very-sensitive`. Unaligned reads from this step were retained with `--un` and used for genome alignment. Depleted reads were then aligned to the hg19 Bowtie2 genome index using Bowtie2 with `--very-sensitive`.

SAM files from genome alignment were converted to BAM, sorted, and indexed with SAMtools. Mapped reads with mapping quality at least 20 were retained using `samtools view -b -q 20 -F 4`, and the resulting filtered BAM files were indexed.

## Strand-Specific GRO-seq Signal Tracks

Strand-specific genome browser tracks were generated from filtered BAM files using deepTools `bamCoverage`. Plus-strand signal was generated with `--samFlagExclude 16`, and minus-strand signal was generated with `--samFlagInclude 16`. Both tracks used 1 bp bins, `--Offset 1`, minimum mapping quality 20, and duplicate reads were ignored with `--ignoreDuplicates`.

Replicate bigWig files were averaged by condition and strand using `wiggletools mean`. Separate averaged tracks were generated for EtOH, R1881 30 min, and R1881 2 h samples on the plus and minus strands. WIG outputs were converted to bigWig format with `wigToBigWig`.

## Pausing Index Calculation

Pausing index calculations were performed using one representative transcript per gene. For each gene, the longest transcript in the hg19 refGene GTF annotation was selected. A fixed gene-body window was then defined in a strand-aware manner. Genes shorter than 5,500 bp or longer than 1,000,000 bp were excluded. For retained genes, a 5,000 bp body window was defined from TSS+500 to TSS+5500 on the plus strand and from TSS-5500 to TSS-500 on the minus strand.

Promoter-proximal pausing windows were defined from +20 to +250 bp relative to the TSS in a strand-aware manner. For plus-strand genes, the interval corresponded to TSS+20 through TSS+250; for minus-strand genes, the equivalent upstream genomic interval was used. BED files were sorted with BEDTools.

Read counts over promoter-proximal and fixed gene-body windows were calculated for each sample using `bedtools coverage -s -counts`, preserving strand specificity. Per-sample count tables were merged by genomic interval and gene/transcript identifier. Counts were normalized by interval length to produce per-base promoter and gene-body signal values. Pausing index was calculated for each gene and sample as:

```text
pausing index = promoter-proximal signal per bp / fixed gene-body signal per bp
```

The promoter-proximal region used for the final pausing index was the 20-250 bp window, and the body region was the fixed 5 kb window beginning 500 bp downstream of the TSS.

## Gene-Set-Specific Pausing Index Analysis

Pausing index values were subset for four androgen-regulated gene groups whose TSSs were located within +/-50 kb of androgen receptor binding sites: AR-activated genes at 6 h, AR-activated genes at 24 h, AR-repressed genes at 6 h, and AR-repressed genes at 24 h. Activated gene lists were defined as adjusted P value < 0.05 and log2 fold-change > 0. Repressed gene lists were defined as adjusted P value < 0.05 and log2 fold-change < 0. Gene-list files were stripped of Windows carriage returns before matching.

For each gene set, genes were matched to the pausing-index table using gene symbols parsed from gene-transcript identifiers. Output tables retained the original gene-list order and included the corresponding pausing index values. Longest-transcript coordinates were also generated for each gene set to support downstream plotting.

## Metagene Profile Visualization

For visualization, averaged plus- and minus-strand GRO-seq signal tracks were analyzed with deepTools. `computeMatrix scale-regions` was used to compute signal over 5 kb scaled gene regions with 1 kb flanking regions for activated and repressed gene sets. Separate matrices were generated for plus-strand and minus-strand gene groups. Profile plots were generated with `plotProfile`, using separate region labels for activated and repressed genes and sample labels for EtOH, 30 min androgen stimulation, and 2 h androgen stimulation.

## Computational Environment

Analyses were organized as SLURM batch jobs. The workflow used `fastp` for read trimming, Bowtie2 version 2.5.4 for depletion and genome alignment, SAMtools version 1.21 for BAM processing, BEDTools version 2.31.0 for interval counting and sorting, `gffread` for extracting transcript FASTA sequences, deepTools for bigWig generation and metagene analysis, `wiggletools` for replicate averaging, and `wigToBigWig` for WIG-to-bigWig conversion.
