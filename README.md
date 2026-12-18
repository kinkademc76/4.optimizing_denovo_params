Purpose

This repository documents how to optimize the m, M, and n parameters of Stacks denovo_map.pl for SNP calling in RAD-seq datasets without a reference genome, following the framework of Paris et al. (2017). I developed it for paired-end data from 192 Dicamptodon copei individuals from 33 populations, but it applies to any RAD-seq dataset without a reference.

Without a reference genome, Stacks builds loci by comparing reads to one another. m is the minimum number of identical reads needed to form a stack (a putative allele) within an individual. M is the number of mismatches allowed between stacks within an individual when merging them into a locus. n is the number of mismatches allowed between individuals when merging loci into a shared catalog. If M or n is too low, alleles of one locus split into separate loci, which lowers heterozygosity and discards real variation. If they are too high, paralogous or repetitive loci merge, creating false SNPs and heterozygotes. Because species differ in genetic variation, these values are not universal and must be optimized for each dataset.

Setup

This workflow uses the SLURM scheduler, Stacks 2, and R with the ggplot2 package. The scripts contain partition names, file paths, and email settings specific to my cluster, so replace these with your own before running.

Modules to load:

module load intel/20.0
module load stacks/2.59

Input

Demultiplexed paired-end reads that have been run through process_radtags and clone_filter (.1.fq.gz and .2.fq.gz).
reduced_popmap.txt: a tab-delimited file with no header, one line per sample (sample name, then population). Sample names must match the read file names without the .1.fq.gz ending.
stacks_param_combos.txt: one row per run with columns m, M, n.

Usage

Step 1: Choose the optimization subset and make the popmap. Running every combination on a full dataset is impractical, so I optimized on about 20 individuals. I counted read pairs per individual, excluded those with fewer than 25% of the median, and chose a set covering the full sampling range and every sample set or sequencing batch. If you have few samples, use all of them.

Step 2: Define the parameter combinations. Each row of stacks_param_combos.txt gives one value each for m, M, and n. Following Paris et al. (2017), I varied one parameter at a time while holding the others constant: m from 2 to 6 (M=2, n=0), M from 0 to 12 (m=3, n=0), and n from 0 to 14 (m=3, M=2). I left out m=1 because it treats every read as an allele and keeps sequencing and PCR errors. I extended the M and n ranges past Paris et al. so highly polymorphic datasets have room to level off, and n covers M-1, M, and M+1 because the best n is usually within one of M.

Step 3: Run 4.optimizing_denovo_params1.0.sh. This submits a SLURM job array with one task per row of the combos file. Each run uses the individuals in the popmap, keeps loci found in at least 80% of individuals (r80), and writes to its own folder (e.g. denovo_m3_M2_n1).

sbatch 4.optimizing_denovo_params1.0.sh

Step 4: Extract metrics. This reads the Stacks logs and summary statistics from every run into one table. Runs with missing or unreadable results are listed in skipped_runs.txt.

sbatch extract_paris_metrics.sh

Step 5: Plot metrics. This plots r80 loci, polymorphic loci, SNPs, mean coverage, and SNPs per locus across each parameter series. Set the input file to paris_metrics.tsv. Run it in RStudio, or with Rscript, which saves the plots to Rplots.pdf.

Rscript stacks_plots.R

Output

paris_metrics.tsv: a tab-delimited table with one row per run, containing the number of assembled loci, r80 loci, polymorphic loci, SNPs, coverage (mean, sd, min, max), and the distribution of SNPs per locus.
skipped_runs.txt: runs with missing or unreadable results.
Plots of each metric across the m, M, and n series.
