eadOptimization parameters for denovo assembly of loci using the Denovo_map function in Stacks

Purpose:

This repository documents how to optimize the m, M and n parameters of Stacks denovo_map.pl, used for snp calling in RAD-seq datasets without a reference genome, and how to assemble a full dataset with the chosen values.

It follows the framework of Paris et al. (2017). The workflow was created and used for paired-end data from 192 Dicamptodon copei individuals from 33 populations, split into two sample sets (DCO1 and DCO2) with eight independent replicate libraries. This data structure was accounting for D. copei’s large 60GB genome but this work flow can apply to any rad-seq data set for a species without a reference genome.

Without a reference genome, Stacks identifies loci by comparing reads with one another. The parameter m is the minimum number of identical reads needed to form a stack, or putative allele, within an individual. M is the number of mismatches allowed between stacks within an individual when they are merged into a locus. n is the number of mismatches allowed between individuals when their loci are merged into a shared catalog. If M or n is too low, alleles of one locus are split into separate loci, which lowers heterozygosity and discards real variation. If they are too high, paralogous or repetitive loci are merged, which creates false SNPs and false heterozygotes. Species have differences in genetic variation. Some species are far more mutli-allelic than others. For these reasons, m, M and n are uniform across species, they must be optimized for each independent data set.

Setup Needed:

My workflow relies on a computing cluster with the SLURM scheduler, Stacks 2, R with the ggplot2 package, and the three scripts in this repository. optimize_params.sh runs the parameter combinations, extract_metrics.sh collects the results into a table, and plot_metrics.R plots that table. The scripts contain paths, partition names and email settings specific to the original project, so replace these with your own before running them.

Reproducing the analysis requires SLURM, Stacks 2 and R with ggplot2. File paths and cluster settings in the scripts are specific to the original system and need to be changed.

Modules to load:

module load intel/20.0
module load stacks/2.59

Input files:

Paired-end sequencing FASTQ files (.1.fq.gz and .2.fq.gz)
reduced_popmap.txt
stacks_param_combos.txt

Usage:

Step 1: Choosing the optimization subset and popmap

Once data has been demultiplexed, and run through process_radtags and clone_filterthe process of optimizing parameters for Denovo_map.pl is ready to begin. The optimization process can be very computationally intense. Running every parameter combination on a large dataset is usually impractical, so optimizing on a subset of about 20 individuals that represent the entire range of your sampling design is suggested. In my workflow I counted the read pairs for every individual and saved the counts in a table. I calculated the median and excluded individuals with fewer than 25% of that number of reads. From the remaining individuals, I chose a set that covers the full sampling range and every sample set or sequencing batch. If you have fewer samples you can optimize on all your samples. After I chose the samples I wanted to use for optimization I created a popmap for these individuals, which is a tab-delimited text file without a header that gives one sample name and its population on each line. This popmap is called reduced_popmap.txt in the repository. Sample names must match the read file names without the .1.fq.gz ending.

Step 2: stacks_param_combos.txt - Parameter combinations

stacks_param_combos.txt lists the parameter combinations tested with denovo_map.pl, with each row giving one value each for m, M and n. The ranges are based on Paris et al. (2017), who varied one parameter at a time while holding the others constant, testing m from 1 to 6, M from 0 to 8 and n from 0 to 10. Here, m is tested from 2 to 6 (M=2, n=0), leaving out m=1 because it treats every raw read as a putative allele and so retains many sequencing and PCR errors. M is tested from 0 to 12 (m=3, n=0), extending beyond the range of Paris et al. so that datasets with high polymorphism have room to level off. n is tested from 0 to 14 (m=3, M=2), covering values of M-1, M and M+1 for any M in the tested range, since Paris et al. found that the best n generally falls within one of M.

Step 3: 4.optimizing_denovo_params1.0.sh - Running denovo_map.pl

4.optimizing_denovo_params1.0.sh runs the parameter tests as a SLURM job array. It reads one combination of m, M and n per task from a parameter file and runs denovo_map.pl on the individuals listed in a reduced popmap, keeping loci found in at least 80% of individuals (r80 loci). Each combination is written to its own folder. The design varies m from 1 to 6, M from 0 to 12 and n from 1 to 13 while the other parameters stay at m=3, M=2 and n=0, giving 31 unique runs.

Step 4: extract_metrics.sh - Extracting metrics

Once denovo_map has been run on each variation of m, M, and n it is necessary to obtain a few different metrics to make decisions on the optimal values of m, M, and n. extract_metrics.sh summarizes those runs. It reads the Stacks logs and population summary statistics and compiles one table, paris_metrics.tsv, containing the number of assembled loci, r80 loci, polymorphic loci and SNPs, along with coverage and the distribution of SNPs per locus. Runs with missing or unreadable results are listed in skipped_runs.txt.

Step 5: plot_metrics.R - Plotting metrics

plot_metrics.R visualizes how r80 loci, polymorphic loci, SNPs, coverage and SNPs per locus change across each parameter series. Its input file should be set to paris_metrics.tsv.

Output:

output file: paris_metrics.tsv tab delimited file containing:
number of assembled loci, r80 loci, polymorphic loci and SNPs
coverage
distribution of SNPs per locus
skipped_runs.txt: runs with missing or unreadable results
Directions on decision making for what are the most optimal parameters based on your plots and metrics can be found in Paris et al. 2017.
