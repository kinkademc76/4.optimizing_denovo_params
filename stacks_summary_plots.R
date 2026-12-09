# Plots for choosing m, M and n from a one-row-per-run Stacks summary table.
# Usage: Rscript stacks_summary_plots.R run_summary.tsv
library(data.table)
library(ggplot2)

args <- commandArgs(trailingOnly = TRUE)
infile <- if (length(args)) args[1] else "run_summary.tsv"
OUT <- "plots"
R_LABEL <- "r-filtered loci"   # e.g. "r80 loci" if populations was run with 0.8
dir.create(OUT, showWarnings = FALSE)

d <- as.data.table(read.delim(infile, fill = TRUE))
bad <- !complete.cases(d)
if (any(bad)) message("Dropping incomplete rows: ", paste(d$run[bad], collapse = ", "))
d <- d[!bad]

d[, `:=`(snps_per_poly = snps_sumstats / poly_loci,
         pct_5plus = 100 * loci_5plus_snp / poly_loci,
         pct_retained = 100 * r_loci / genotyped_loci)]

# One series per parameter; the other two are held fixed
series <- rbind(
  d[M == 2 & n == 0][, `:=`(param = "m (M=2, n=0)", value = m)],
  d[m == 3 & n == 0][, `:=`(param = "M (m=3, n=0)", value = M)],
  d[m == 3 & M == 2][, `:=`(param = "n (m=3, M=2)", value = n)],
  d[m == 3 & M == n][, `:=`(param = "M = n (m=3)", value = M)])
series <- series[, if (.N > 1) .SD, by = param]   # need 2+ points to plot
setorder(series, param, value)

theme_set(theme_bw(base_size = 11))
line_plot <- function(vars, labels, file, title) {
  long <- rbindlist(lapply(seq_along(vars), function(i)
    series[, .(param, x = value, y = as.numeric(get(vars[i])),
               metric = labels[i])]))
  long[, metric := factor(metric, labels)]
  g <- ggplot(long, aes(x, y)) +
    geom_line() + geom_point(size = 2) +
    facet_wrap(vars(metric, param), scales = "free",
               ncol = uniqueN(long$param)) +
    scale_x_continuous(breaks = 0:20) +
    labs(x = "Parameter value", y = NULL, title = title)
  ggsave(file.path(OUT, file), g, width = 4 * uniqueN(long$param),
         height = 2.4 * length(vars) + 0.5, dpi = 300)
}

line_plot(c("r_loci", "poly_loci", "snps_sumstats"),
          c(R_LABEL, "Polymorphic loci", "SNPs"),
          "1_loci_snps.png", "Loci and SNPs")
line_plot(c("snps_per_poly", "pct_5plus", "max_snps_per_locus"),
          c("SNPs per polymorphic locus", "% loci with 5+ SNPs", "Max SNPs in a locus"),
          "2_overmerging.png", "Overmerging checks")
line_plot(c("genotyped_loci", "pct_retained", "cov_mean"),
          c("Genotyped loci", "% genotyped loci retained", "Mean coverage"),
          "3_data_quality.png", "Catalog size, retention and coverage")

# SNPs-per-locus composition
cols <- c("loci_1snp", "loci_2snp", "loci_3snp", "loci_4snp", "loci_5plus_snp")
comp <- melt(series, id.vars = c("param", "value"), measure.vars = cols,
             variable.name = "snps", value.name = "loci")
g <- ggplot(comp, aes(factor(value), loci, fill = snps)) +
  geom_col(position = "fill") +
  facet_wrap(~param, scales = "free_x") +
  scale_fill_viridis_d(labels = c("1", "2", "3", "4", "5+")) +
  labs(x = "Parameter value", y = "Proportion of polymorphic loci", fill = "SNPs")
ggsave(file.path(OUT, "4_snp_distribution.png"), g,
       width = 4 * uniqueN(comp$param), height = 4.5, dpi = 300)

# Step-to-step change, for decisions
steps <- series[, .(param, value, r_loci, poly_loci)]
steps[, `:=`(pct_change_r_loci = round(100 * (r_loci / shift(r_loci) - 1), 1),
             pct_change_poly = round(100 * (poly_loci / shift(poly_loci) - 1), 1)),
      by = param]
fwrite(steps, file.path(OUT, "step_changes.csv"))
print(steps)
