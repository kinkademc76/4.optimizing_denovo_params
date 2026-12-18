library(ggplot2)

d <- read.delim("paris_metrics.tsv", fill = TRUE)   # your table
d <- d[complete.cases(d), ]

series <- rbind(
  transform(d[d$M == 2 & d$n == 0, ], series = "m (M=2, n=0)", x = m),
  transform(d[d$m == 3 & d$n == 0, ], series = "M (m=3, n=0)", x = M),
  transform(d[d$m == 3 & d$M == 2, ], series = "n (m=3, M=2)", x = n),
  transform(d[d$m == 3 & d$M == d$n, ], series = "M = n (m=3)", x = M))

plot_metric <- function(column, label) {
  ggplot(series, aes(x, .data[[column]])) +
    geom_line() + geom_point() +
    facet_wrap(~series, scales = "free_x") +
    scale_x_continuous(breaks = 0:20) +
    labs(x = "Parameter value", y = label, title = label) +
    theme_bw()
}

print(plot_metric("r_loci", "Loci passing filter"))
print(plot_metric("poly_loci", "Polymorphic loci"))
print(plot_metric("snps_sumstats", "SNPs"))
print(plot_metric("cov_mean", "Mean coverage"))

snp_classes <- c("loci_1snp", "loci_2snp", "loci_3snp", "loci_4snp", "loci_5plus_snp")
comp <- do.call(rbind, lapply(snp_classes, function(k)
  data.frame(series = series$series, x = series$x, snps = k, loci = series[[k]])))

print(ggplot(comp, aes(factor(x), loci, fill = snps)) +
  geom_col(position = "fill") +
  facet_wrap(~series, scales = "free_x") +
  scale_fill_viridis_d(labels = c("1", "2", "3", "4", "5+")) +
  labs(x = "Parameter value", y = "Proportion of loci", fill = "SNPs",
       title = "SNPs per locus") +
  theme_bw())
