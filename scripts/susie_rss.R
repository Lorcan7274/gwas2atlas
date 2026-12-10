#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(susieR))

a <- commandArgs(trailingOnly = TRUE)
if (length(a) != 6) stop("usage: susie_rss.R Z_FILE LD_FILE N MAX_CAUSAL COVERAGE OUT_PREFIX")
z <- scan(a[1], quiet = TRUE)
R <- as.matrix(read.table(a[2]))
n <- as.numeric(a[3])

fit <- susie_rss(z = z, R = R, n = n, L = as.integer(a[4]), coverage = as.numeric(a[5]))
cs <- rep(NA_integer_, length(z))
for (i in seq_along(fit$sets$cs)) cs[fit$sets$cs[[i]]] <- i

write.table(data.frame(pip = fit$pip, cs = cs), paste0(a[6], ".susie.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(format(estimate_s_rss(z, R, n = n)), paste0(a[6], ".susie.lambda.txt"))
