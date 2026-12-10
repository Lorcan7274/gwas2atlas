#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(susieR))

a <- commandArgs(trailingOnly = TRUE)
if (length(a) != 9) stop("usage: susie_rss.R Z_FILE LD_F32 N MAX_CAUSAL COVERAGE OUT_PREFIX PRIOR_FILE|none ESTIMATE_RESIDUAL_VARIANCE CHECK_LD")
z <- scan(a[1], quiet = TRUE)
m <- length(z)
R <- readBin(a[2], "numeric", n = m * m, size = 4)
dim(R) <- c(m, m)
n <- as.numeric(a[3])
prior <- if (a[7] == "none") NULL else scan(a[7], quiet = TRUE)

s <- if (as.logical(a[9])) format(estimate_s_rss(z, R, n = n)) else "NA"
writeLines(s, paste0(a[6], ".susie.lambda.txt"))
invisible(gc())

fit <- susie_rss(z = z, R = R, n = n, L = as.integer(a[4]), coverage = as.numeric(a[5]),
                 prior_weights = prior, estimate_residual_variance = as.logical(a[8]))
cs <- rep(NA_integer_, m)
for (i in seq_along(fit$sets$cs)) cs[fit$sets$cs[[i]]] <- i

write.table(data.frame(pip = fit$pip, cs = cs), paste0(a[6], ".susie.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
