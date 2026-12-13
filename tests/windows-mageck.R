args <- commandArgs(trailingOnly = TRUE)
runtime_root <- normalizePath(args[1], mustWork=TRUE)
engine <- normalizePath(args[2], mustWork=TRUE)
source(file.path(engine, "inst/worker/modules/mageck.R"), encoding="UTF-8")
stopifnot(l10n_info()[["UTF-8"]])
out <- file.path(tempdir(), "中文 路径")
set.seed(42)
d <- data.frame(key=sprintf("%04d",1:400),group=rep(sprintf("X%03d",1:100),each=4),
                a=rpois(400,100),b=rpois(400,100),c=rpois(400,100),d=rpois(400,100))
r <- run_mageck_rra(d, list(gRNA_col="key",gene_col="group",
    condition1_replicate_cols=c("a","b"),condition2_replicate_cols=c("c","d")),out)
print(r$settings)
stopifnot(nrow(r$genes)==100L,nrow(r$guides)==400L, all(file.exists(unlist(r$files))))
cat("PASS: MAGeCK / RRA:", nrow(r$genes), nrow(r$guides), "\n")
