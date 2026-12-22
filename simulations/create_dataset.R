#! /usr/bin/env Rscript

library(getopt)

spec <- matrix(c(
  'fit',            'i', 1, "character",
  'data',           'd', 1, "character",
  'subject',        'u', 1, "character",
  'covariates',     'c', 1, "character",
  'logFC',          'l', 1, "numeric",
  'pDE',            'p', 1, "numeric",
  'trajectory',     't', 0, "logical",
  'libScaleFactor', 's', 1, "numeric",
  'seed',           'e', 1, "integer",
  'output',         'o', 1, "character"
), byrow=TRUE, ncol=4)

# Parse command line arguments
opt <- getopt(spec)

suppressPackageStartupMessages({
library(lucida)
library(SingleCellExperiment)
library(tidyverse)
library(anndataR)
# library(zellkonverter)
library(DelayedArray)
library(RhpcBLASctl)
})

omp_set_num_threads(1)

# load lucida model
fit <- readRDS( opt$fit )
data <- readRDS( opt$data )

# set seed
set.seed(opt$seed)

# Set trait for simulations
if( !is.null(opt$trajectory) ){
  # Continuous, vary across subject
  data$Dx = rnorm(nrow(data))
}else{
  # Constant within each subject
  data$Dx = "Control"
  Dx_lvls = sample(levels(data[[opt$subject]]), nlevels(data[[opt$subject]])/2)
  data$Dx[data[[opt$subject]] %in% Dx_lvls] = "Disease"
}

formula <- paste("~(1|", opt$subject, ")")
if( nchar(opt$covariates) > 0 ){
  formula <- paste(formula, "+", opt$covariates)
}
formula <- as.formula(formula)

# subset covariates to those needed
vs <- c("libSize", "Dx", "class", "subclass", all.vars(formula))
data <- data[,vs]

# for each cell type
for( CT in names(fit) ){

  # Simulate based on fit
  sce.sim <- simulateCountData(
    fit = fit[CT], 
    formula = formula, 
    data = data, 
    target = "Dx", 
    logFC = opt$logFC, 
    pDE = opt$pDE, 
    libScaleFactor = opt$libScaleFactor,
    nthreads = 1,
    verbose = TRUE)

  counts(sce.sim) <- DelayedArray(counts(sce.sim))

  # save simulation parameters
  metadata(sce.sim)$params$seed <- opt$seed
  metadata(sce.sim)$params$nDonor <- nlevels(colData(sce.sim)[,opt$subject])

  # write params to separate file
  params <- metadata(sce.sim)$params
  params$nDonor <- length(unique(data[[opt$subject]]))

  file = gsub("h5ad$", "info.RDS", opt$output)
  saveRDS(params, file = file)

  # only data.frame is readable to python
  metadata(sce.sim) <- metadata(sce.sim)$info %>%
                        as.data.frame

  out <- opt$output %>%
    gsub(".h5ad$", paste0("_", CT, ".RDS"), .) %>%
    gsub("sim_", "metadata_", .)
  saveRDS(metadata(sce.sim), out)

  # # write to file
  # out <- gsub(".h5ad$", paste0("_", CT, ".h5ad"), opt$output)
  # write_h5ad(sce.sim, out, mode="w", compression="none")

  # writeH5AD(sce.sim, out)

  # write in 2 chunks
  ###################

  # so echo batch cntains < 2^31 non-zeros
  i = seq(1, ncol(sce.sim), length.out=3)

  out <- gsub(".h5ad$", paste0("_", CT, "_batch1.h5ad"), opt$output)
  write_h5ad(sce.sim[,seq(i[1], i[2])], out, mode="w", compression="none")

  out <- gsub(".h5ad$", paste0("_", CT, "_batch2.h5ad"), opt$output)
  write_h5ad(sce.sim[,seq(i[2]+1, i[3])], out, mode="w", compression="none")
}







