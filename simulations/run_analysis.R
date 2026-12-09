#! /usr/bin/env Rscript

library(getopt)

spec <- matrix(c(
  'file',       'i', 1, "character",
  'formula',    'f', 1, "character",
  "coefTest",   't', 1, "character",
  'cluster_id', 'c', 1, "character",
  'methods',    'm', 1, "character",
  'nthreads',   'r', 1, "integer",
  'output',     'o', 1, "character"
), byrow=TRUE, ncol=4)

# Parse command line arguments
opt <- getopt(spec)

if( is.null(opt$nthreads) ){
  opt$nthreads = 1
}

# load analysis code
message("Loading packages...")
suppressPackageStartupMessages({
library(arrow)
})
source("/hpc/users/hoffmg01/work/lucida_analysis/simulations/de_methods.R")

# read data
message("Read file")

if( grepl("\\.h5ad$", opt$file ) ){
  sce.sim <- readH5AD( opt$file )
}else if( grepl("\\.zarr$", opt$file ) ){
  sce.sim <- readZarr( opt$file, verbose=TRUE, ncores=opt$nthreads )
  colData(sce.sim) <- DataFrame(as.data.frame(colData(sce.sim)))
}else{
  stop("File extension issue: ", opt$file)
}

# read metadata
pattern <- opt$file %>%
        basename %>%
        gsub("^sim_", "metadata_", .) %>%
        gsub("recode\\.(h5ad|zarr)$", ".*.RDS", .)

files <- dir(
  path = dirname(opt$file), 
  pattern = pattern, 
  full.names =  TRUE)

md <- lapply(files, readRDS) %>%
  bind_rows
metadata(sce.sim) <- md

# select methods to run
if( file.exists(opt$methods) ){
  # read file storing method
  methods <- read.table(opt$methods)$V1
}else{
  # get single method
  methods <- opt$methods
}

formula <- as.formula(opt$formula)

ran_var <- all.vars(findbars(formula)[[1]])
n_samples <- nlevels(colData(sce.sim)[,ran_var])

# Run analysis
message("Run analysis...")
res <- run_analysis(sce.sim, 
      formula = formula, 
      coefTest = opt$coefTest,
      cluster_id = opt$cluster_id, 
      methods = methods,
      nthreads = opt$nthreads)

# Get sim params
file <- gsub("_recode.(h5ad|zarr)$", ".info.RDS", opt$file)
params <- readRDS(file)

# identifier for this simulation
simID <- paste(params, collapse="_")

# write results to parquet
res$df %>%
  mutate(simID = simID,
    cluster_id = factor(cluster_id),
    ID = factor(ID)) %>%
  write_parquet( sink = opt$out)

# write timings to file
time.file = gsub(".parquet", "_time.parquet", opt$out)

res$df.time %>%
  mutate(simID = simID) %>%
  write_parquet( sink = time.file )






















