suppressPackageStartupMessages({
library(lucida)
library(SingleCellExperiment)
library(GenomicDataStream)
library(tidyverse)
library(nebula)
library(dreamlet)
library(reformulas)
library(muscat)
library(glmGamPoi)
library(MAST)
library(RhpcBLASctl)
})


run_edgeR_DESeq2 <- function(pb, formula, coefTest, method, cluster_id, sample_id){

  res.de <- lapply( assayNames(pb), function(CT){

    # colData
    d1 <- colData(pb) %>%
            data.frame %>%
            rownames_to_column("id") %>%
            as_tibble

    # Aggregated means for each cell type
    d2 <- metadata(pb)$aggr_means %>%
            data.frame %>%
            as_tibble %>%
            rename("cluster_id" = sym(cluster_id),
              id = sym(sample_id)) %>%
            filter(cluster_id == CT)

    # join
    data <- inner_join(d1, d2, by=c("id"))      

    keep <- which(colSums2(assay(pb, CT)) > 500)

    design <- model.matrix(nobars(formula), data[keep,])

    contrast <- makeContrasts(contrasts=coefTest, levels=design)

    if( method == "edgeR"){
      res <- muscat:::.edgeR( 
        x = pb[,keep], 
        k = CT,
        design = design,
        coef = NULL,
        contrast = contrast,
        ct = "contrast",
        cs = coefTest,
        treat = FALSE
      )
    }else if( method == "DESeq2"){
      res <- muscat:::.DESeq2( 
        x = pb[,keep], 
        k = CT,
        design = design,
        contrast = contrast,
        ct = "contrast",
        cs = coefTest
      )
    }
    
    res
  })

  # remove empty clusters
  rmv <- vapply(res.de, is.null, logical(1))
  res.de <- res.de[!rmv]

  # return results table
  tab <- lapply(res.de, function(x) x$table) %>% 
    bind_rows %>%
    tibble %>%
    mutate(
      Method = method) %>%
    dplyr::rename(ID = "gene", 
        P.Value = "p_val")

  if( method == "DESeq2"){
    tab <- tab %>%
      dplyr::select(-baseMean, -lfcSE, -stat, -p_adj.loc)
  }
  if( method == "edgeR"){
    tab <- tab %>%
      dplyr::select(-logCPM, -F, -p_adj.loc)
  }
  tab
}

run_MAST = function(sce, formula, cluster_id, nthreads = 1){

  options(mc.cores = nthreads) 

  old_threads <- blas_get_num_procs()
  on.exit(blas_set_num_threads(old_threads), add = TRUE)
  blas_set_num_threads(1)

  lapply( unique(sce[[cluster_id]]), function(CT){
    message(CT)
    # cells of given type
    idx = (sce[[cluster_id]] == CT)

    # subset cells
    sceSub = sce[,idx]

    # read into memory as sparse matrix
    # counts(sceSub) = as(counts(sceSub), "dgCMatrix")

    # filter genes
    keep = BatchRegression:::filter_responses(counts(sceSub), "nb", 0.001, 0.001)
    sceSub = sceSub[keep,]

    # Convert to new data structure
    sca = FromMatrix(
        exprsArray = list(et = counts(sceSub)),
        cData = colData(sceSub) %>% 
          as.data.frame %>%
          droplevels,
          check_sanity=FALSE)

    # grouping variable
    ran_var <- all.vars(findbars(formula)[[1]])

    sca[[ran_var]] = factor(sca[[ran_var]])

    # fit MAST model
    fit = zlm(formula, sca, method="glmer", ebayes=FALSE)

    # get results
    res = summary(fit)
     
    res$datatable %>% 
      as_tibble %>% 
      # filter(contrast == "Statusstim") %>%
      filter(!is.na(z)) %>%
      filter(component == "logFC") %>%
      mutate(P.Value = 2*pnorm(abs(z), lower.tail=FALSE)) %>%
      rename(ID = primerid, logFC = coef ) %>%
      mutate(cluster_id = CT) %>%
      select(cluster_id, ID, contrast, logFC, P.Value) 
  }) %>%
    bind_rows
}


run_nebula = function(sce, formula, cluster_id, method="LN", nthreads = 1){

  old_threads <- omp_get_max_threads()
  on.exit(omp_set_num_threads(old_threads), add = TRUE)
  omp_set_num_threads(1)

  lapply( unique(sce[[cluster_id]]), function(CT){
    message(CT)
    # cells of given type
    idx = (sce[[cluster_id]] == CT)

    # subset cells
    sceSub = sce[,idx]

    # grouping variable
    ran_var <- all.vars(findbars(formula)[[1]])

    # order cells by grouping variable
    sceSub = sceSub[,order(sceSub[[ran_var]])]

    data = colData(sceSub)
    data = droplevels(data)

    success = TRUE
    if( nlevels(data[[ran_var]]) < 3 ){
      success = FALSE
    }

    tryCatch(
      {design = model.matrix(nobars(formula), data)},
      error = function(e) success <<- FALSE)

    if( ! success ) return(NULL)

    countMatrix = counts(sceSub)
    countMatrix = as(countMatrix, "dgCMatrix")

    keep = BatchRegression:::filter_responses(countMatrix, "nb", 0.001, 0.001)

    fit = nebula( 
      count = countMatrix[keep,], 
      id = data[[ran_var]], 
      pred = design, 
      offset = sceSub$libSize, 
      method = method, 
      ncore = nthreads)
    
    tibble(cluster_id = CT, 
            ID = fit$summary$gene,
            fit$summary %>% 
      dplyr::select(-gene, -gene_id), 
            fit$overdispersion) %>%
      dplyr::rename(sigSq_g = "Subject") %>%
      mutate(theta = 1 / Cell) %>%
      dplyr::select(-Cell)
    }) %>%
    bind_rows
}

# Add dispersion to edgeR, DESeq2
# in pbDS(), remove design matrix from filterExpr()
# remotes::install_github("GabrielHoffman/muscat")
# remotes::install_github("GabrielHoffman/nebula") 
# needs RcppEigen 0.3, new versio is 0.5
stopifnot(packageVersion("muscat") == "1.25.4")


run_analysis <- function( sce.sim, formula, coefTest, cluster_id, sample_id = as.character(findbars(formula)[[1]])[3], methods, nthreads = 1, include_metadata = TRUE){

  validMethods <- c(  
    "lucida",
    "lucida [1 step]",
    "lucida [Bayesian]",
    "lucida [pb]",
    "nebula",
    "nebula_HL",
    "dreamlet",
    "DESeq2",
    "edgeR",
    "glmGamPoi",
    "MAST")

  stopifnot( all(methods %in% validMethods))

  df <- tibble()
  df.time <- list()

  # lucida 
  if( "lucida" %in% methods ){
    df.time[["lucida"]] <- system.time({
    fit.lucida <- lucida(sce.sim, formula, cluster_id, nthreads = nthreads, nreaders = floor(nthreads/2), verbose=FALSE)
    })

    # merge with expression magnitude information
    df_mu <- lapply( names(fit.lucida), function(x){
      tibble(cluster_id = x,
        ID = rownames(coef(fit.lucida[[x]]$fit)),
        mu = fit.lucida[[x]]$fit$mu_mean)
    }) %>%
      bind_rows

    df <- bind_rows(df,
            lucida::results(fit.lucida, coefTest, expand=TRUE) %>%
            mutate(Method = "lucida") %>%
            select(-AveExpr))
  }

  # lucida one step
  if( "lucida [1 step]" %in% methods ){

    df.time[["lucida [1 step]"]] <- system.time({
    fit.lucida1 <- lucida(sce.sim, formula, cluster_id, shrinkDispersion=FALSE, nthreads = nthreads, verbose=FALSE)
    })

    df <- bind_rows(df,
            lucida::results(fit.lucida1, coefTest, expand=TRUE) %>%
            mutate(Method = "lucida [1 step]"))
  }

  if( any(c("dreamlet", "lucida [pb]", "DESeq2", "edgeR") %in% methods) ){
    df.time[["pseudobulk"]] <- system.time({
    # set metadata to NULL
    sce.sim2 = sce.sim
    metadata(sce.sim2) = list()
    pb <- aggregateToPseudoBulk(
          sce.sim2, 
         cluster_id = cluster_id,
         sample_id = sample_id)   
    })
  }

  # lucida pseudobulk
  if( "lucida [pb]" %in% methods ){
    df.time[["lucida [pb]"]] <- system.time({
    pb2 <- lapply(assayNames(pb), function(x){
      SingleCellExperiment(list(counts = assay(pb, x)), 
                colData = data.frame(colData(pb), 
                  cluster_id = x))
      })
    pb2 <- do.call(cbind, pb2)

    pb2$libSize = colSums(counts(pb2))
    pb2 = pb2[,pb2$libSize > 0]

    fit.pb = lucida(pb2, nobars(formula), cluster_id = 'cluster_id', nthreads = nthreads)
    })

    df <- bind_rows(df,
            lucida::results(fit.pb, coefTest, expand=TRUE) %>%
            mutate(Method = "lucida [pb]"))
  }

  # nebula
  if( "nebula" %in% methods ){

    df.time[["nebula"]] <- system.time({
    res.neb <- run_nebula(sce.sim, formula, cluster_id, nthreads = nthreads)
    })

    if( nrow(res.neb) > 0){
      df <- bind_rows(df,
            res.neb %>%
            dplyr::rename(logFC = paste0("logFC_", coefTest), 
            P.Value = paste0("p_", coefTest)) %>%
            dplyr::select(cluster_id, ID, logFC, P.Value, sigSq_g, theta) %>%
            mutate(FDR = p.adjust(P.Value)) %>%
            mutate(Method = "nebula"))
    }
  }


  if( "nebula_HL" %in% methods ){
    df.time[["nebula_HL"]] <- system.time({
    res.neb.HL <- run_nebula(sce.sim, formula, cluster_id, method="HL", nthreads = nthreads)
    })

    if( nrow(res.neb.HL) > 0){
      df <- bind_rows(df,
            res.neb.HL %>%
            dplyr::rename(logFC = paste0("logFC_", coefTest), 
            P.Value = paste0("p_", coefTest)) %>%
            dplyr::select(cluster_id, ID, logFC, P.Value, sigSq_g, theta) %>%
            mutate(FDR = p.adjust(P.Value)) %>%
            mutate(Method = "nebula_HL"))
    }
  }

  # MAST
 if( "MAST" %in% methods ){
    message("MAST")

    df.time[["MAST"]] <- system.time({
      res.mast <- run_MAST(sce.sim, formula, cluster_id, nthreads = nthreads) %>%
          filter(contrast == coefTest)
    })

    df <- bind_rows(df, res.mast) %>%
          mutate(FDR = p.adjust(P.Value)) %>%
          mutate(Method = "MAST") 
  }

  # dreamlet
  if( "dreamlet" %in% methods ){
    df.time[["dreamlet"]] <- system.time({
    res.proc <- processAssays(pb, nobars(formula), 
      min.cells = 1,
      min.count = 1,
      min.prop = 0.1
    )
    res.dl <- dreamlet(res.proc, nobars(formula))
    })

    df <- bind_rows(df,
            topTable(res.dl, coefTest, number=Inf) %>%
            as_tibble %>%
            mutate(Method = "dreamlet") %>%
            dplyr::rename(FDR = "adj.P.Val", cluster_id = "assay") %>%
            dplyr::select(-t, -B, -z.std, -AveExpr))
  }

  # muscat: edgeR, DESeq2
  if( any(c("edgeR", "DESeq2") %in% methods) ){

    mth.include = c("edgeR", "DESeq2")[c("edgeR", "DESeq2") %in% methods]

    res <- lapply(mth.include, function(method){
      df.time[[method]] <<- system.time({
       tab <- run_edgeR_DESeq2(pb, formula, coefTest, method, cluster_id, sample_id)})
      tab
      }) %>%
      bind_rows

    df <- bind_rows(df, res)
  }

  # glmGamPoi
  if( "glmGamPoi" %in% methods ){

    df.time[["glmGamPoi"]] <- system.time({

    x1 <- all.vars(nobars(formula))[1]
    x2 <- all.vars(findbars(formula)[[1]])
    sce.sim$id <- paste(colData(sce.sim)[,x1], 
                      colData(sce.sim)[,x2])

    sce.pb <- pseudobulk( sce.sim, group_by = vars(id, !!sym(cluster_id), Dx))

    include <- setdiff(c("id", cluster_id, all.vars(formula)), x1)

    info <- colData(sce.pb) %>% 
            as.data.frame %>% 
            left_join( colData(sce.sim)[,include] %>%
              unique %>%
              as.data.frame, by=c("id", cluster_id)) %>%
            as_tibble

    # summarize covariates at pseudobulk level
    a = c(x2, cluster_id)
    info <- info %>%
      group_by(pick(all_of(a))) %>%
      summarize(
        across(where(is.numeric), \(x) mean(x, na.rm = TRUE)), 
        across(where(is.factor), \(x) x[1]),
        across(where(is.character), \(x) x[1]),
        # .groups = "drop"
        )

    i <- match(
      paste(sce.pb$id, sce.pb[[cluster_id]]), 
      paste(info$id, info[[cluster_id]]))

    colData(sce.pb) <- DataFrame(info[i,])

    # coefID <- paste0(x1, levels(factor(colData(sce.pb)[[x1]]))[2])

    CTs <- unique(colData(sce.pb)[[cluster_id]])
    res.gp <- lapply( CTs, function(CT){
      message(CT)
      sceSub <- sce.pb[,colData(sce.pb)[[cluster_id]] == CT]
      fit.gp <- glm_gp(sceSub, nobars(formula))

      test_de( fit.gp, coefTest, compute_lfc_se=TRUE) %>%
        as_tibble %>%
        dplyr::rename(ID = name, P.Value = pval, logFC = lfc, se = lfc_se) %>%
        mutate(cluster_id = CT) %>%
        dplyr::select(cluster_id, ID, logFC, se, P.Value) %>%
        filter(!is.na(se)) %>%
        inner_join(data.frame(
          ID = names(fit.gp$overdispersions),
          theta = 1/fit.gp$overdispersions))
    }) %>%
      bind_rows %>%
      mutate( FDR = p.adjust(P.Value, "BH")) %>%
      mutate(Method = "glmGamPoi")
      })

    df <- bind_rows(df, res.gp)
  }

  if( (nrow(df) > 0) && include_metadata && length(metadata(sce.sim)) != 0){

    df <- df %>% 
      inner_join(metadata(sce.sim) %>%
        as_tibble, by=c('cluster_id', "ID"))
  } 

  if( nrow(df) > 1 ){
    df = df %>%
      mutate(Method = factor(Method, validMethods)) %>%
      droplevels
  }

  if( "lucida" %in% methods ){
    df <- df %>%
          left_join(df_mu, by=c("cluster_id", "ID"))
  }

  # join df.time
  df.time2 = lapply(names(df.time), function(Method){
    data.frame(Method = Method, t(data.frame(df.time[[Method]])))
    }) %>%
  bind_rows %>%
  tibble

  list(df = df, df.time = df.time2)
}





