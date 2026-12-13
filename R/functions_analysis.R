#' Sum the top counts in each matrix margin.
#'
#' @description Calculates sums of the largest values per feature or barcode for sparse or iterable count matrices.
#'
#' @param matrix Sparse or iterable matrix to process.
#' @param top_n Number or numbers of largest values to include. Default is 50.
#' @param margin Matrix margin to process; use 1 for rows and 2 for columns. Default is 1.
#' @param chunk_size Optional number of rows or columns to process per chunk. Default is NULL.
#' @return A list of named numeric vectors, one vector for each requested top-n value.
#'
#' @note AI-assisted documentation.
SumTopN = function(matrix, top_n=50, margin=1, chunk_size=NULL){
    # Checks
    assertthat::assert_that(margin %in% c("1", "2"),
                            msg="Margin can only be 1 - rows or 2 - columns.")
    
    # Split counts into chunks for processing (if requested)
    chunks = NULL
    if (!is.null(chunk_size)) {
        if (margin == 1) {
            indices = 1:nrow(matrix)
        } else {
            indices = 1:ncol(matrix)
        }
        
        if (chunk_size < length(indices)) {
            chunks = split(indices, ceiling(seq_along(indices)/chunk_size))
            chunks = purrr::map(chunks, function(c) {
                if (margin == 1) {
                    mt = matrix[c, ]
                } else {
                    mt = matrix[, c]
                }
                return(mt)
            })
        }
    }
    
    if (!is.null(chunks)) {
        # Calculate for each chunk the top n sum (n can be one or more values)
        msg = paste("Sum up top", n, ifelse(margin==1, "barcodes", "features"))
        progr = progressr::progressor(along=chunks, message=msg)
        
        top_n_counts = furrr::future_map(chunks, function(counts) {
            progr()
            
            if (margin == 2) {
                # Per barcode
                if (!is(counts, "CsparseMatrix")) counts = as(counts, "CsparseMatrix")
                totals = Matrix::colSums(counts)
                
                # See here: https://stackoverflow.com/questions/59545714/r-matrix-package-meaning-of-the-attributes-in-the-CsparseMatrix-class-for-sparse-ma
                d = diff(counts@p) 
                col_lst = split(as.integer(counts@x)*(-1), rep.int(1:ncol(counts), d))  ## columns to list
                col_lst = lapply(col_lst, function(x) return(sort(x)*(-1)))
                
                top_n_cts = lapply(top_n, function(n) {
                    s = sapply(col_lst, function(x) return(sum(head(x, n))))
                    names(s) = names(totals[totals>0])
                    
                    if (length(s) == 0) s = c()
                    
                    if (sum(totals==0) > 0) {
                        s[names(totals[totals==0])] = 0
                        s = s[names(totals)]
                    }
                    
                    return(s)
                })
            } else {
                # Per feature
                if (!is(counts, "CsparseMatrix")) counts = as(counts, "CsparseMatrix")
                totals = Matrix::rowSums(counts)
                
                row_lst = split(as.er(counts@x)*(-1), counts@i) ## rows to list
                row_lst = lapply(row_lst, function(x) return(sort(x)*(-1)))
                
                top_n_cts = lapply(top_n, function(n) {
                    s = sapply(row_lst, function(x) return(sum(head(x, n))))
                    names(s) = names(totals[totals>0])
                    
                    if (length(s) == 0) s = c()
                    
                    if (sum(totals==0) > 0) {
                        s[names(totals[totals==0])] = 0
                        s = s[names(totals)]
                    }
                    
                    return(s)
                })
            }
            return(top_n_cts)
        }, .options = furrr::furrr_options(seed=getOption("random_seed")))
        progr(type='finish')
        
        # Now combine chunk results: each chunk has values for the top n sum where n can have multiple values
        top_n_counts = purrr::map(seq(top_n), function(i) {
            # Get top sums for this n value 
            top_n_cts = purrr::map(top_n_counts, i) %>% purrr::flatten_int()
            return(top_n_cts)
        })
    } else {
        # Convert to sparse matrix
        if (!is(matrix, "CsparseMatrix")) matrix = as(matrix, "CsparseMatrix")
        
        # Per barcode
        if (margin == 2) {
            # Per barcode
            totals = Matrix::colSums(matrix)
            
            d = diff(matrix@p) 
            col_lst = split(as.integer(matrix@x)*(-1), rep.int(1:ncol(matrix), d))  ## columns to list
            col_lst = lapply(col_lst, function(x) return(sort(x)*(-1)))
            
            top_n_counts = lapply(top_n, function(n) {
                s = sapply(col_lst, function(x) return(sum(head(x, n))))
                names(s) = names(totals[totals>0])
                
                if (length(s) == 0) s = c()
                
                if (sum(totals==0) > 0) {
                    s[names(totals[totals==0])] = 0
                    s = s[names(totals)]
                }
                
                return(s)
            })
        } else {
            # Per feature
            totals = Matrix::rowSums(matrix)
            
            row_lst = split(as.integer(matrix@x)*(-1), matrix@i) ## rows to list
            row_lst = lapply(row_lst, function(x) return(sort(x)*(-1)))
            
            top_n_counts = lapply(top_n, function(n) {
                s = sapply(row_lst, function(x) return(sum(head(x, n))))
                names(s) = names(totals[totals>0])
                
                if (length(s) == 0) s = c()
                
                if (sum(totals==0) > 0) {
                    s[names(totals[totals==0])] = 0
                    s = s[names(totals)]
                }
                
                return(s)
            })
        }
    }
    
    return(top_n_counts)
}

#' Calculate column percentages.
#'
#' @description Normalizes each matrix column to percentages while protecting empty columns from division by zero.
#'
#' @param mat Matrix-like object whose columns should be normalized.
#' @return A matrix with values expressed as percentages within each column.
#'
#' @note AI-assisted documentation.
CalculateColumnPerc = function(mat) {
  totals = colSums(mat)
  totals = ifelse(totals>0, totals, 1)
  return(t(t(mat) / totals) * 100)
}

#' Calculate medians across a matrix margin.
#'
#' @description Computes row-wise or column-wise medians for sparse or iterable matrices, optionally in chunks.
#'
#' @param matrix Sparse or iterable matrix to process.
#' @param margin Matrix margin to process; use 1 for rows and 2 for columns. Default is 1.
#' @param chunk_size Optional number of rows or columns to process per chunk. Default is NULL.
#' @param fun Optional function applied before summary statistics are calculated. Default is NULL.
#' @return A named numeric vector with median values for the selected margin.
#'
#' @note AI-assisted documentation.
CalculateMedians = function(matrix, margin=1, chunk_size=NULL, fun=NULL){
  # Checks
  assertthat::assert_that(margin %in% c("1", "2"),
                          msg="Margin can only be 1 - rows or 2 - columns.")
  
  # Split data into chunks of size chunk_size for parallel processing
  chunks = NULL
  if (!is.null(chunk_size)) {
    if (margin == 1) {
      indices = 1:nrow(matrix)
    } else {
      indices = 1:ncol(matrix)
    }
    
    if (chunk_size < length(indices)) {
      chunks = split(indices, ceiling(seq_along(indices)/chunk_size))
      chunks = purrr::map(chunks, function(c) {
        if (margin == 1) {
          mt = matrix[c, ]
        } else {
          mt = matrix[, c]
        }
        return(mt)
      })
    }
  }
  
  if (!is.null(chunks)) {
    # Analyse chunks in parallel
    # The number of workers can be configured with future::plan (at top level)
    msg = paste("Calculate medians per ", ifelse(margin==1, "barcodes", "features"))
    progr = progressr::progressor(along=chunks, message=msg)
    medians = furrr::future_map(chunks, function(counts) {
      progr()
      if (margin == 1) {
        # Analyse columns (per barcode)
        
        # If data is still an on-disk IterableMatrix, convert to sparse matrix
        if (!is(counts, "CsparseMatrix")) counts = as(counts, "CsparseMatrix")
        
        # Apply user-defined function stored in variable 'fun'
        if (!is.null(fun)) counts = fun(counts)
        
        # Calculate medians with function for sparse matrices
        mds = sparseMatrixStats::rowMedians(counts)
      } else {
        # Analyse rows (per feature)
        
        # If data is still an on-disk IterableMatrix, convert to sparse matrix
        if (!is(counts, "CsparseMatrix")) counts = as(counts, "CsparseMatrix")
        
        # Apply user-defined function stored in variable 'fun'
        if (!is.null(fun)) counts = fun(counts)
        
        # 
        mds = sparseMatrixStats::colMedians(counts)
      }
      return(mds)
    }, .options = furrr::furrr_options(seed=getOption("random_seed"))) %>% 
      purrr::flatten_dbl()
    progr(type='finish')
  } else {
    # If data is still an on-disk IterableMatrix, convert to sparse matrix
    if (!is(matrix, "CsparseMatrix")) matrix = as(matrix, "CsparseMatrix")
    
    # Apply user-defined function stored in variable 'fun'
    if (!is.null(fun)) matrix = fun(matrix)
    
    # Calculate medians
    if (margin == 1) {
      medians = sparseMatrixStats::rowMedians(matrix)
    } else {
      medians = sparseMatrixStats::colMedians(matrix)
    }
  }
  return(medians)
}

#' Calculate boxplot statistics across a matrix margin.
#'
#' @description Computes quartiles, whiskers and related summary statistics for rows or columns of sparse or iterable matrices.
#'
#' @param matrix Sparse or iterable matrix to process.
#' @param margin Matrix margin to process; use 1 for rows and 2 for columns. Default is 1.
#' @param chunk_size Optional number of rows or columns to process per chunk. Default is NULL.
#' @return A data frame or matrix-like object containing boxplot statistics for the selected margin.
#'
#' @note AI-assisted documentation.
CalculateBoxplotStats = function(matrix, margin=1, chunk_size=NULL){
  # Checks
  assertthat::assert_that(margin %in% c("1", "2"),
                          msg="Margin can only be 1 - rows or 2 - columns.")
  
  # Define chunks
  chunks = NULL
  if (!is.null(chunk_size)) {
    if (margin == 1) {
      indices = 1:nrow(matrix)
    } else {
      indices = 1:ncol(matrix)
    }
    
    if (chunk_size < length(indices)) {
      chunks = split(indices, ceiling(seq_along(indices)/chunk_size))
      chunks = purrr::map(chunks, function(c) {
        if (margin == 1) {
          mt = matrix[c, ]
        } else {
          mt = matrix[, c]
        }
        return(mt)
      })
    }
  }
  
  if (!is.null(chunks)) {
    # Analyse chunks
    msg = paste("Calculate boxplot stats per ", ifelse(margin==1, "barcodes", "features"))
    progr = progressr::progressor(along=chunks, message=msg)
    boxplot_stats = furrr::future_map_dfr(chunks, function(counts) {
      progr()
      if (!is(counts, "CsparseMatrix")) counts = as(counts, "CsparseMatrix")
      
      if (margin == 1) {
        mds = sparseMatrixStats::rowQuantiles(mt)
      } else {
        mds = sparseMatrixStats::colQuantiles(mt)
      }
      return(as.data.frame(mds))
    }, .options = furrr::furrr_options(seed=getOption("random_seed")))
    progr(type='finish')
  } else {
    # Convert to sparse matrix
    if (!is(matrix, "CsparseMatrix")) matrix = as(matrix, "CsparseMatrix")
    
    # Calculate medians
    if (margin == 1) {
      boxplot_stats = sparseMatrixStats::rowQuantiles(matrix, na.rm=TRUE)
    } else {
      boxplot_stats = sparseMatrixStats::colQuantiles(matrix, na.rm=TRUE)
    }
    boxplot_stats = as.data.frame(boxplot_stats)
  }
  
  colnames(boxplot_stats) = c("min", "q25", "q50", "q75", "max")
  iqr = boxplot_stats$q75 - boxplot_stats$q25
  boxplot_stats$IQR = ifelse(is.na(iqr), 0, iqr)
  
  boxplot_stats$lower_whisker = purrr::pmap_dbl(boxplot_stats, function(min, q50, IQR, ...) {
    if (IQR>0) {
      lower_whisker = q50 - 1.5*IQR
      if (lower_whisker < min) lower_whisker = min
    } else {
      lower_whisker = min
    }
    return(lower_whisker)
  })
  
  boxplot_stats$upper_whisker = purrr::pmap_dbl(boxplot_stats, function(q50, max, IQR, ...) {
    if (IQR > 0){
      upper_whisker = q50 + 1.5*IQR
      if (upper_whisker > max) upper_whisker = max
    } else {
      upper_whisker = max
    }
    return(upper_whisker)
  })
  
  return(boxplot_stats)
}

#' Calculate UCell module scores.
#'
#' @description Scores feature sets across cells with UCell, supporting chunked processing for large matrices.
#'
#' @param matrix Sparse or iterable matrix to process.
#' @param features Features to include.
#' @param chunk_size Optional number of rows or columns to process per chunk. Default is NULL.
#' @return A table of UCell scores for the requested feature sets.
#'
#' @note AI-assisted documentation.
CalculateModuleScoreUCell = function(matrix, features, chunk_size=NULL){
    #matrix = Seurat::GetAssayData(sc, layer="counts", assay=assay)
    #features = known_markers_list
    #chunk_size = 5000
    
    
    # Checks
    features_vect = purrr::flatten(features) %>% unlist() %>% unique()
    valid = features_vect %in% rownames(matrix)
    assertthat::assert_that(all(valid),
                            msg=FormatString("The following features were not found in the data: {features_vect[!valid]*}."))
    
    # Define chunks
    chunks = NULL
    if (!is.null(chunk_size)) {
        indices = 1:ncol(matrix)
        
        if (chunk_size < length(indices)) {
            chunks = split(indices, ceiling(seq_along(indices)/chunk_size))
            chunks = purrr::map(chunks, function(c) {
                mt = matrix[, c]
                return(mt)
            })
        }
    }
    
    if (!is.null(chunks)) {
        # Analyse chunks
        msg = paste("Calculate UCell scores for feature sets")
        progr = progressr::progressor(along=chunks, message=msg)
        ucell_scores = furrr::future_map_dfr(chunks, function(counts) {
            progr()
            if (!is(counts, "CsparseMatrix")) counts = as(counts, "CsparseMatrix")
            
            # Calculate scores with UCell
            ucell = UCell:::calculate_Uscore(counts,
                                    features=features,
                                    maxRank=1500,
                                    chunk.size=ncol(counts),
                                    BPPARAM=BiocParallel::SerialParam(),
                                    ncores=1,
                                    w_neg=1,
                                    ties.method="average",
                                    storeRanks=FALSE,
                                    force.gc=FALSE,
                                    name = "")
            if ("cells_AUC" %in% names(ucell[[1]])) {
              ucell = as.data.frame(ucell[[1]][["cells_AUC"]])
            } else if ("cells_U" %in% names(ucell[[1]])) {
              ucell = as.data.frame(ucell[[1]][["cells_U"]])
            } else {
              stop("The name of the UCell:::calculate_Uscore function (in functions_analysis.R/CalculateModuleScoreUCell) has changed - please check!")
            }
            rownames(ucell) = colnames(counts)
            return(ucell)
        }, .options = furrr::furrr_options(seed=getOption("random_seed")))
        progr(type='finish')
    } else {
        # Convert to sparse matrix
        if (!is(matrix, "CsparseMatrix")) matrix = as(matrix, "CsparseMatrix")
        
        # Calculate scores with UCell
        ucell_scores = UCell:::calculate_Uscore(matrix,
                                         features=features,
                                         maxRank=1500,
                                         chunk.size=ncol(matrix),
                                         BPPARAM=BiocParallel::SerialParam(),
                                         ncores=1,
                                         w_neg=1,
                                         ties.method="average",
                                         storeRanks=FALSE,
                                         force.gc=FALSE,
                                         name = "")
        # check and use correct name of UCell output
        if ("cells_AUC" %in% names(ucell_scores[[1]])) {
          ucell_scores = as.data.frame(ucell_scores[[1]][["cells_AUC"]])
        } else if ("cells_U" %in% names(ucell_scores[[1]])) {
          ucell_scores = as.data.frame(ucell_scores[[1]][["cells_U"]])
        } else {
          stop("The name of the UCell:::calculate_Uscore function (in functions_analysis.R/CalculateModuleScoreUCell) has changed - please check!")
        }
        rownames(ucell_scores) = colnames(matrix)
        
    }
    
    return(ucell_scores)
}



#' Calculate cell-cycle scores.
#'
#' @description Adds S-phase and G2M cell-cycle scores and phase calls to a Seurat object.
#'
#' @param sc Seurat object.
#' @param genes_s S-phase marker genes.
#' @param genes_g2m G2M-phase marker genes.
#' @param assay Assay to use; NULL uses the default assay when supported. Default is NULL.
#' @param verbose Whether to print progress messages. Default is TRUE.
#' @return The input Seurat object with updated cell-cycle metadata.
#'
#' @note AI-assisted documentation.
CCScoring = function(sc, genes_s, genes_g2m, assay=NULL, verbose=TRUE){
  if (is.null(assay)) assay = Seurat::DefaultAssay(sc)
  
  if (length(genes_s) >= 20 & length(genes_g2m) >= 20) {
    # For each layer (dataset)
    # since CellCycleScoring and AddModuleScore still cannot work with layers
    # In this case, we just keep the data layers
    layers = SeuratObject::Layers(sc, assay=assay, search="^data\\.")
    sc_split = purrr::map(layers, function(l) {
      # do not calculate nCount and nFeature
      op = options(Seurat.object.assay.calcn = FALSE)
      on.exit(expr = options(op), add = TRUE)
      
      data = SeuratObject::LayerData(sc, assay=assay, layer=l)
      s = CreateAssay5Object(data=data)
      s = CreateSeuratObject(s, assay=assay)
      return(s)
    })
    
    # Calculate cell cycle scores
    cell_cycle_scores = furrr::future_map_dfr(sc_split, function(s) {
        # Check that the genes exist
        genes_s_exists = genes_s %in% rownames(s[[assay]])
        genes_g2m_exists = genes_g2m %in% rownames(s[[assay]])
        
        
        if (sum(genes_s_exists) >= 20 & sum(genes_g2m_exists) >= 20) {
            s = Seurat::CellCycleScoring(s,
                                         s.features=genes_s[genes_s_exists],
                                         g2m.features=genes_g2m[genes_g2m_exists],
                                         assay=assay,
                                         verbose=verbose)
            cc_scores = s[[c("Phase", "S.Score", "G2M.Score")]]
            cc_scores[["CC.Difference"]] = cc_scores[["S.Score"]] - cc_scores[["G2M.Score"]]
        } else {
            barcodes = Cells(s)
            cc_scores = data.frame(Phase=rep(NA, length(barcodes)) %>% as.character(), 
                                   S.Score=rep(0, length(barcodes)) %>% as.numeric(), 
                                   G2M.Score=rep(0, length(barcodes)) %>% as.numeric(), 
                                   CC.Difference=rep(0, length(barcodes)) %>% as.numeric(),
                                   row.names=barcodes)
        }
        return(cc_scores)
    }, .options = furrr::furrr_options(seed=getOption("random_seed")))
  } else {
      barcodes = Cells(sc)
      cell_cycle_scores = data.frame(Phase=rep(NA, length(barcodes)) %>% as.character(), 
                                     S.Score=rep(0, length(barcodes)) %>% as.numeric(), 
                                     G2M.Score=rep(0, length(barcodes)) %>% as.numeric(), 
                                     CC.Difference=rep(0, length(barcodes)) %>% as.numeric(),
                                     row.names=barcodes)
  }
  
  # Add Phase factor levels
  cell_cycle_scores[["Phase"]] = factor(cell_cycle_scores[["Phase"]], levels=c("G1", "G2M", "S"))

  # Add to barcode metadata
  sc = Seurat::AddMetaData(sc, cell_cycle_scores)
  
  # Log command
  sc = Seurat::LogSeuratCommand(sc)
  
  return(sc)
}

#' Transform assay layers.
#'
#' @description Copies count layers to normalized data layers after applying either an identity or log transformation.
#'
#' @param sc Seurat object.
#' @param assay Assay to use; NULL uses the default assay when supported. Default is NULL.
#' @param layer Assay layer to use. Default is "counts".
#' @param save Name used for the saved output layer. Default is "data".
#' @param log Whether to apply log transformation. Default is FALSE.
#' @return A Seurat object with transformed layers added to the selected assay.
#'
#' @note AI-assisted documentation.
TransformData = function(sc, assay=NULL, layer="counts", save="data", log=FALSE) {
    if (is.null(assay)) assay = Seurat::DefaultAssay(sc)
    
    # Iterate over layers (datasets) and get size factors
    olayers = layers = unique(layer)
    layers = SeuratObject::Layers(sc[[assay]], layer)
    if (length(save) != length(layers)) {
        save = make.unique(names=gsub(pattern=olayers, replacement=save, x=layers))
    }
    
    for (i in seq_along(layers)) {
        l = layers[i]
        
        # Get counts
        counts = SeuratObject::LayerData(sc[[assay]], layer=l, fast=NA)
        
        # If requested apply log transformation, else it is just identity
        if (log) counts = log1p(counts)
        
        LayerData(sc[[assay]], 
                  layer=save[i], 
                  features=SeuratObject::Features(sc[[assay]], layer=l),
                  cells=SeuratObject::Cells(sc[[assay]], layer=l)) = counts
        
    }
    
    # Log command
    sc = Seurat::LogSeuratCommand(sc)
    
    return(sc)
}

#' Normalize data with scran.
#'
#' @description Applies scran pooled-size-factor normalization to count layers and saves normalized data layers.
#'
#' @param sc Seurat object.
#' @param assay Assay to use; NULL uses the default assay when supported. Default is NULL.
#' @param layer Assay layer to use. Default is "counts".
#' @param save Name used for the saved output layer. Default is "data".
#' @param chunk_size Optional number of rows or columns to process per chunk. Default is 50000.
#' @return A Seurat object with scran-normalized data layers.
#'
#' @note AI-assisted documentation.
NormalizeDataScran = function(sc, assay=NULL, layer="counts", save="data", chunk_size=50000) {
  if (is.null(assay)) assay = Seurat::DefaultAssay(sc)
  
  # Iterate over layers (datasets) and get size factors
  olayers = layers = unique(layer)
  layers = SeuratObject::Layers(sc[[assay]], layer)
  if (length(save) != length(layers)) {
    save = make.unique(names=gsub(pattern=olayers, replacement=save, x=layers))
  }
  SeuratObject::Misc(sc[[assay]], slot="scran_sizefactors") = list()
  
  for (i in seq_along(layers)) {
    l = layers[i]
    
    # Define chunks
    chunks = NULL
    if (!is.null(chunk_size)) {
      barcodes = SeuratObject::Cells(sc[[assay]], layer=l)
      
      if (chunk_size < length(barcodes)) {
        chunks = split(barcodes, ceiling(seq_along(barcodes)/chunk_size))
        chunks = purrr::map(chunks, function(c) {
          return(SeuratObject::LayerData(sc[[assay]], layer=l, fast=NA, cells=c))
        })
      }
    }
    
    # Calculate size factors per chunk
    if (!is.null(chunks)) {
      # Analyse chunks
      msg = paste("Calculate size factors for layer", l)
      progr = progressr::progressor(along=chunks, message=msg)
      size_factors = furrr::future_map(chunks, function(counts) {
        progr()
        # Convert to CsparseMatrix and create
        if (!is(data, "CsparseMatrix")) counts = as(counts, "CsparseMatrix")
      
        # Convert to SingleCellExperiment, cluster and compute size factors per cluster
        # Note: These are already centered
        counts = SingleCellExperiment::SingleCellExperiment(list(counts=counts))
        clusters = scran::quickCluster(counts, min.size=100)
        sf = scran::calculateSumFactors(counts, clusters=clusters)
        sf = setNames(sf, colnames(counts))
        return(sf)
      }, .options = furrr::furrr_options(seed=getOption("random_seed")))
      size_factors = purrr::flatten(size_factors) %>% unlist()
      progr(type='finish')
    } else {
      # Convert to CsparseMatrix and create
      counts = SeuratObject::LayerData(sc[[assay]], layer=l, fast=NA)
      if (!is(counts, "CsparseMatrix")) counts = as(counts, "CsparseMatrix")
      
      # Convert to SingleCellExperiment, cluster and compute size factors per cluster
      # Note: These are already centered
      counts = SingleCellExperiment::SingleCellExperiment(list(counts=counts))
      clusters = scran::quickCluster(counts, min.size=100)
      size_factors = scran::calculateSumFactors(counts, clusters=clusters)
      size_factors = setNames(size_factors, colnames(counts))
    }
    
    # Now apply size factors and normalise
    counts = SeuratObject::LayerData(sc[[assay]], layer=l, fast=NA)
    counts = log1p(Matrix::t(Matrix::t(counts) / size_factors))
    
    LayerData(sc[[assay]], 
              layer=save[i], 
              features=SeuratObject::Features(sc[[assay]], layer=l),
              cells=SeuratObject::Cells(sc[[assay]], layer=l)) = counts
    SeuratObject::Misc(sc[[assay]], slot="scran_sizefactors")[[save[i]]] = size_factors
  }
  
  # Log command
  sc = Seurat::LogSeuratCommand(sc)
  
  return(sc)
}

#' Find variable features with scran.
#'
#' @description Identifies highly variable features using scran, either jointly across data or separately by dataset.
#'
#' @param sc Seurat object.
#' @param assay Assay to use; NULL uses the default assay when supported. Default is NULL.
#' @param nfeatures Number of variable features to select. Default is 2000.
#' @param combined Whether to analyze all data jointly before selecting features. Default is TRUE.
#' @return A Seurat object with variable features stored for the selected assay.
#'
#' @note AI-assisted documentation.
FindVariableFeaturesScran = function(sc, assay=NULL, nfeatures=2000, combined=TRUE) {
  if (is.null(assay)) assay = Seurat::DefaultAssay(sc)
  
  # Checks
  layers = SeuratObject::Layers(sc[[assay]], "^data")
  assertthat::assert_that(length(layers) > 0,
                          msg=FormatString("Could not find normalized data for assay {assay}."))
  
  # Get normalized data
  if (combined) {
    # Find features using all layers (dataset) together
    data = purrr::map(layers, function(l) {
      dt = SeuratObject::LayerData(sc, assay=assay, layer=l)
      
      # Convert to CsparseMatrix matrix
      if (!is(dt, "CsparseMatrix")) {
        dt = as(dt, "CsparseMatrix")
      }
      return(dt)
    })
    
    # Record to which dataset a cell belongs
    block = purrr::map(seq_along(layers), function(i) {
      b = rep(layers[i], ncol(data[[i]]))
      return(b)
    }) %>% purrr::flatten_chr()
    block = factor(block, levels=unique(block))
    
    # Find variable features using the entire dataset
    data = purrr::reduce(data, cbind)
    hvf_info = scran::modelGeneVar(data, block=block)
    hvf = scran::getTopHVGs(hvf_info, n=nfeatures)
    
    # Combine hvf_info tables
    hvf_info_lst = purrr::map(layers, function(l) {
      hvfi = hvf_info[["per.block"]][[l]]
      h = scran::getTopHVGs(hvfi, n=nfeatures)
      
      hvfi = as.data.frame(hvfi)
      hvfi$variable = rownames(hvfi) %in% h
      hvfi$rank = match(rownames(hvfi), h)
      colnames(hvfi) = paste0("vf_scran_", l, "_", colnames(hvfi))
      return(hvfi)
    })
    hvf_info = dplyr::bind_cols(hvf_info_lst)
  } else {
    # Find for each layer (dataset) separately
    
    # Find highly variable features per layer (dataset)
    hvf_info_lst = purrr::map(layers, function(l) {
      data = SeuratObject::LayerData(sc, assay=assay, layer=l)
      
      # Convert to CsparseMatrix matrix
      if (!is(data, "CsparseMatrix")) {
        data = as(data, "CsparseMatrix")
      }
      
      # Find highly variable genes with scran
      hvf_info = scran::modelGeneVar(data)
      hvf = scran::getTopHVGs(hvf_info, n=nfeatures)
      
      hvf_info = as.data.frame(hvf_info)
      hvf_info$variable = rownames(hvf_info) %in% hvf
      hvf_info$rank = match(rownames(hvf_info), hvf)
      
      colnames(hvf_info) = paste0("vf_scran_", l, "_", colnames(hvf_info))
      return(hvf_info)
    })
    names(hvf_info_lst) = layers
    
    # Get variable features per layer (dataset) and rank
    hvf_lst =purrr::map(layers, function(l) {
      var_col = paste0("vf_scran_", l, "_variable")
      rank_col = paste0("vf_scran_", l, "_rank")
      hvf = hvf_info_lst[[l]] %>% 
        dplyr::filter(!!sym(var_col)) %>%
        dplyr::arrange(!!sym(rank_col)) %>%
        rownames()
      return(hvf)
    })
    
    # Find a good overall set (from SeuratObject:::VariableFeatures.StdAssay)
    hvf = SeuratObject:::.SelectFeatures(hvf_lst, 
                                         all.features=intersect(x = slot(sc[[assay]], name = "features")[, layers]), 
                                         nfeatures = nfeatures)
    
    # Combine hvf_info tables
    hvf_info = dplyr::bind_cols(hvf_info_lst)
  }
  
  # Add to feature metadata
  hvf_info$var.features = rownames(hvf_info) %in% hvf
  hvf_info$var.features.rank = match(rownames(hvf_info), hvf)
  sc[[assay]] = SeuratObject::AddMetaData(sc[[assay]], metadata=hvf_info)
  
  # Set variable features
  SeuratObject::VariableFeatures(sc[[assay]]) = hvf
  
  # Log command
  sc = Seurat::LogSeuratCommand(sc)
  
  return(sc)
}

#' Run variable-feature selection.
#'
#' @description Dispatches variable-feature selection to the configured method and stores the result in the Seurat object.
#'
#' @param sc Seurat object.
#' @param feature_selection_method Variable-feature selection method.
#' @param num_variable_features Number of variable features to select. Default is 2000.
#' @param assay Assay to use; NULL uses the default assay when supported. Default is NULL.
#' @param verbose Whether to print progress messages. Default is TRUE.
#' @return A Seurat object with variable features updated for the selected assay.
#'
#' @note AI-assisted documentation.
FindVariableFeaturesWrapper = function(sc, feature_selection_method, num_variable_features=2000, assay=NULL, verbose=TRUE) {
  if (is.null(assay)) assay = Seurat::DefaultAssay(sc)
  
  # Check
  valid_feature_selection_methods = c("vst", "scran")
  assertthat::assert_that(feature_selection_method %in% valid_feature_selection_methods,
                          msg=FormatString("Variable features method must must be one of: {valid_feature_selection_methods*}."))
  
  # Find variable features
  if (feature_selection_method == "vst") {
    sc = Seurat::FindVariableFeatures(sc, 
                                      assay=assay, 
                                      selection.method="vst", 
                                      nfeatures=num_variable_features,
                                      verbose=verbose)
  } else if (feature_selection_method == "scran") {
    sc = FindVariableFeaturesScran(sc,
                                   assay=assay,
                                   nfeatures=num_variable_features,
                                   combined=TRUE)
  }
  
  return(sc)
}

#' Run dimensionality reduction.
#'
#' @description Runs a configured dimensionality-reduction method and stores the reduction with package metadata.
#'
#' @param sc Seurat object.
#' @param method Analysis method to run. Default is "pca".
#' @param name Name to assign to the generated result. Default is NULL.
#' @param assay Assay to use; NULL uses the default assay when supported. Default is NULL.
#' @param dim_n Number of dimensions to compute. Default is 50.
#' @param verbose Whether to print progress messages. Default is TRUE.
#' @return A Seurat object with a new dimensionality reduction.
#'
#' @note AI-assisted documentation.
RunDimRedWrapper = function(sc, method="pca", name=NULL, assay=NULL, dim_n=50, verbose=TRUE) {
  if (is.null(assay)) assay = Seurat::DefaultAssay(sc)
    
  # Checks
  method = tolower(method)
  valid_methods = c("pca")
  assertthat::assert_that(method %in% valid_methods,
                          msg=FormatMessage("Method is {method} but must be one of: {valid_methods*}."))
  
  # Reduction name and key
  if (is.null(name)) {
    reduction_name = paste0(method, "_pca") %>% tolower()
  } else {
    reduction_name = name
  }
  reduction_key = gsub("[\\._]+", " ", reduction_name) %>%
    stringr::str_to_title() %>%
    gsub(" ", "", .)
  reduction_key = paste0(reduction_key, "_")

  # Run dimensionality reduction
  if (method == "pca") {
    sc = Seurat::RunPCA(sc,
                        assay=assay,
                        verbose=verbose, 
                        npcs=min(dim_n, ncol(sc)), 
                        seed.use=getOption("random_seed"),
                        reduction.name=reduction_name,
                        reduction.key=reduction_key)
    
    # Set title and method in misc slot
    SeuratObject::Misc(sc[[reduction_name]], slot="title") = paste0("PCA", " (", assay, ")")
    SeuratObject::Misc(sc[[reduction_name]], slot="method") = "PCA"
  }

  # Set default assay for dimensionality reduction
  SeuratObject::DefaultAssay(sc[[reduction_name]]) = assay
  
  # Set as active dimensionality reduction
  DefaultReduct(sc, assay=assay) = reduction_name

  return(sc)
}

#' Integrate assay layers.
#'
#' @description Runs the selected Seurat layer-integration method and records the integrated reduction in the object.
#'
#' @param sc Seurat object.
#' @param integration_method Layer-integration method to run.
#' @param assay Assay to use; NULL uses the default assay when supported. Default is NULL.
#' @param orig_reduct Existing reduction used as integration input. Default is NULL.
#' @param new_reduct Name of the integrated reduction to create. Default is NULL.
#' @param new_reduct_suffix Optional suffix added to the generated reduction name. Default is NULL.
#' @param additional_args Additional method-specific arguments. Default is NULL.
#' @param verbose Whether to print progress messages. Default is TRUE.
#' @return A Seurat object with an integrated dimensionality reduction.
#'
#' @note AI-assisted documentation.
IntegrateLayersWrapper = function(sc, integration_method, assay=NULL, orig_reduct=NULL, new_reduct=NULL, new_reduct_suffix=NULL, additional_args=NULL, verbose=TRUE) {
  if (is.null(assay)) assay = Seurat::DefaultAssay(sc)
  if (is.null(orig_reduct)) orig_reduct = SeuratObject::DefaultDimReduc(sc)

  # Checks
  valid_integration_methods = c("CCAIntegration", "RPCAIntegration", "HarmonyIntegration", "FastMNNIntegration", "scVIIntegration")
  assertthat::assert_that(integration_method %in% valid_integration_methods,
                          msg=FormatString("Integration method method must be one of: {valid_integration_methods*}."))
  
  assertthat::assert_that(orig_reduct %in% SeuratObject::Reductions(sc),
                          msg=FormatString("Original reduction {orig_reduct} is not part of the Seurat object."))
  
  # Collect method-specific arguments that are always required (set only if they are not already set)
  integration_method_arg = integration_method
  if (integration_method == "CCAIntegration") {
    # Layers to use
    layers = SeuratObject::Layers(sc, assay=assay, search="^data\\.")
    
    # Name of new reduction
    new_reduct = paste0(assay, "_cca") %>% tolower()
    
    # Method call
    integration_method_arg = "CCAIntegration"
    
    # Reduction title
    new_reduct_title = "CCA"
  } else if (integration_method == "RPCAIntegration") {
    # Layers to use
    layers = SeuratObject::Layers(sc, assay=assay, search="^data\\.")
    
    # Name of new reduction
    new_reduct = paste0(assay, "_rpca") %>% tolower()
    
    # Method call
    integration_method_arg = "RPCAIntegration"
    
    # Reduction title
    new_reduct_title = "RPCA"
  } else if (integration_method == "HarmonyIntegration") {
    # Layers to use
    layers = SeuratObject::Layers(sc, assay=assay, search="^data\\.")
    
    # Name of new reduction
    new_reduct = paste0(assay, "_harmony") %>% tolower()
    
    # Method call
    integration_method_arg = "HarmonyIntegration"
    
    # Reduction title
    new_reduct_title = "Harmony"
  } else if (integration_method == "FastMNNIntegration") {
    # Layers to use
    layers = SeuratObject::Layers(sc, assay=assay, search="^data\\.")
    
    # Name of new reduction
    new_reduct = paste0(assay, "_mnn") %>% tolower()
    
    # Method call
    integration_method_arg = "FastMNNIntegration"
    
    # Name of batch-corrected assay
    if (!"reconstructed.assay" %in% names(additional_args)) additional_args[["reconstructed.assay"]] = paste0(assay, "mnn")
    
    # Add grouping information
    additional_args[["groups"]] = data.frame(group=SeuratObject::Idents(sc))
    
    # Reduction title
    new_reduct_title = "FastMNN"
  } else if (integration_method == "scVIIntegration") {
    # Layers to use
    layers = SeuratObject::Layers(sc, assay=assay, search="^counts\\.")
    
    # Name of new reduction
    new_reduct = paste0(assay, "_scvii") %>% tolower()
    
    # Method call
    integration_method_arg = scVIIntegration_Fixed

    # Conda environment for scVI
    if (!"conda_env" %in% names(additional_args)) additional_args[["conda_env"]] = reticulate::py_config()[["python"]]

    # Add grouping information
    additional_args[["groups"]] = data.frame(group=Idents(sc))
    
    # Reduction title
    new_reduct_title = "scVII"
  }
  
  # Normalization method argument
  if (!"normalization.method" %in% names(additional_args)) {
    if (integration_method != "FastMNNIntegration") additional_args[["normalization.method"]] = ifelse(grepl(pattern="sct", x=assay), "SCT", "LogNormalize")
  }
  
  # Additional suffix for name or new reduction
  if (!is.null(new_reduct_suffix)) {
    new_reduct = paste0(new_reduct, new_reduct_suffix)
  }
  
  # Call integration method
  sc = purrr::exec(Seurat::IntegrateLayers,
                   !!!c(list(sc,
                             method=integration_method_arg,
                             orig.reduction=orig_reduct,
                             assay=assay,
                             layers=layers,
                             new.reduction=new_reduct,
                             verbose=verbose),
                        additional_args)
                   )
  
  # Add title and method
  SeuratObject::Misc(sc[[new_reduct]], slot="title") = paste0(new_reduct_title, " (", assay,")")
  SeuratObject::Misc(sc[[new_reduct]], slot="method") = integration_method
  
  # Set as active dimensionality reduction
  DefaultReduct(sc, assay=assay) = new_reduct
  
  # Set default assay for dimensionality reduction
  SeuratObject::DefaultAssay(sc[[new_reduct]]) = assay
  
  # Fix key
  new_reduct_key = gsub("[\\._]+", " ", new_reduct) %>%
    stringr::str_to_title() %>%
    gsub(" ", "", .)
  new_reduct_key = paste0(new_reduct_key, "_")
  SeuratObject::Key(sc[[new_reduct]]) = new_reduct_key

  # Post-process
  if (integration_method == "CCAIntegration") {
    
  } else if (integration_method == "RPCAIntegration") {
    
  } else if (integration_method == "HarmonyIntegration") {
    
  } else if (integration_method == "FastMNNIntegration") {
    # Drop assay with corrected counts
    sc[[paste0(assay, "mnn")]] = NULL
    
  } else if (integration_method == "scVIIntegration") {
    
  }
  
  return(sc)
}

# This function is a copy of the scVIIntegration (from the SeuratWrappers) with some bugs fixed.
# We keep the original code (e.g. <- instead of =) and only fix the bugs.
#' Run fixed scVI integration.
#'
#' @description Runs the scVI integration workflow with local fixes for optional conda use and on-disk matrices.
#'
#' @param object Input object used by the analysis.
#' @param groups Optional group labels used by the integration workflow. Default is NULL.
#' @param features Features to include. Default is NULL.
#' @param layers Assay layers to use. Default is "counts".
#' @param conda_env Optional conda environment name. Default is NULL.
#' @param new.reduction Name of the output reduction. Default is "integrated.dr".
#' @param ndims Number of dimensions to compute. Default is 30.
#' @param nlayers Number of hidden layers for the model. Default is 2.
#' @param gene_likelihood Likelihood model used for gene counts. Default is "nb".
#' @param max_epochs Maximum number of model-training epochs. Default is NULL.
#' @param ... Additional arguments passed to downstream functions.
#' @return A named list containing the integrated dimensionality reduction.
#'
#' @note AI-assisted documentation.
scVIIntegration_Fixed = function (object, groups = NULL, features = NULL, layers = "counts", 
                                  conda_env = NULL, new.reduction = "integrated.dr", ndims = 30, 
                                  nlayers = 2, gene_likelihood = "nb", max_epochs = NULL, ...) 
{
  # BUG/FIX - AP: Only use conda environment if specified
  if (!is.null(conda_env)) reticulate::use_condaenv(conda_env, required = TRUE)
  
  # Import required Python modules
  sc <- reticulate::import("scanpy", convert = FALSE)
  scvi <- reticulate::import("scvi", convert = FALSE)
  anndata <- reticulate::import("anndata", convert = FALSE)
  scipy <- reticulate::import("scipy", convert = FALSE)
  if (is.null(max_epochs)) {
    max_epochs <- reticulate::r_to_py(max_epochs)
  }
  else {
    max_epochs <- as.integer(max_epochs)
  }
  
  # Define batches
  if (inherits(object, what = "SCTAssay")) {
    batches <- SeuratWrappers:::.FindSCTBatches(object)
  } else {
    batches <- SeuratWrappers:::.FindBatches(object, layers = layers)
    object <- JoinLayers(object = object, layers = "counts")
  }
  
  # BUG/FIX - AP: If on-disk matrices are used (with BPCells), convert to CsparseMatrix first
  counts_matrix <- as(t(SeuratObject::LayerData(object, layer="counts")[features, ]), "CsparseMatrix")
  adata <- sc$AnnData(X = scipy$sparse$csr_matrix(counts_matrix), 
                      obs = batches, 
                      var = object[[]][features,])
  
  # Set number of workers and batch size
  num_workers <- future::nbrOfWorkers()
  scvi$settings$dl_num_workers <- as.integer(num_workers)
  scvi$settings$num_threads <- as.integer(num_workers)
  scvi$settings$batch_size <- as.integer(512)
  
  # Set up scvi
  scvi$model$SCVI$setup_anndata(adata, batch_key = "batch")
  
  # Initialize and train the model
  model <- scvi$model$SCVI(adata = adata, 
                           n_latent = as.integer(x = ndims), 
                           n_layers = as.integer(x = nlayers), 
                           gene_likelihood = gene_likelihood)
  model$train(max_epochs = max_epochs)
  
  # Extract latent representation
  latent <- model$get_latent_representation()
  latent <- as.matrix(latent)
  rownames(latent) <- reticulate::py_to_r(adata$obs$index$values)
  colnames(latent) <- paste0(new.reduction, "_", 1:ncol(latent))
  suppressWarnings(latent.dr <- CreateDimReducObject(embeddings = latent, 
                                                     key = new.reduction))
  output.list <- list(latent.dr)
  names(output.list) <- new.reduction
  return(output.list)
}


#' Test cell enrichment by sample and cluster.
#'
#' @description Runs Fisher tests to estimate whether each sample is enriched for each cluster.
#'
#' @param sc Seurat object.
#' @return A table with enrichment counts, odds ratios and p-values.
#'
#' @note AI-assisted documentation.
CellsFisher = function(sc) {
  cell_samples = sc[[]] %>% dplyr::pull(orig.ident) %>% unique() %>% sort()
  cell_clusters = sc[[]] %>% dplyr::pull(seurat_clusters) %>% unique() %>% sort()
  out = matrix(0+NA, nrow=0, ncol=length(cell_clusters)) %>% as.data.frame()
  for(s in cell_samples) {
    ft.list = lapply(cell_clusters, function(cl) { 
      a = sc[[]] %>% dplyr::filter(orig.ident==s, seurat_clusters==cl) %>% dplyr::count() %>% as.numeric()
      b = sc[[]] %>% dplyr::filter(orig.ident!=s, seurat_clusters==cl) %>% dplyr::count() %>% as.numeric()
      c = sc[[]] %>% dplyr::filter(orig.ident==s, seurat_clusters!=cl) %>% dplyr::count() %>% as.numeric()
      d = sc[[]] %>% dplyr::filter(orig.ident!=s, seurat_clusters!=cl) %>% dplyr::count() %>% as.numeric()
      tbl.2by2 = matrix(c(a, b, c, d), ncol=2, nrow=2, byrow=TRUE)
      ft = fisher.test(tbl.2by2, alternative="greater")
      return(c(oddsRatio=round(as.numeric(ft$estimate), 2),
               p=formatC(as.numeric(ft$p.value), format="e", digits=1)))
    })
    ft.matrix = purrr::reduce(ft.list, .f=cbind)
    rownames(ft.matrix) = paste0(s, ".", rownames(ft.matrix))
    out = rbind(out, ft.matrix)
  }
  colnames(out) = paste0("Cl_", cell_clusters)
  return(out)
}

#' Run Seurat anchor integration.
#'
#' @description Performs Seurat anchor-based integration with configurable dimensions, reference samples and anchor parameters.
#'
#' @param sc Seurat object.
#' @param ndims Number of dimensions to compute. Default is 30.
#' @param reference Reference dataset or datasets used for integration. Default is NULL.
#' @param use_reciprocal_pca Whether to use reciprocal PCA. Default is FALSE.
#' @param verbose Whether to print progress messages. Default is FALSE.
#' @param assay Assay to use; NULL uses the default assay when supported. Default is "RNA".
#' @param k_filter Anchor filtering parameter passed to Seurat. Default is NULL.
#' @param k_weight Anchor weighting parameter passed to Seurat. Default is NULL.
#' @param k_anchor Anchor-search parameter passed to Seurat. Default is NULL.
#' @param k_score Anchor-scoring parameter passed to Seurat. Default is NULL.
#' @param vars_to_regress Metadata variables to regress out. Default is NULL.
#' @param min_cells Minimum number of cells required for analysis. Default is 1.
#' @return A Seurat object with integrated data and reduction results.
#'
#' @note AI-assisted documentation.
RunIntegration = function(sc, ndims=30, reference=NULL, use_reciprocal_pca=FALSE, verbose=FALSE, assay="RNA", k_filter=NULL, k_weight=NULL, k_anchor=NULL, k_score=NULL, vars_to_regress=NULL, min_cells=1) {
  # THIS FUNCTION NEEDS TO BE REVIEWED
  
  # Note: Assay names should only have numbers and letters
  # Warning: Keys should be one or more alphanumeric characters followed by an underscore (seurat/R/object.R)
  
  # Set defaults
  # Param k.filter: How many neighbors to use when filtering anchors
  if (is.null(k_filter)) k_filter = min(200, purrr::map_int(sc, ncol))
  # Param k.weight: Number of neighbors to consider when weighting anchors
  if (is.null(k_weight)) k_weight = min(100, purrr::map_int(sc, ncol))
  # Param k.anchor: How many neighbors to use when picking anchors
  if (is.null(k_anchor)) k_anchor = min(5, purrr::map_int(sc, ncol))
  # Param k_score: How many neighbors to use fo calculating scores
  if (is.null(k_score)) k_score = min(30, purrr::map_int(sc, ncol))
  
  # Param ndims: Number of dimensions cannot be larger than number of cells; note: Seurat gives an error that ndims must smaller than the number of cells
  ndims = min(c(ndims, purrr::map_int(sc, ncol)-1))
  
  # Param reference: split by comma and test if all entries are indices
  if (!is.null(reference)) {
    reference = trimws(unlist(strsplit(reference, ",")))
    if (any(is.na(suppressWarnings(as.numeric(reference))))) {
      # At least one entry is not an index, assume that the entries are names and match to get indices
      reference = match(reference, names(datasets))
      if (any(is.na(reference))) stop("RunIntegration: At least one reference dataset name could not be found in the datasets!")
      
    } else {
      # All entries are indices, just check that they are valid
      reference = as.numeric(reference)
      if (max(reference) > length(sc) | min(reference) < 1) stop("RunIntegration: Numeric index for the reference is either <1 or >length(samples)!")
    }
  }
  
  # Depending on assay RNA or SCT, integration is different
  if (assay == "RNA") {
    # Find RNA features that are consistently variable
    integrate_RNA_features = SelectIntegrationFeatures(object.list=sc,
                                                       nfeatures=3000,
                                                       verbose=verbose)
    
    # If reciprocal PCA is used for integration, scale integration features and use them to run PCA for each sample
    if (use_reciprocal_pca) {
      sc = purrr::map(sc, function(s) {
        s = Seurat::ScaleData(s,
                              assay="RNA",
                              features=integrate_RNA_features,
                              vars.to.regress=vars_to_regress,
                              verbose=verbose)
        s = Seurat::RunPCA(x,
                           assay="RNA",
                           npcs=min(c(50, ncol(s))),
                           features=integrate_RNA_features,
                           verbose=verbose)
        return(s)
      })
    }
    
    # Find integration anchors for assay RNA
    integrate_RNA_anchors = Seurat::FindIntegrationAnchors(object.list=sc, 
                                                           dims=1:ndims,
                                                           normalization.method="LogNormalize",
                                                           anchor.features=integrate_RNA_features, 
                                                           k.filter=k_filter,
                                                           k.anchor=k_anchor, 
                                                           k.score=k_score,
                                                           reference=reference,
                                                           verbose=verbose,
                                                           reduction=ifelse(use_reciprocal_pca, "rpca", "cca"))
    
    # Integrate RNA data 
    sc = Seurat::IntegrateData(integrate_RNA_anchors, 
                               new.assay.name="RNAintegrated",
                               normalization.method="LogNormalize",
                               dims=1:ndims,
                               k.weight=k_weight,
                               verbose=verbose)
    
    rm(integrate_RNA_anchors, integrate_RNA_features)
  } else if (assay == "SCT") {
    # Find integration anchors for assay SCT
    integrate_SCT_features = Seurat::SelectIntegrationFeatures(object.list=sc, 
                                                       nfeatures=3000,
                                                       verbose=verbose)
    
    # If reciprocal PCA is used for integration, run SCTransform on the integration features and use them to run PCA for each sample
    # NOTE: This might be that we run SCTransform twice
    if (use_reciprocal_pca) {
      min_npcs = 
      sc = purrr::map(sc, function(s) {
        s = SCTransform(s, 
                    vars.to.regress=vars_to_regress, 
                    min_cells=min_cells, 
                    verbose=verbose, 
                    return.only.var.genes=FALSE,
                    method=ifelse(packages_installed("glmGamPoi"), "glmGamPoi", "poisson")) 
        s = Seurat::RunPCA(x,
                           assay="SCT",
                           npcs=min(c(50, ncol(s))),
                           features=integrate_SCT_features,
                           verbose=verbose)
        return(s)
      })
    }
    
    # Ensure that sctransform residuals have been computed for each feature and subset scale.data to only contain residuals for the integration features
    sc = Seurat::PrepSCTIntegration(object.list=sc, 
                                 anchor.features=integrate_SCT_features, 
                                 assay=rep("SCT",length(sc)),
                                 verbose=verbose)
    
    # Find integration anchors for assay SCT
    integrate_SCT_anchors = Seurat::FindIntegrationAnchors(object.list=sc,
                                                   dims=1:ndims, 
                                                   normalization.method="SCT", 
                                                   anchor.features=integrate_SCT_features, 
                                                   k.filter=k_filter,
                                                   k.anchor=k_anchor,
                                                   k.score=k_score,
                                                   reference=reference,
                                                   verbose=verbose,
                                                   reduction=ifelse(use_reciprocal_pca, "rpca", "cca"))
    
    # Integrate SCT data
    sc = Seurat::IntegrateData(integrate_SCT_anchors, 
                                    new.assay.name="SCTintegrated",
                                    normalization.method="SCT",
                                    dims=1:ndims, 
                                    k.weight=k_weight,
                                    verbose=verbose)

    rm(integrate_SCT_features, integrate_SCT_anchors)
  }
  
  # Call garbage collector to free memory (hope it helps)
  gc(verbose=verbose)
  return(sc)
}

#' Run custom log normalization.
#'
#' @description Normalizes count data after optionally excluding highly expressed genes from size-factor calculation.
#'
#' @param sc Seurat object.
#' @param assay Assay to use; NULL uses the default assay when supported. Default is "RNA".
#' @param exclude_highly_expressed Whether to exclude highly expressed genes from size-factor calculation. Default is FALSE.
#' @param max_fraction Maximum expression fraction used to define highly expressed genes. Default is 0.05.
#' @param exclude_genes Genes to exclude from size-factor calculation. Default is NULL.
#' @param scale_factor Scale factor used for normalization. Default is 10000.
#' @return A Seurat object with normalized expression data.
#'
#' @note AI-assisted documentation.
LogNormalizeCustom = function(sc, assay="RNA", exclude_highly_expressed=FALSE, max_fraction=0.05, exclude_genes=NULL, scale_factor=10000) {
  # Get assay data
  counts = Seurat::GetAssayData(sc, slot="counts", assay=assay)
  
  # Determine highly expressed genes
  if (exclude_highly_expressed) { 
    
    # Calculate fractions for genes per cell, as a TRUE/FALSE table
    is_highly_expressed = Matrix::t(Matrix::t(counts) * (1/Matrix::colSums(counts))) > max_fraction
    
    # Which genes are highly expressed in at least one cell, as a TRUE/FALSE vector
    is_highly_expressed = Matrix::rowSums(is_highly_expressed) > 0
    
  } else { 
    is_highly_expressed = FALSE
  }
  
  # Convert excluded genes into TRUE/FALSE vector
  is_excluded_by_default = rownames(counts) %in% exclude_genes
  
  # For each cell return counts sum excluding genes that are highly expressed or should be excluded anyhow
  total_counts_per_cell = Matrix::colSums(counts[!is_highly_expressed & !is_excluded_by_default, ])
  
  # Size factors for scaling the counts
  size_factors = 1 / total_counts_per_cell * scale_factor
  
  # Multiply counts by size factors
  # Use R matrix multiplication for speed: matrix %*% diag(v)
  # To divide, multiply by the inverse
  # Finally log1p
  sc = Seurat::SetAssayData(sc, 
                            slot="data", 
                            assay=assay, 
                            new.data=log1p(Matrix::t(Matrix::t(counts) * size_factors)))
  return(sc)
}
