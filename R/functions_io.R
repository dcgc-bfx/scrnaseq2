# 10x feature types and assay names
Assays_10x = list("Gene Expression" = "RNA",
                  "Multiplexing Capture" = "MPLX",
                  "VDJ T" = "VDJT",
                  "VDJ B" = "VDJB",
                  "Antibody Capture" = "ADT",
                  "Peaks" = "ATAC",
                  "Motifs" = "TFMotifs",
                  "CRISPR Guide Capture" = "CRISPR",
                  "Antigen Capture" = "BEAM",
                  "Custom" = "CUSTOM",
                  "Negative Control Codeword" = "ControlCodeword",
                  "Negative Control Probe" = "ControlProbe",
                  "Unassigned Codeword" = "BlankCodeword",
                  "Blank Codeword" = "BlankCodeword")

Assays_Scale = list("Gene Expression" = "RNA",
                  "Antibody Capture" = "ADT",
                  "Chromatin Accessibility" = "ATAC",
                  "CRISPR Guide Capture" = "CRISPR")

Assays_Parse = list("Gene Expression" = "RNA",
                    "Antibody Capture" = "ADT",
                    "Chromatin Accessibility" = "ATAC",
                    "CRISPR Guide Capture" = "CRISPR")

Assays_Smartseq = list("Gene Expression" = "RNA",
                    "Antibody Capture" = "ADT",
                    "Chromatin Accessibility" = "ATAC")

#' Read h5ad metadata.
#'
#' @description Extracts observation or feature metadata from an AnnData HDF5 file.
#'
#' @param h5ad_file Path to an h5ad file.
#' @param type Either "obs" (barcode metadata) or "var" (feature metadata).
#' @return A data frame with metadata rows indexed by barcode or feature id.
#'
#' @note AI-assisted documentation.
ReadMetadata_h5ad = function(h5ad_file, type) {
  # Checks
  assertthat::is.readable(h5ad_file)
  
  # Open hdf5 file with anndata object
  hdf5_fh = hdf5r::H5File$new(h5ad_file, mode = "r+")
  hd5_data = hdf5_fh[[paste0("/", type)]]
  
  # Create metadata matrix
  index.var = hdf5r::h5attr(hd5_data, "_index")
  index = hd5_data[[index.var]][]
  groups = names(hd5_data)
  matrix = as.data.frame(x = matrix(
    data = NA,
    nrow = length(index),
    ncol = length(groups)
  ))
  colnames(matrix) = groups
  rownames(matrix) = index
  
  # Get columns and values
  if ("__categories" %in% names(x = hd5_data)) {
    hd5_data_cate = hd5_data[["__categories"]]
    for (i in seq_along(groups)) {
      g.i = groups[i]
      value_i = hd5_data[[g.i]][]
      if (g.i %in% names(x = hd5_data_cate)) {
        value_i = factor(x = value_i, labels = hd5_data[[g.i]][])
      }
      matrix[, i] = value_i
    }
  } else {
    for (i in seq_along(groups)) {
      g.i = groups[i]
      if (all(names(hd5_data[[g.i]]) == c("categories", "codes"))) {
        if (length(unique(hd5_data[[g.i]][["codes"]][])) == length(hd5_data[[g.i]][["categories"]][])) {
          value_i = factor(x = hd5_data[[g.i]][["codes"]][], labels = hd5_data[[g.i]][["categories"]][])
        }
        else {
          value_i = hd5_data[[g.i]][["codes"]][]
        }
      }
      else {
        value_i = tryCatch(expr = hd5_data[[g.i]][],
                           error=function(e) return("unknown")
        )
      }
      matrix[, i] = value_i
    }
  }
  
  hdf5_fh$close_all()
  return(as.data.frame(matrix))
}

#' Read delimited metadata.
#'
#' @description Reads metadata from a delimited text file and uses the first column as row names.
#'
#' @param csv_file Path to a delimited text file.
#' @return A metadata data frame.
#'
#' @note AI-assisted documentation.
ReadMetadata_csv = function(csv_file) {
  # Checks
  assertthat::is.readable(csv_file)
  
  # Read table
  meta_data = readr::read_delim(csv_file, col_names=TRUE, comment="#", progress=FALSE, show_col_types=FALSE, col_types=readr::cols())
  meta_data = as.data.frame(meta_data)
  
  # Assert that first column is unique
  assertthat::assert_that(all(not(duplicated(meta_data[, 1, drop=TRUE]))),
                          msg=FormatString("Metadata file {file} contains duplicate values in first column."))
  
  # Create table
  rownames(meta_data) = meta_data[, 1, drop=TRUE]
  return(meta_data)
}

#' Read Excel metadata.
#'
#' @description Reads metadata from an Excel sheet and uses the first column as row names.
#'
#' @param excel_file Path to an Excel file.
#' @param sheet Excel sheet number or name. Default is 1.
#' @return A metadata data frame.
#'
#' @note AI-assisted documentation.
ReadMetadata_excel = function(excel_file, sheet=1) {
  # Checks
  assertthat::is.readable(excel_file)
  
  # Read table
  meta_data = readxl::read_excel(excel_file, sheet=sheet, col_names=TRUE)
  meta_data = as.data.frame(meta_data)
  
  # Assert that first column is unique
  assertthat::assert_that(all(not(duplicated(meta_data[, 1, drop=TRUE]))),
                          msg=FormatString("Metadata file {file} contains duplicate values in first column."))
  
  # Create table
  rownames(meta_data) = meta_data[, 1, drop=TRUE]
  return(meta_data)
}

#' Read RDS metadata.
#'
#' @description Reads metadata from an RDS file while preserving R data types such as factors.
#'
#' @param rds_file Path to an RDS file.
#' @return A metadata data frame.
#'
#' @note AI-assisted documentation.
ReadMetadata_rds = function(rds_file) {
  # Checks
  assertthat::is.readable(rds_file)
  
  # Read table
  meta_data = readRDS(rds_file)
  meta_data = as.data.frame(meta_data)
  
  # Assert that first column is unique
  assertthat::assert_that(all(not(duplicated(meta_data[, 1, drop=TRUE]))),
                          msg=FormatString("Metadata file {file} contains duplicate values in first column."))
  
  # Create table
  rownames(meta_data) = meta_data[, 1, drop=TRUE]
  return(meta_data)
}

#' Read metadata by file type.
#'
#' @description Dispatches metadata loading to the correct reader for text, Excel or RDS files.
#'
#' @param file Input or output file path.
#' @return A metadata data frame.
#'
#' @note AI-assisted documentation.
ReadMetadata = function(file) {
  # Sheet number appended?
  sheet = 1
  if (grepl(":\\d+$", file)) {
    sheet = gsub(pattern=".+:(\\d+)$", replacement="\\1", x=file)
    file = gsub(pattern=":\\d+$", replacement="", x=file)
  }
  
  # Checks
  extension = tools::file_ext(gsub(pattern="\\.gz$", replacement="", x=file))
  valid_extensions = c("csv", "tsv", "txt", "xls", "xlsx", "rds")
  assertthat::assert_that(extension %in% valid_extensions,
                          msg=FormatString("Metadata file type must be: {valid_extensions*} (file can be gzipped)."))
  
  # Read metadata
  if (extension %in% c("csv", "tsv", "txt")) {
    meta_data = ReadMetadata_csv(file)
  } else if(extension %in% c("xls", "xlsx")) {
    meta_data = ReadMetadata_excel(file, sheet=sheet)
  } else if(extension %in% c("rds")) {
    meta_data = ReadMetadata_rds(file)
  }
  
  # Assert that it is not empty
  assertthat::assert_that(assertthat::not_empty(meta_data),
                          msg=FormatString("Metadata file {file} is empty."))

  return(meta_data)
}

#' Read a datasets table.
#'
#' @description Reads and validates the workflow datasets table.
#'
#' @param file Input or output file path.
#' @return A data frame describing datasets and input paths.
#'
#' @note AI-assisted documentation.
ReadDatasetsTable = function(file) {
  # Sheet number appended?
  sheet = 1
  if (grepl(":\\d+$", file)) {
    sheet = gsub(pattern=".+:(\\d+)$", replacement="\\1", x=file)
    file = gsub(pattern=":\\d+$", replacement="", x=file)
  }
  
  # Checks
  extension = tools::file_ext(gsub(pattern="\\.gz$", replacement="", x=file))
  valid_extensions = c("csv", "tsv", "xls", "xlsx", "rds")
  assertthat::assert_that(extension %in% valid_extensions,
                          msg=FormatString("Datasets file type must be: {valid_extensions*} (file can be gzipped)."))
  
  # Read datasets table
  if (extension %in% c("csv", "tsv")) {
    datasets_table = readr::read_delim(file, col_names=TRUE, comment="#", progress=FALSE, show_col_types=FALSE, col_types="text")
  } else if(extension %in% c("xls", "xlsx")) {
    datasets_table = readxl::read_excel(file, sheet=sheet, col_names=TRUE)
  }
  assertthat::assert_that(assertthat::not_empty(datasets_table),
                          msg=FormatString("Datasets file {file} is empty."))
  
  # Check that all columns are present
  
  
  return(datasets_table)
}

#' Read counts from a delimited file.
#'
#' @description Reads count data from a delimited text file with optional transposition and barcode suffix stripping.
#'
#' @param csv_file Path to a delimited text file.
#' @param transpose Whether to transpose the count matrix after reading. Default is FALSE.
#' @param strip_suffix Optional barcode suffix to remove. Default is NULL.
#' @return A sparse count matrix.
#'
#' @note AI-assisted documentation.
ReadCounts_csv = function(csv_file, transpose=FALSE, strip_suffix=NULL) {
  library(magrittr)
  
  # Checks
  assertthat::is.readable(csv_file)
  
  # Read character-separated counts table with gene id in the first column and counts in the other columns 
  counts_data = readr::read_delim(csv_file, col_names=TRUE, comment="#", progress=FALSE, show_col_types=FALSE, col_types=readr::cols())
  row_ids = counts_data[, 1, drop=TRUE]
  col_ids = colnames(counts_data)
  col_ids = col_ids[-1]
  
  # Check that barcodes and features are unique
  assertthat::assert_that(sum(duplicated(col_ids)) == 0,
                          msg=FormatString("Dataset {csv_file} contains at least two barcodes with the same name."))
  
  assertthat::assert_that(sum(duplicated(row_ids)) == 0,
                          msg=FormatString("Dataset {csv_file} contains at least two features with the same name.")) 
  
  # Strip suffix from barcodes if requested
  if (!is.null(strip_suffix)) {
    col_ids = trimws(col_ids, which="right", whitespace=strip_suffix)
  }
  
  assertthat::assert_that(sum(duplicated(col_ids)) == 0,
                          msg=FormatString("Dataset {csv_file} contains at least two barcodes with the same name after removing the suffix {strip_suffix}."))
  
  # Check that all columns are numeric
  is_numeric = sapply(counts_data, is.numeric)
  assertthat::assert_that(all(is_numeric[-1]),
                          msg=FormatString("There are non-numeric columns in dataset {csv_file}! Only the first column may be non-numeric."))
  
  
  # Create sparse matrix
  if (transpose) {
    counts_data = Matrix::Matrix(data=counts_data[, -1, drop=FALSE] %>% as.matrix() %>% t(), 
                                 sparse=TRUE,
                                 dimnames = list(col_ids, row_ids))
  } else {
    counts_data = Matrix::Matrix(data=counts_data[, -1, drop=FALSE] %>% as.matrix(), 
                                 sparse=TRUE,
                                 dimnames = list(row_ids, col_ids))
  }
  
  # Attach path
  attr(counts_data, "path") = csv_file
  
  return(list(All=counts_data))
}
  
#' Read Matrix Market counts.
#'
#' @description Reads Matrix Market count data together with barcode and feature annotation files.
#'
#' @param mtx_directory Directory containing Matrix Market files.
#' @param mtx_file_name Matrix Market file name. Default is "matrix.mtx.gz".
#' @param transpose Whether to transpose the count matrix after reading. Default is FALSE.
#' @param barcodes_file_name Barcode file name. Default is "barcodes.tsv.gz".
#' @param barcodes_column_names Whether the barcode file contains column names. Default is FALSE.
#' @param features_file_name Feature file name. Default is "features.tsv.gz".
#' @param features_column_names Whether the feature file contains column names. Default is FALSE.
#' @param feature_type_column Column containing feature type labels. Default is NULL.
#' @param delim Delimiter used by text files. Default is "\t".
#' @param strip_suffix Optional barcode suffix to remove. Default is NULL.
#' @return A list of sparse count matrices by assay or feature type.
#'
#' @note AI-assisted documentation.
ReadCounts_mtx = function(mtx_directory, mtx_file_name="matrix.mtx.gz", transpose=FALSE, barcodes_file_name="barcodes.tsv.gz", barcodes_column_names=FALSE, features_file_name="features.tsv.gz", features_column_names=FALSE, feature_type_column=NULL, delim="\t", strip_suffix=NULL) {
  # Checks
  for(f in file.path(mtx_directory, c(mtx_file_name, barcodes_file_name, features_file_name))) assertthat::is.readable(f)
  
  # Read market exchange format file
  counts_data = Matrix::readMM(file=file.path(mtx_directory, mtx_file_name))
  if (transpose) {
    counts_data = Matrix::t(counts_data)
  }
  counts_data = as(counts_data, "CsparseMatrix")
  
  # Read barcodes file
  barcodes_data = readr::read_delim(file=file.path(mtx_directory, barcodes_file_name), col_names=barcodes_column_names, delim=delim, progress=FALSE, show_col_types=FALSE)
  barcodes_col_nms = colnames(barcodes_data)
  if (is.logical(barcodes_column_names) && barcodes_column_names==FALSE) {
    barcodes_col_nms = rep("barcode_info", length(barcodes_col_nms)) %>% make.unique(sep="_")

  }
  barcodes_col_nms[1] = "orig_barcode"
  colnames(barcodes_data) = barcodes_col_nms
  barcodes_data = as.data.frame(barcodes_data)
  
  if (!is.null(strip_suffix)) {
    rownames(barcodes_data) = trimws(barcodes_data[, 1, drop=TRUE], which="right", whitespace=strip_suffix)
  } else {
    rownames(barcodes_data) = barcodes_data[, 1, drop=TRUE]
  }
  
  # Read features file
  features_data = readr::read_delim(file=file.path(mtx_directory, features_file_name), col_names=features_column_names, delim=delim, progress=FALSE, show_col_types=FALSE)
  feature_col_nms = colnames(features_data)
  if (is.logical(features_column_names) && features_column_names==FALSE)  {
    feature_col_nms = make.unique(rep("feature_info", length(feature_col_nms)), sep="_")
    
  }
  feature_col_nms[1] = "feature_id"
  colnames(features_data) = feature_col_nms
  features_data = as.data.frame(features_data)
  rownames(features_data) = features_data[, 1, drop=TRUE]
  
  # Split by feature type column
  feature_sets = list("All" = rep(TRUE, nrow(features_data)))
  if (!is.null(feature_type_column)) {
    feature_types = unique(features_data[, feature_type_column, drop=TRUE])
    
    feature_sets = purrr::map(feature_types, function(f) {
      return(features_data[, feature_type_column, drop=TRUE] == f)
    })
    names(feature_sets) = feature_types
  }
  
  # Generate list of matrix (matrices)
  counts_lst = purrr::map(feature_sets, function(f) {
    # Add counts
    cts = counts_data[f, ]
    col_ids = rownames(barcodes_data[, 1, drop=FALSE])
    row_ids = rownames(features_data[f, 1, drop=FALSE])
    dimnames(cts) = list(row_ids, col_ids)
    
    # Add barcode metadata
    bc_meta = barcodes_data[colnames(cts), , drop=FALSE]
    attr(cts, "barcode_metadata") = bc_meta
    
    # Add feature metadata
    fc_meta = features_data[f, , drop=FALSE]
    keep = purrr::map_lgl(colnames(fc_meta), function(n) {
      return(all(!is.na(fc_meta[, n, drop=TRUE]) & nchar(fc_meta[, n, drop=TRUE]) > 0))
    })
    attr(cts, "feature_metadata") = fc_meta[, keep, drop=FALSE]
    
    # Attach path
    attr(cts, "path") = mtx_directory
    
    return(cts)
  })
  names(counts_lst) = names(counts_lst)
  
  return(counts_lst)
}

#' Read counts from h5ad.
#'
#' @description Reads count data and metadata from an AnnData HDF5 file.
#'
#' @param h5ad_file Path to an h5ad file.
#' @param strip_suffix Optional barcode suffix to remove. Default is NULL.
#' @return A list containing count matrices and metadata.
#'
#' @note AI-assisted documentation.
ReadCounts_h5ad = function(h5ad_file, strip_suffix=NULL) {
  library(magrittr)
  
  # Checks
  assertthat::is.readable(h5ad_file)
  
  # Read barcodes and features data separately
  barcodes_data = ReadMetadata_h5ad(h5ad_file=h5ad_file, type='obs')
  barcodes_col_nms = colnames(barcodes_data)
  barcodes_col_nms[1] = "orig_barcode"
  colnames(barcodes_data) = barcodes_col_nms
  if (!is.null(strip_suffix)) {
    rownames(barcodes_data) = trimws(barcodes_data[, 1, drop=TRUE], which="right", whitespace=strip_suffix)
  } else {
    rownames(barcodes_data) = barcodes_data[, 1, drop=TRUE]
  }
  
  
  features_data = ReadMetadata_h5ad(h5ad_file=h5ad_file, type='var')
  features_data = features_data %>% dplyr::select(feature_id=gene_id,
                                  feature_name=gene_name,
                                  feature_type=gene_id,
                                  setdiff(colnames(features_data), c("gene_id", "gene_name")))
  features_data$feature_type = NA
  rownames(features_data) = features_data$feature_id
  
  # Read counts and attach barcodes/features data
  counts_data=BPCells::open_matrix_anndata_hdf5(h5ad_file)
  rownames(counts_data) = rownames(features_data)
  colnames(counts_data) = rownames(barcodes_data)
  attr(counts_data, "barcode_metadata") = barcodes_data
  attr(counts_data, "feature_metadata") = features_data
  
  # Attach path
  attr(counts_data, "path") = h5ad_file
  
  return(list(All=counts_data))
}


#' Read Smart-seq counts.
#'
#' @description Reads Smart-seq count matrices for configured assays.
#'
#' @param path Input or output path.
#' @param assays Assays to read, write or process.
#' @param version Input format version.
#' @param transpose Whether to transpose the count matrix after reading. Default is FALSE.
#' @return A named list of count matrices.
#'
#' @note AI-assisted documentation.
ReadCounts_SmartSeq = function(path, assays, version, transpose=FALSE) {
  # Checks
  assertthat::is.readable(path)
  assertthat::assert_that(version %in% c("2", "3"),
                          msg="Smartseq version must be '2' or '3'.")
  
  
  # Convert to feature type in dataset
  assay_to_feature_type = setNames(names(Assays_Smartseq), Assays_Smartseq)
  valid_assays = names(assay_to_feature_type)
  assertthat::assert_that(assays %in% valid_assays,
                          msg=FormatString("'{assays*} must be: {valid_assays*}."))

  if (dir.exists(path)) {
    # market exchange format
    counts_lst = ReadCounts_mtx(mtx_directory=path,
                   transpose=transpose,
                   mtx_directory="matrix.mtx.gz",
                   barcodes_file_name="barcodes.tsv.gz",
                   barcodes_column_names=FALSE,
                   features_file_name="features.tsv.gz",
                   features_column_names=FALSE,
                   feature_type_column=NULL,
                   delim="\t",
                   strip_suffix=NULL)
    counts_lst = counts_lst[1]
  } else {
    # character-separated file
    counts_lst = ReadCounts_csv(csv_file=path, transpose=transpose)
    barcode_metadata = data.frame(orig_barcode=colnames(counts_lst[[1]]),
                                  row.names=colnames(counts_lst[[1]]))
    feature_metadata = data.frame(feature_id=rownames(counts_lst[[1]]),
                                  row.names=rownames(counts_lst[[1]]))
    attr(counts_lst[[1]], "barcode_metadata") = barcode_metadata
    attr(counts_lst[[1]], "feature_metadata") = feature_metadata
  }
  
  # Assay
  names(counts_lst) = assays[1]
  
  # Add attributes technology and assay
  attr(counts_lst[[1]], "technology") = paste0("Smartseq", version)
  attr(counts_lst[[1]], "assay") = assays[1]
  
  return(counts_lst)
}

#' Read 10x Matrix Market counts.
#'
#' @description Reads 10x Genomics Matrix Market output and maps feature types to assay names.
#'
#' @param mtx_directory Directory containing Matrix Market files.
#' @param strip_suffix Optional barcode suffix to remove. Default is NULL.
#' @return A named list of sparse count matrices.
#'
#' @note AI-assisted documentation.
ReadCounts_10x_mtx = function(mtx_directory, strip_suffix=NULL) {
  # Determine the name of the matrix file
  mtx_file_name = dplyr::case_when(file.exists(file.path(mtx_directory, "matrix.mtx")) ~ "matrix.mtx",
                                   .default="matrix.mtx.gz")
  
  # Determine the name of the barcodes file
  barcodes_file_name = dplyr::case_when(
    file.exists(file.path(mtx_directory, "barcodes.tsv")) ~ "barcodes.tsv",
    .default="barcodes.tsv.gz"
  )
  
  # Determine the name of the features file
  features_file_name = dplyr::case_when(
    file.exists(file.path(mtx_directory, "features.tsv")) ~ "features.tsv",
    file.exists(file.path(mtx_directory, "genes.tsv")) ~ "genes.tsv",
    file.exists(file.path(mtx_directory, "peaks.bed")) ~ "peaks.bed",
    file.exists(file.path(mtx_directory, "motifs.tsv")) ~ "motifs.tsv",
    .default="features.tsv.gz"
  )
  
  # Determine the column name of the features file
  if (features_file_name == "peaks.bed") {
    # 10x atac
    features_column_names = c("chr", "start", "end")
  } else if (features_file_name == "motifs.tsv") {
    # 10x atac
    features_column_names = c("tf_full_name", "tf_name")
  } else {
    feature_metadata = readr::read_delim(file.path(mtx_directory, features_file_name), delim="\t", col_names=FALSE, n_max=3, progress=FALSE, show_col_types=FALSE)
    
    if (ncol(feature_metadata) == 6) {
      # 10x multiome
      features_column_names = c("feature_id",
                                "feature_name",
                                "feature_type",
                                "chr",
                                "start",
                                "end")
    } else {
      # 10x other
      features_column_names = c("feature_id", "feature_name", "feature_type")
    }
  }
  
  # Use more generic function to data in market exchange format
  counts_lst = ReadCounts_mtx(
    mtx_directory=mtx_directory,
    mtx_file_name=mtx_file_name,
    barcodes_file_name=barcodes_file_name,
    barcodes_column_names=FALSE,
    features_file_name=features_file_name,
    features_column_names=features_column_names,
    feature_type_column=3,
    delim="\t",
    strip_suffix=strip_suffix
  )
  
  return(counts_lst)
}

#' Read 10x HDF5 counts.
#'
#' @description Reads 10x Genomics HDF5 feature-barcode matrices and maps feature types to assay names.
#'
#' @param h5_file Path to a 10x HDF5 file.
#' @param strip_suffix Optional barcode suffix to remove. Default is NULL.
#' @return A named list of sparse count matrices.
#'
#' @note AI-assisted documentation.
ReadCounts_10x_h5 = function(h5_file, strip_suffix=NULL) {
  # Checks
  assertthat::is.readable(h5_file)
  
  # Read barcodes and features data separately
  hdf5_fh = hdf5r::H5File$new(h5_file, mode = "r+")
  
  # No barcodes data, just a vector of the barcodes
  h5_group = names(hdf5_fh)[1]
  h5_group = hdf5_fh[[h5_group]]
  barcodes = h5_group[["barcodes"]][]
  if (!is.null(strip_suffix)) {
    barcodes_data = data.frame(row.names=trimws(barcodes, which="right", whitespace=strip_suffix), orig_barcode=barcodes)
  } else {
    barcodes_data = data.frame(row.names=barcodes, orig_barcode=barcodes)
  }
  
  # Read feature data
  if ("features" %in% names(h5_group)) {
    hdf5_features = h5_group[["features"]]
    feature_id=hdf5_features[["id"]][]
    feature_name=hdf5_features[["name"]][]
    feature_type=hdf5_features[["feature_type"]][]
  } else if ("genes" %in% names(h5_group)) {
    hdf5_features = h5_group[["genes"]]
    feature_id=h5_group[["genes"]][]
    feature_name=h5_group[["gene_names"]][]
    feature_type="Gene Expression"
  }
  
  features_data = data.frame(
    feature_id, feature_name, feature_type
  )
  
  if ("_all_tag_keys" %in% names(hdf5_features)) {
    non_standard_features = hdf5_features[["_all_tag_keys"]][]
  } else {
    non_standard_features = c()
  }

  if (length(non_standard_features) > 0) {
    non_standard_features_data = purrr::map(non_standard_features, function(f) {
      return(hdf5_features[[f]][])
    })
    names(non_standard_features_data) = non_standard_features
    
    if ("interval" %in% names(non_standard_features_data)) {
      interval_data = list(
        chr = gsub(
          "^([^:]+):(\\d+)-(\\d+)$",
          "\\1",
          non_standard_features_data[["interval"]]
        ),
        start = gsub(
          "^([^:]+):(\\d+)-(\\d+)$",
          "\\2",
          non_standard_features_data[["interval"]]
        ),
        end = gsub(
          "^([^:]+):(\\d+)-(\\d+)$",
          "\\3",
          non_standard_features_data[["interval"]]
        )
      )
      
      idx = which(names(non_standard_features_data) == "interval")
      if (idx == 1) {
        pre_idx = c()
      } else {
        pre_idx = 1:(idx - 1)
      }
      if (idx == length(non_standard_features_data)) {
        post_idx = c()
      } else {
        post_idx = (idx + 1):length(non_standard_features_data)
      }
      non_standard_features_data = c(non_standard_features_data[pre_idx],
                                     interval_data,
                                     non_standard_features_data[post_idx])
    }
    features_data = cbind(features_data, non_standard_features_data)
  }
  rownames(features_data) = features_data$feature_id
  hdf5_fh$close_all()
  
  feature_types = unique(features_data$feature_type)
  counts_lst = purrr::map(feature_types, function(f) {
    # Subset counts
    if (length(feature_types) > 1) {
      cts = BPCells::open_matrix_10x_hdf5(h5_file, feature_type=f)
    } else {
      cts = BPCells::open_matrix_10x_hdf5(h5_file)
    }
    
    # Strip barcode suffix
    if (!is.null(strip_suffix)) {
      colnames(cts) = trimws(colnames(cts), which="right", whitespace=strip_suffix)
    }
    
    # Add barcode metadata
    bc_meta = barcodes_data[colnames(cts), , drop=FALSE]
    attr(cts, "barcode_metadata") = bc_meta
    
    # Add feature metadata
    fc_meta = features_data[features_data$feature_type == f, , drop=FALSE]
    keep = purrr::map_lgl(colnames(fc_meta), function(n) {
      return(all(!is.na(fc_meta[, n, drop=TRUE]) & nchar(fc_meta[, n, drop=TRUE]) > 0))
    })
    attr(cts, "feature_metadata") = fc_meta[, keep, drop=FALSE]
    
    # Attach path
    attr(cts, "path") = h5_file
    
    return(cts)
  })
  names(counts_lst) = feature_types
  
  return(counts_lst)
}

#' Read 10x counts.
#'
#' @description Reads 10x counts from either HDF5 or Matrix Market output.
#'
#' @param path Input or output path.
#' @param assays Assays to read, write or process. Default is NULL.
#' @param strip_suffix Optional barcode suffix to remove. Default is NULL.
#' @return A named list of sparse count matrices.
#'
#' @note AI-assisted documentation.
ReadCounts_10x = function(path, assays=NULL, strip_suffix=NULL) {
  # Checks
  assertthat::is.readable(path)
  
  # Converts assay to feature type in dataset
  assay_to_feature_type = setNames(names(Assays_10x), Assays_10x)
  feature_type_to_assay = unlist(Assays_10x)
  valid_assays = names(assay_to_feature_type)
  
  # If assays are specified, check that they are valid
  if (!is.null(assays)) {
    assertthat::assert_that(all(assays %in% valid_assays),
                            msg=FormatString("'{assays} must be: {valid_assays*}."))
  }

  # Read counts
  if (dir.exists(path)) {
    # 10x market exchange format
    counts_lst = ReadCounts_10x_mtx(mtx_directory=path, strip_suffix=strip_suffix)
  } else {
    # 10x h5 file
    counts_lst = ReadCounts_10x_h5(h5_file=path, strip_suffix=strip_suffix)
  }
  
  # 10x Xenium hack: the assay BlankCodeword can be feature type "Unassigned Codeword" (old) and "Blank Codeword" (new)
  if ("BlankCodeword" %in% assays) {
    if ("Unassigned Codeword" %in% names(counts_lst)) {
      d = assay_to_feature_type == "Blank Codeword"
    } else if ("Blank Codeword" %in% names(counts_lst)) {
      d = assay_to_feature_type == "Unassigned Codeword"
    }
    assay_to_feature_type = assay_to_feature_type[!d]
  }
  
  # Subset feature types (which correspond to assays)
  if (!is.null(assays)) {
    feature_types = assay_to_feature_type[assays]
    f = feature_types %in% names(counts_lst)
    assertthat::assert_that(all(f),
                            msg=FormatString("Dataset {path} does not contain the following types of data: {assays[!f]*} (named {feature_types[!f]*} in the dataset)."))
    counts_lst = counts_lst[feature_types]
  }
  
  # Change names from feature type to assay
  feature_types = names(counts_lst)
  f = feature_types %in% names(feature_type_to_assay)
  assertthat::assert_that(all(f),
                          msg=FormatString("Dataset {path} contains a type of data that was not recognized as an assay: {feature_types[!f]*}. Check list Assays_10x in functions_io.R."))
  names(counts_lst) = feature_type_to_assay[names(counts_lst)]
  
  # Add attributes technology and assay
  for(n in names(counts_lst)) {
    attr(counts_lst[[n]], "technology") = "10x"
    attr(counts_lst[[n]], "assay") = n
  }
  
  return(counts_lst)
}

#' Read 10x Visium counts.
#'
#' @description Reads 10x Visium count data and returns assay-specific count matrices.
#'
#' @param path Input path.
#' @param assays Assays to read, write or process. Default is NULL.
#' @param strip_suffix Optional barcode suffix to remove. Default is NULL.
#' @return A named list of sparse count matrices.
#'
#' @note AI-assisted documentation.
ReadCounts_10xVisium = function(path, assays=NULL, strip_suffix=NULL) {
  # Checks
  assertthat::is.readable(path)
  
  # Read counts
  counts_lst = ReadCounts_10x(path, assays=assays, strip_suffix=strip_suffix)
  
  # Update technology
  for (i in seq_along(counts_lst)) {
    attr(counts_lst[[i]], "technology") = "10x_visium"
  }
  
  return(counts_lst)
}

#' Read 10x Visium HD counts.
#'
#' @description Reads binned Visium HD count data.
#'
#' @param path Input path to binned or segmented data.
#' @param assays Assays to read, write or process. Default is NULL.
#' @param strip_suffix Optional barcode suffix to remove. Default is NULL.
#' @return A named list of sparse count matrices.
#'
#' @note AI-assisted documentation.
ReadCounts_10xVisiumHD = function(path, assays=NULL, strip_suffix=NULL) {
  # Checks
  assertthat::is.readable(path)
  
  # Read counts
  counts_lst = ReadCounts_10xVisium(path, assays=assays, strip_suffix=strip_suffix)
  
  # Update technology
  for (i in seq_along(counts_lst)) {
    attr(counts_lst[[i]], "technology") = "10x_visiumhd"
  }
  
  return(counts_lst)
}

#' Read 10x Xenium counts.
#'
#' @description Reads Xenium count data and returns assay-specific count matrices.
#'
#' @param path Input or output path.
#' @param assays Assays to read, write or process. Default is NULL.
#' @param strip_suffix Optional barcode suffix to remove. Default is NULL.
#' @return A named list of sparse count matrices.
#'
#' @note AI-assisted documentation.
ReadCounts_10xXenium = function(path, assays=NULL, strip_suffix=NULL) {
  # Checks
  assertthat::is.readable(path)

  # Read counts
  counts_lst = ReadCounts_10x(path, assays=assays, strip_suffix=strip_suffix)
  
  # Update technology
  for (i in seq_along(counts_lst)) {
    attr(counts_lst[[i]], "technology") = "10x_xenium"
  }
  
  return(counts_lst)
}

#' Read Parse Biosciences Matrix Market counts.
#'
#' @description Reads Parse Biosciences Matrix Market output and maps feature types to assay names.
#'
#' @param mtx_directory Directory containing Matrix Market files.
#' @param strip_suffix Optional barcode suffix to remove. Default is NULL.
#' @return A named list of sparse count matrices.
#'
#' @note AI-assisted documentation.
ReadCounts_ParseBio_mtx = function(mtx_directory, strip_suffix=NULL) {
  # Determine the name of the matrix file
  mtx_file_name = "count_matrix.mtx"
  if (!file.exists(file.path(mtx_directory, mtx_file_name))) {
    mtx_file_name = "count_matrix.mtx.gz"
  }
  
  # Determine the name of the barcodes file
  barcodes_file_name = "cell_metadata.csv"
  if (!file.exists(file.path(mtx_directory, barcodes_file_name))) {
    barcodes_file_name = "cell_metadata.csv.gz"
  }

  # Determine the name of the features file
  features_file_name = "all_genes.csv"
  if (!file.exists(file.path(mtx_directory, features_file_name))) {
    features_file_name = "all_genes.csv.gz"
  }
  
  # Use more generic function to data in market exchange format
  counts_lst = ReadCounts_mtx(
    mtx_directory=mtx_directory,
    transpose=TRUE,
    mtx_file_name=mtx_file_name,
    barcodes_file_name=barcodes_file_name,
    barcodes_column_names=TRUE,
    features_file_name=features_file_name,
    features_column_names=TRUE,
    feature_type_column=NULL,
    delim = ",",
    strip_suffix=strip_suffix
  )
  
  return(counts_lst)
}

#' Read Parse Biosciences h5ad counts.
#'
#' @description Reads Parse Biosciences counts from an AnnData HDF5 file.
#'
#' @param h5ad_file Path to an h5ad file.
#' @param strip_suffix Optional barcode suffix to remove. Default is NULL.
#' @return A named list of sparse count matrices.
#'
#' @note AI-assisted documentation.
ReadCounts_ParseBio_h5ad = function(h5ad_file, strip_suffix=NULL) {
  return(ReadCounts_h5ad(h5ad_file, strip_suffix=strip_suffix))
}

#' Read Parse Biosciences counts.
#'
#' @description Reads Parse Biosciences counts from Matrix Market or h5ad input.
#'
#' @param path Input or output path.
#' @param assays Assays to read, write or process.
#' @param strip_suffix Optional barcode suffix to remove. Default is NULL.
#' @return A named list of sparse count matrices.
#'
#' @note AI-assisted documentation.
ReadCounts_ParseBio = function(path, assays, strip_suffix=NULL) {
  # Checks
  assertthat::is.readable(path)
  
  # If assays are specified, check that they are valid
  assay_to_feature_type = setNames(names(Assays_Parse), Assays_Parse)
  valid_assays = names(assay_to_feature_type)
  assertthat::assert_that(all(assays %in% valid_assays),
                          msg=FormatString("'{assay} must be: {valid_assays*}."))
  
  # Read counts
  if (dir.exists(path)) {
    # Parse Bio market exchange format
    counts_lst = ReadCounts_ParseBio_mtx(mtx_directory=path, strip_suffix=strip_suffix)
  } else {
    # Parse Bio anndata h5 file
    counts_lst = ReadCounts_ParseBio_h5ad(h5ad_file=path, strip_suffix=strip_suffix)
  }
  
  # No multi-assay datasets but keep for now
  #
  # Subset feature types (which correspond to assays)
  #if (!is.null(assays)) {
  #  feature_types = assay_to_feature_type[assays]
  #  f = feature_types %in% names(counts_lst)
  #  assertthat::assert_that(all(f),
  #                          msg=FormatString("Dataset {path} does not contain the following types of data: {assays[!f]*} (named {feature_types[!f]*} in the dataset)."))
  #  counts_lst = counts_lst[feature_types]
  #}
  
  # Change names from feature type to assay
  #feature_types = names(counts_lst)
  #f = feature_types %in% names(feature_type_to_assay)
  #assertthat::assert_that(all(f),
  #                        msg=FormatString("Dataset {path} contains a type of data that was not recognized as an assay: {feature_types[!f]*}. Check list Assays_Parse in functions_io.R."))
  #names(counts_lst) = feature_type_to_assay[names(counts_lst)]
  counts_lst = counts_lst[1]
  names(counts_lst) = assays[1]
  
  # Add attributes technology and assay
  for(n in names(counts_lst)) {
    attr(counts_lst[[n]], "technology") = "Parse Biosciences"
    attr(counts_lst[[n]], "assay") = n
  }
  
  return(counts_lst)
}

#' Read Scale Bio Matrix Market counts.
#'
#' @description Reads Scale Bio Matrix Market output and maps feature types to assay names.
#'
#' @param mtx_directory Directory containing Matrix Market files.
#' @param strip_suffix Optional barcode suffix to remove. Default is NULL.
#' @return A named list of sparse count matrices.
#'
#' @note AI-assisted documentation.
ReadCounts_ScaleBio_mtx = function(mtx_directory, strip_suffix=NULL) {
  # Determine the name of the matrix file
  mtx_file_name = "matrix.mtx"
  
  # Determine the name of the barcodes file
  barcodes_file_name = "barcodes.tsv"
  
  # Determine the name of the features file
  features_file_name = "features.tsv"
  
  # Use more generic function to data in market exchange format
  counts_lst = ReadCounts_mtx(
    mtx_directory=mtx_directory,
    transpose=FALSE,
    mtx_file_name=mtx_file_name,
    barcodes_file_name=barcodes_file_name,
    barcodes_column_names=FALSE,
    features_file_name=features_file_name,
    features_column_names=c("feature_id", "feature_name", "feature_type"),
    feature_type_column=3,
    delim = "\t",
    strip_suffix=strip_suffix
  )
  
  return(counts_lst)
}

#' Read Scale Bio counts.
#'
#' @description Reads Scale Bio count data from supported input paths.
#'
#' @param path Input or output path.
#' @param assays Assays to read, write or process.
#' @param strip_suffix Optional barcode suffix to remove. Default is NULL.
#' @return A named list of sparse count matrices.
#'
#' @note AI-assisted documentation.
ReadCounts_ScaleBio = function(path, assays, strip_suffix=NULL) {
  # Checks
  assertthat::is.readable(path)
  
  # Converts assay to feature type in dataset
  assay_to_feature_type = setNames(names(Assays_Scale), Assays_Scale)
  feature_type_to_assay = unlist(Assays_Scale)
  valid_assays = names(assay_to_feature_type)
  
  # If assays are specified, check that they are valid
  if (!is.null(assays)) {
    assertthat::assert_that(all(assays %in% valid_assays),
                            msg=FormatString("'{assays} must be: {valid_assays*}."))
  }

  # Read counts
  counts_lst = ReadCounts_ScaleBio_mtx(mtx_directory=path, strip_suffix=strip_suffix)
  
  # Subset feature types (which correspond to assays)
  if (!is.null(assays)) {
    feature_types = assay_to_feature_type[assays]
    f = feature_types %in% names(counts_lst)
    assertthat::assert_that(all(f),
                            msg=FormatString("Dataset {path} does not contain the following types of data: {assays[!f]*} (named {feature_types[!f]*} in the dataset)."))
    counts_lst = counts_lst[feature_types]
  }
  
  # Change names from feature type to assay
  feature_types = names(counts_lst)
  f = feature_types %in% names(feature_type_to_assay)
  assertthat::assert_that(all(f),
                          msg=FormatString("Dataset {path} contains a type of data that was not recognized as an assay: {feature_types[!f]*}. Check list Assays_Scale in functions_io.R."))
  names(counts_lst) = feature_type_to_assay[names(counts_lst)]
  
  # Add attributes technology and assay
  for(n in names(counts_lst)) {
    attr(counts_lst[[n]], "technology") = "ScaleBio"
    attr(counts_lst[[n]], "assay") = n
  }
  
  return(counts_lst)
}

#' Read count data by technology.
#'
#' @description Dispatches count loading for Smart-seq, 10x, Parse Biosciences and Scale Bio inputs.
#'
#' @param path Input or output path.
#' @param technology Sequencing or spatial technology name.
#' @param assays Assays to read, write or process.
#' @param barcode_metadata Optional barcode metadata table. Default is NULL.
#' @param feature_metadata Optional feature metadata table. Default is NULL.
#' @param barcode_suffix Optional suffix appended to barcodes. Default is NULL.
#' @return A list containing count matrices and associated metadata.
#'
#' @note AI-assisted documentation.
ReadCounts = function(path, technology, assays, barcode_metadata=NULL, feature_metadata=NULL, barcode_suffix=NULL) {
  library(magrittr)

  # Checks
  valid_technologies = c("smartseq2", "smartseq3", "10x", "10x_visium", "10x_visiumhd", "10x_xenium", "parse", "scale")
  assertthat::assert_that(technology %in% valid_technologies,
                          msg=FormatString("Technology is {technology} but must be one of: {valid_technologies*}."))
  
  # Read counts
  strip_suffix = NULL
  if (technology == "smartseq2") {
    counts_lst = ReadCounts_SmartSeq(path=path, assays=assays[1], version="2")
  } else if (technology == "smartseq3") {
    counts_lst = ReadCounts_SmartSeq(path=path, assays=assays[1], version="3")
  } else if(technology == "10x") {
    if(!is.null(barcode_suffix)) strip_suffix = "-1"
    counts_lst = ReadCounts_10x(path=path, assays=assays, strip_suffix=strip_suffix)
  } else if(technology == "10x_visium") {
    if(!is.null(barcode_suffix)) strip_suffix = "-1"
    counts_lst = ReadCounts_10xVisium(path=path, assays=assays, strip_suffix=strip_suffix)
  } else if(technology == "10x_visiumhd") {
    if(!is.null(barcode_suffix)) strip_suffix = "-1"
    counts_lst = ReadCounts_10xVisiumHD(path=path, assays=assays, strip_suffix=strip_suffix)
  } else if(technology == "10x_xenium") {
    if(!is.null(barcode_suffix)) strip_suffix = "-1"
    counts_lst = ReadCounts_10xXenium(path=path, assays=assays, strip_suffix=strip_suffix)
  } else if(technology == "parse") {
    strip_suffix = NULL
    counts_lst = ReadCounts_ParseBio(path=path, assays=assays, strip_suffix=strip_suffix)
  } else if(technology == "scale") {
    if(!is.null(barcode_suffix)) strip_suffix = "-1"
    counts_lst = ReadCounts_ScaleBio(path=path, assays=assays, strip_suffix=strip_suffix)
  }
  
  assertthat::assert_that(assertthat::not_empty(counts_lst),
                          msg=FormatString("Count not read counts for dataset {path}, assay {assay}."))
  
  # Add barcode metadata to counts objects
  if (!is.null(barcode_metadata)) {
    # Merge list of barcode metadata files
    if (inherits(barcode_metadata, "list")) {
      # Collect all barcodes: Get first column of each table
      barcodes = purrr::map(barcode_metadata, 1) %>% unlist() %>% unique()
      # Now merge all tables
      merged_barcode_metadata = data.frame(orig_barcode=barcodes)
      for(i in seq_along(barcode_metadata)) {
        x_id = colnames(merged_barcode_metadata)[1]
        y_id = colnames(barcode_metadata[[i]])[1]
        merged_barcode_metadata = dplyr::left_join(x=merged_barcode_metadata,
                                                   y=barcode_metadata[[i]],
                                                   by=setNames(y_id, x_id),
                                                   suffix=paste0(".", c(i-1, i)))
      }
      barcode_metadata = merged_barcode_metadata
    }
    
    for(i in seq_along(counts_lst)) {
      # Do we have already other barcode metadata
      if ("barcode_metadata" %in% names(attributes(counts_lst[[i]]))) {
        metadata = attr(counts_lst[[i]], "barcode_metadata")
      } else {
        metadata = data.frame(orig_barcode=colnames(counts_lst[[i]]))
        rownames(metadata) = metadata$orig_barcode
      }
      
      x_id = colnames(metadata)[1]
      x_rownames = rownames(metadata)
      y_id = colnames(barcode_metadata)[1]
      metadata = dplyr::left_join(x=metadata,
                                   y=barcode_metadata,
                                   by=setNames(y_id, x_id))
      rownames(metadata) = x_rownames
      attr(counts_lst[[i]], "barcode_metadata") = metadata
    }
  }

  # Add feature metadata to counts objects
  if (!is.null(feature_metadata)) {
    # Merge list of feature metadata files
    if (inherits(feature_metadata, "list")) {
      # Collect all barcodes: Get first column of each table
      features = purrr::map(feature_metadata, 1) %>% unlist() %>% unique()
      # Now merge all tables
      merged_feature_metadata = data.frame(feature_id=features)
      for(i in seq_along(feature_metadata)) {
        x_id = colnames(merged_feature_metadata)[1]
        y_id = colnames(feature_metadata[[i]])[1]
        merged_barcode_metadata = dplyr::left_join(x=merged_feature_metadata,
                                                   y=feature_metadata[[i]],
                                                   by=setNames(y_id, x_id),
                                                   suffix=paste0(".", c(i-1, i)))
      }
      feature_metadata = merged_feature_metadata
    }
    
    for(i in seq_along(counts_lst)) {
      # Do we have already other feature metadata
      if ("feature_metadata" %in% names(attributes(counts_lst[[i]]))) {
        metadata = attr(counts_lst[[i]], "feature_metadata")
      } else {
        metadata = data.frame(feature_id=rownames(counts_lst[[i]]))
        rownames(metadata) = metadata$feature_id
      }
      
      x_id = colnames(metadata)[1]
      x_rownames = rownames(metadata)
      y_id = colnames(feature_metadata)[1]
      metadata = dplyr::left_join(x=metadata,
                                  y=feature_metadata,
                                  by=setNames(y_id, x_id))
      rownames(metadata) = x_rownames
      attr(counts_lst[[i]], "feature_metadata") = metadata
    }
  }
  
  # Make feature names Seurat-compatible (replace '_' with '-') and unique
  for(i in seq_along(counts_lst)) {
    # Get attributes
    barcode_metadata = attr(counts_lst[[i]], "barcode_metadata")
    feature_metadata = attr(counts_lst[[i]], "feature_metadata")
    assay = attr(counts_lst[[i]], "assay")
    technology = attr(counts_lst[[i]], "technology")
    
    
    feature_names = rownames(counts_lst[[i]])
    if (any(grepl(pattern="_", x=feature_names, fixed=TRUE))) {
      warning(FormatString("Feature names contain '_' for dataset {path}, assay {assay}. All occurences will be replaced with '-'."))
      feature_names = gsub(pattern="_", replacement="-", x=feature_names, fixed=TRUE)
    }
    if (any(duplicated(feature_names))) {
      warning(FormatString("Features contains duplicate values for dataset {path}, assay {assay}. Feature names will be made unique."))
      feature_names = make.unique(feature_names)
    }
    
    rownames(counts_lst[[i]]) = feature_names
    rownames(feature_metadata) = feature_names
    
    # Restore attributes (when modifying the object they get erased)
    attr(counts_lst[[i]], "barcode_metadata") = barcode_metadata
    attr(counts_lst[[i]], "feature_metadata") = feature_metadata
    attr(counts_lst[[i]], "assay") = assay
    attr(counts_lst[[i]], "technology") = technology
  }

  # Add barcode suffix
  if (!is.null(barcode_suffix)) {
    for(i in seq_along(counts_lst)) {
      # Get attributes
      barcode_metadata = attr(counts_lst[[i]], "barcode_metadata")
      feature_metadata = attr(counts_lst[[i]], "feature_metadata")
      assay = attr(counts_lst[[i]], "assay")
      technology = attr(counts_lst[[i]], "technology")
      
      # Counts
      colnames(counts_lst[[i]]) = paste0(colnames(counts_lst[[i]]), barcode_suffix)
      
      # Metadata
      rownames(barcode_metadata) = paste0(rownames(barcode_metadata), barcode_suffix)
      
      # Restore attributes (when modifying the object they get erased)
      attr(counts_lst[[i]], "barcode_metadata") = barcode_metadata
      attr(counts_lst[[i]], "feature_metadata") = feature_metadata
      attr(counts_lst[[i]], "assay") = assay
      attr(counts_lst[[i]], "technology") = technology
    }
  }
  
  return(counts_lst)
}

#' Write counts to a matrix directory.
#'
#' @description Writes a count matrix to a directory containing Matrix Market, barcode and feature files.
#'
#' @param counts Count matrix to write.
#' @param path Input or output path.
#' @param overwrite Whether to overwrite existing output. Default is FALSE.
#' @return An IterableMatrix pointing to the written (or opened) BPCells matrix directory.
#'
#' @note AI-assisted documentation.
WriteCounts_MatrixDir = function(counts, path, overwrite=FALSE) {
  library(BPCells)
  
  # If path exists and overwrite is FALSE, just open the matrix directory
  if (dir.exists(path) & overwrite==FALSE) {
    counts = BPCells::open_matrix_dir(path)
    return(counts)
  }
  
  # Check that the counts object has the correct format
  if (is(counts, "IterableMatrix")) {
    # Produced by BPCells::open_matrix_10x_hdf5 or BPCells::open_matrix_anndata_hdf5
    # Nothing to do
  } else if (is.matrix(counts)) {
    # Standard matrix - convert to sparse matrix
    counts = as(counts, "CsparseMatrix")
  } else if(is(counts, "sparseMatrix")) {
    # Sparse matrix - convert to CsparseMatrix
    if (!is(counts, "CsparseMatrix")) {
      counts = as(counts, "CsparseMatrix")
    }
  }else {
    # No matrix - try to convert to sparse matrix
    counts = as(as.matrix(counts), "CsparseMatrix")
  }
  
  # Sparse matrices in CsparseMatrix format must be converted to BPCells internal format for better efficiency
  if (is(counts, "CsparseMatrix")) {
    counts = as(counts, "IterableMatrix")
  }
  
  # Test if we have non-negative integers, then convert matrix from double to integer to save disk space (default is double)
  vals = as(counts[1:min(1000, nrow(counts)), 1:min(1000, ncol(counts))], "CsparseMatrix")
  if (all(vals >= 0) & all(vals == round(vals))) {
    counts = BPCells::convert_matrix_type(counts, type="uint32_t")
  }
  
  # Write to directory
  counts = BPCells::write_matrix_dir(mat=counts, dir=path, overwrite=overwrite)
  
  # Return IterableMatrix pointing to this directory
  return(counts)
}

#' Write counts in Matrix Market format.
#'
#' @description Writes a count matrix and optional barcode or feature metadata as Matrix Market files.
#'
#' @param counts Count matrix to write.
#' @param path Input or output path.
#' @param overwrite Whether to overwrite existing output. Default is FALSE.
#' @param barcode_data Optional barcode metadata written with counts. Default is NULL.
#' @param feature_data Optional feature metadata written with counts. Default is NULL.
#' @return Invisibly writes files to disk; no explicit return value.
#'
#' @note AI-assisted documentation.
WriteCounts_MatrixMarket = function(counts, path, overwrite=FALSE, barcode_data=NULL, feature_data=NULL) {
  if (!dir.exists(path) | overwrite==TRUE) {
    if (!is(counts, "CsparseMatrix")) {
      counts = as(counts, "CsparseMatrix")
    }
    
    # Create directory
    d = file.path(path)
    dir.create(d, showWarnings=FALSE)
    
    # Write matrix.mtx.gz
    mh = file.path(d, "matrix.mtx")
    Matrix::writeMM(counts, file=mh)
    R.utils::gzip(mh, overwrite=TRUE)
    
    # Write barcodes and barcode metadata
    if (is.null(barcode_data)) {
      barcode_data = data.frame(barcode=colnames(counts))
    } else {
      assertthat::assert_that(ncol(counts) == nrow(barcode_data),
                              msg=FormatString("The number of rows in barcode_data differs from the number of columns in the counts matrix."))
    }
    
    bh = gzfile(file.path(d, "barcodes.tsv.gz"), open="wt")
    if (ncol(barcode_data) > 1) {
      comment_line = paste(colnames(barcode_data), collapse = " ")
      comment_line = paste("#", comment_line)
      writeLines(comment_line, con=bh)
    }
    write.table(barcode_data, file=bh, sep="\t", col.names=FALSE, row.names=FALSE, quote=FALSE)
    close(bh)
    
    if (is.null(feature_data)) {
      feature_data = data.frame(id=rownames(counts), name=rownames(counts))
    } else{
      assertthat::assert_that(nrow(counts) == nrow(feature_data),
                              msg=FormatString("The number of rows in feature_data differs from the number of rows in the counts matrix."))
    }
    
    fh = gzfile(file.path(d, "features.tsv.gz"), open="wt")
    if (ncol(feature_data) > 1) {
      comment_line = paste(colnames(feature_data), collapse = " ")
      comment_line = paste("#", comment_line)
      writeLines(comment_line, con=fh)
    }
    write.table(feature_data, file=fh, sep="\t", col.names=FALSE, row.names=FALSE, quote=FALSE)
    close(fh)
  }
}

#' Read 10x Visium image data.
#'
#' @description Reads Visium spatial image data and optionally filters, orders and renames barcodes.
#'
#' @param image_dir Directory containing spatial image or coordinate data.
#' @param barcodes Optional barcode vector used to filter, order or rename cells. Default is NULL.
#' @param segmentation_type For segmented output, load 'nuclei' or 'cell' segmentations, or just 'centroids' cell centers. Default is 'centroids'.
#' @return A Seurat Visium image object.
#'
#' @note AI-assisted documentation.
ReadImage_10xVisium = function(image_dir, barcodes=NULL, segmentation_type="centroids") {
  image_dir = file.path(image_dir, "spatial")
  
  # Checks
  assertthat::is.readable(image_dir)
  # Check image
  f = "tissue_lowres_image.png"
  assertthat::assert_that(file.exists(file.path(image_dir, f)),
                          msg=FormatString("10x Visium image directory {image_dir} misses the file {f}."))
  # Check scale factors file
  f = "scalefactors_json.json"
  assertthat::assert_that(file.exists(file.path(image_dir, f)),
                          msg=FormatString("10x Visium image directory {image_dir} misses the file {f}."))
  
  # Checks
  valid_segmentation_types = c("centroids", "cell", "nuclei")
  assertthat::assert_that(segmentation_type %in% valid_segmentation_types,
                          msg=FormatString("Segmentation type is {segmentation_type} but must be one of: {valid_segmentation_types*}."))
  
  # Image type: lowres
  image_type = "lowres"
  
  # Decide whether this is a bin/spot-based or a segmented dataset
  tissue_positions_file = ""
  if (file.exists(file.path(image_dir, "tissue_positions.parquet"))) {
      tissue_positions_file = file.path(image_dir, "tissue_positions.parquet")
  } else if (file.exists(file.path(image_dir, "tissue_positions_list.csv"))) {
      tissue_positions_file = file.path(image_dir, "tissue_positions_list.csv")
  } else if (file.exists(file.path(image_dir, "tissue_positions.csv"))) {
      tissue_positions_file = file.path(image_dir, "tissue_positions.csv")
  }
  
  is_segmented = !file.exists(tissue_positions_file)
  
  # Read image
  if (!is_segmented) {
      # Bin/spot-based dataset
    
      # Read image and spots as VisiumV2 object
      image = Seurat::Read10X_Image(image_dir, 
                                    filter.matrix=TRUE,
                                    image.name=paste0("tissue_", image_type, "_image.png"))
  } else {
      # Segmentation-based dataset
      segm_dir = dirname(image_dir)
    
      # Check files
      for (f in c("cell_segmentations.geojson", "nucleus_segmentations.geojson")) {
        assertthat::assert_that(file.exists(file.path(segm_dir, f)),
                                msg=FormatString("10x Visium segmented outputs directory {segm_dir} misses the file {f}."))
      }
      
      data_dir = dirname(segm_dir)
      for (f in c("barcode_mappings.parquet")) {
        assertthat::assert_that(file.exists(file.path(data_dir, f)),
                                msg=FormatString("10x Visium base directory {data_dir} misses the file {f}."))
      }  
    
      # Make sure Seurat version is at least 5.4.0 and SeuratObject version is at least 5.3.0
      assertthat::assert_that(compareVersion(packageVersion("Seurat") %>% as.character(), "5.4.0") >= 0,
                              msg="To read 10x Visium HD segmentations, the Seurat package must be at least version 5.4.0. Please update.")
      assertthat::assert_that(compareVersion(packageVersion("SeuratObject") %>% as.character(), "5.3.0") >= 0,
                              msg="To read 10x Visium HD segmentations, the SeuratObject package must be at least version 5.3.0. Please update.")
      
      # Read image and cell segmentations as VisiumV2 object 
      image = Seurat::Read10X_Segmentations(
          image.dir=image_dir,
          data.dir=data_dir,
          image.name=paste0("tissue_", image_type, "_image.png"),
          segmentation.type=ifelse(segmentation_type == "cell", "cell", "nucleus"),
          compact=TRUE
      )
      
      # Set default boundary to centroids
      SeuratObject::DefaultBoundary(image) = "centroids"
      
      # If centroids requested, keep only centroids
      if (segmentation_type == "centroids") {
        image[["segmentations"]] = NULL
      }
      
      # Add information about cell_area (2um bins in cell) and nucleus_area (2um bins in nucleus) as barcode_metadata
      # Read barcode mappings to cells from parquet file.
      # Since this is a big file, we do not read it entirely into memory but use arrow database functionalities to aggregate it.
      
      barcode_mappings = arrow::open_dataset(file.path(data_dir, "barcode_mappings.parquet"),
                                       schema=arrow::schema(square_002um=arrow::string(),
                                                            cell_id=arrow::string(),
                                                            in_nucleus=arrow::bool(),
                                                            in_cell=arrow::bool()))

      # Compute cell and nuclei areas from 2x2um bins. Internally, this is done using arrow database operations
      barcode_metadata = barcode_mappings %>% 
        dplyr::filter(!is.na(cell_id)) %>%
        dplyr::group_by(cell_id) %>%
        dplyr::summarise(bins_in_nucleus=sum(in_nucleus),
                         bins_in_cell=sum(in_cell)) %>%
        dplyr::mutate(cell_area = bins_in_cell * 4,
                      nucleus_area = bins_in_nucleus * 4) %>%
        as.data.frame()
      
      # Add as metadata
      rownames(barcode_metadata) = as.character(barcode_metadata$cell_id)
      barcode_metadata$cell_id = NULL
      attr(image, "barcode_metadata") = as.data.frame(barcode_metadata)
  }
  
  # Reorder/rename
  if (!is.null(barcodes)) {
    image_bcs = SeuratObject::Cells(image)
    barcode_metadata = attr(image, "barcode_metadata")
    
    # Make sure all barcode (names) are cell names in the image
    barcode_names = names(barcodes)
    valid = barcode_names %in% SeuratObject::Cells(image)
    assertthat::assert_that(all(valid),
                            msg=FormatString("Some barcodes are not present in the image: {barcode_names[!valid]*}."))
    
    # Keep only barcodes that are requested
    i = which(image_bcs %in% names(barcodes))
    image_bcs = image_bcs[i]
    
    # Re-order and subset
    i = match(names(barcodes), image_bcs)
    i = i[!is.na(i)]
    image_bcs = image_bcs[i]
    image = image[image_bcs]
    
    # Re-name
    image_bcs = SeuratObject::Cells(image)
    new_image_bcs = unname(barcodes[SeuratObject::Cells(image)])
    image = SeuratObject::RenameCells(image, new.names=new_image_bcs)
    
    # Update barcode metadata
    if (!is.null(barcode_metadata)) {
      barcode_metadata = barcode_metadata[image_bcs,]
      rownames(barcode_metadata) = new_image_bcs
      attr(image, "barcode_metadata") = barcode_metadata
    }
  }
  
  return(image)
}

#' Create a segmentation object.
#'
#' @description Converts cell boundary coordinates into a Seurat segmentation object.
#'
#' @param coords Coordinate table used to create segmentations.
#' @return A Seurat Segmentation object.
#'
#' @note AI-assisted documentation.
CreateSegmentationImproved = function(coords) {
  library(sp)
  library(SeuratObject)
  
  assertthat::assert_that(all(colnames(coords) == c("cell", "x", "y")),
                          msg="Function 'CreateSegmentationImproved' requires a table with columns 'cell', 'x' and 'y'.")
  
  coords_cell_names = coords[[1]]
  coords_cell_names = factor(coords_cell_names, levels=unique(coords_cell_names))
  
  coords = as.matrix(coords[, 2:3])
  coords = split(x=coords, f=coords_cell_names)
  coords = purrr::map(coords, .f=matrix, ncol=2, dimnames=list(NULL, c("x", "y")))
  
  polygons_names = names(coords)
  polygons = purrr::map(seq_along(coords), function(i) {
    return(Polygons(
      srl=list(Polygon(coords=coords[[i]])),
      ID=polygons_names[i])
    )
  })
  polygons = SpatialPolygons(Srl=polygons)
  polygons = as(polygons, "Segmentation")
  CheckGC()
  return(polygons)
}

#' Read 10x Xenium image data.
#'
#' @description Reads Xenium centroid, segmentation and molecule coordinate data into a Seurat field-of-view object.
#'
#' @param image_dir Directory containing spatial image or coordinate data.
#' @param barcodes Optional barcode vector used to filter, order or rename cells. Default is NULL.
#' @param segmentation_type For segmented output, load 'nuclei' or 'cell' segmentations  or just 'centroids' cell centers. Default is 'centroids'.
#' @return A Seurat FOV object with barcode metadata attached.
#'
#' @note AI-assisted documentation.
ReadImage_10xXenium = function(image_dir, barcodes=NULL, segmentation_type="centroids") {
  # Checks
  assertthat::is.readable(image_dir)
  assertthat::assert_that(file.exists(file.path(image_dir, "cells.parquet")),
                          msg=FormatString("10x Xenium image directory {image_dir} misses the file 'cells.parquet'."))
  assertthat::assert_that(file.exists(file.path(image_dir, "cell_boundaries.parquet")),
                          msg=FormatString("10x Xenium image directory {image_dir} misses the file 'cell_boundaries.parquet'."))
  assertthat::assert_that(file.exists(file.path(image_dir, "transcripts.parquet")),
                          msg=FormatString("10x Xenium image directory {image_dir} misses the file 'transcripts.parquet'."))
  
  valid_segmentation_types = c("centroids", "cell", "nuclei")
  assertthat::assert_that(segmentation_type %in% valid_segmentation_types,
                          msg=FormatString("Segmentation type is {segmentation_type} but must be one of: {valid_segmentation_types*}."))
  
  mols.qv.threshold = 20
  options(stringsAsFactors=FALSE)
  coords = list()
  
  # Read cell centroids, nucleus and cell area
  cell_centroids = arrow::open_dataset(file.path(image_dir, "cells.parquet"),
                                        schema=arrow::schema(cell_id=arrow::string(), 
                                                             x_centroid=arrow::float(), 
                                                             y_centroid=arrow::float(),
                                                             cell_area=arrow::float(),
                                                             nucleus_area=arrow::float()))
  cell_centroids = data.table::as.data.table(cell_centroids)
  colnames(cell_centroids) = c("cell", "x", "y", "cell_area", "nucleus_area")
  
  if (!is.null(barcodes)) {
    # Keep only barcodes that are requested
    i = which(cell_centroids$cell %in% names(barcodes))
    cell_centroids = cell_centroids[i, ]
    
    # Reorder barcodes
    i = match(cell_centroids$cell, names(barcodes))
    cell_centroids = cell_centroids[i, ]
    
    assertthat::assert_that(all(cell_centroids$cell == names(barcodes)),
                            msg="Barcodes for cell centroids do not match the requested barcodes.")
    
    # Rename
    cell_centroids$cell = barcodes
  }
  
  coords = c(coords, centroids = SeuratObject::CreateCentroids(cell_centroids[, c("cell", "x", "y")]))
  
  # Read segmentations (area of cells)
  if (segmentation_type %in% c("cell", "nuclei")) {
    boundaries = arrow::open_dataset(file.path(image_dir, ifelse(segmentation_type=="cell", "cell_boundaries.parquet", "nucleus_boundaries.parquet")),
                                          schema=arrow::schema(cell_id=arrow::string(), 
                                                               vertex_x=arrow::float(), 
                                                               vertex_y=arrow::float()))
    boundaries = data.table::as.data.table(boundaries)
    names(boundaries) = c("cell", "x", "y")
    
    if (!is.null(barcodes)) {
      # Keep only barcodes that are requested
      i = which(boundaries$cell %in% names(barcodes))
      boundaries = boundaries[i, ]
      
      # Reorder barcodes
      boundaries$row = 1:nrow(boundaries)
      boundaries$cell_idx = match(boundaries$cell, names(barcodes))
      i = order(boundaries$cell_idx, boundaries$row)
      boundaries = boundaries[i, ]
      boundaries$row = NULL
      boundaries$cell_idx = NULL
      
      # Rename
      new = barcodes[boundaries$cell]
      assertthat::assert_that(all(!is.na(new)),
                              msg="Barcodes for cell centroids do not match the requested barcodes.")
      
      boundaries$cell = new
    }
    coords = c(coords, segmentations = CreateSegmentationImproved(boundaries))
  }
  
  # Load microns (molecule coordinates)
  transcripts = arrow::open_dataset(file.path(image_dir, "transcripts.parquet"),
                                    schema=arrow::schema(feature_name=arrow::string(), 
                                                         x_location=arrow::float(), 
                                                         y_location=arrow::float(), 
                                                         qv=arrow::float()))
  transcripts = transcripts %>% dplyr::filter(qv >= mols.qv.threshold) %>% dplyr::select(-qv)
  transcripts = data.table::as.data.table(transcripts)
  colnames(transcripts) = c("gene", "x", "y")
  molecules = SeuratObject::CreateMolecules(transcripts, key='mols_')
  
  # Create FOV (coordinates plus transcript info)
  image = SeuratObject::CreateFOV(coords=coords,
                                  molecules=molecules,
                                  assay = 'Spatial',
                                  key = 'fov_')
  
  # Add information about cell_area and nucleus_area as barcode_metadata
  barcode_metadata = as.data.frame(cell_centroids[, c("cell", "cell_area", "nucleus_area")]) %>%
    tidyr::replace_na(list(cell_area=0, nucleus_area=0))
  rownames(barcode_metadata) = as.character(barcode_metadata$cell)
  barcode_metadata$cell = NULL
  attr(image, "barcode_metadata") = barcode_metadata
  
  # Set default boundary
  SeuratObject::DefaultBoundary(image) = "centroids"
  
  return(image)
}

#' Read spatial image data by technology.
#'
#' @description Dispatches spatial image loading for Visium, Visium HD and Xenium data.
#'
#' @param image_dir Directory containing spatial image or coordinate data.
#' @param technology Sequencing or spatial technology name.
#' @param assay Assay to use; NULL uses the default assay when supported.
#' @param barcodes Optional barcode vector used to filter, order or rename cells.
#' @param segmentation_type For segmented output, load 'nuclei' or 'cell' segmentations, or just 'centroids' cell centers. Default is 'centroids'.
#' @return A Seurat image or FOV object with the requested default assay.
#'
#' @note AI-assisted documentation.
ReadImage = function(image_dir, technology, assay, barcodes, segmentation_type="centroids") {
  library(magrittr)
  
  # Checks
  valid_technologies = c("10x_visium", "10x_visiumhd", "10x_xenium")
  assertthat::assert_that(technology %in% valid_technologies,
                          msg=FormatString("Technology is {technology} but must be one of: {valid_technologies*}."))
  
  # Read image
  if(technology %in% c("10x_visium", "10x_visiumhd")) {
    # Visium
    image = ReadImage_10xVisium(image_dir=image_dir, barcodes=barcodes, segmentation_type=segmentation_type)
  } else if(technology == "10x_xenium") {
    # Xenium
    image = ReadImage_10xXenium(image_dir=image_dir, barcodes=barcodes, segmentation_type=segmentation_type)
  }
  
  # Set default assay for image
  Seurat::DefaultAssay(image) = assay
  
  return(image)
}

#' Read Smart-seq metrics.
#'
#' @description Reads Smart-seq metrics from a metrics file.
#'
#' @param metrics_file Path to a metrics file.
#' @return A data frame with run metrics.
#'
#' @note AI-assisted documentation.
ReadMetrics_Smartseq = function(metrics_file) {
  # Checks
  assertthat::is.readable(metrics_file)
  
  # Read file
  metrics_table = readr::read_delim(metrics_file, col_names=TRUE, show_col_types=FALSE)
  
  return(metrics_table)
}

#' Read 10x metrics.
#'
#' @description Reads 10x metrics summary data.
#'
#' @param metrics_file Path to a metrics file.
#' @return A data frame with run metrics.
#'
#' @note AI-assisted documentation.
ReadMetrics_10x = function(metrics_file) {
  #metrics_file = "/projects/seq-work/analysis/konstantint/bfx2278/cellranger_multi/Pwl3_CMO311_A1_CMO312_alt/outs/per_sample_outs/A1/metrics_summary.csv"
  #metrics_file = "/projects/seq-work/analysis/yuliiah/bfx2322/cellranger_arc/m194T/outs/summary.csv"
  library(magrittr)
  
  # Checks
  assertthat::is.readable(metrics_file)
  
  # Read file
  metrics_table = readr::read_delim(metrics_file, col_names=TRUE, show_col_types=FALSE)
  metrics_table_colnms = colnames(metrics_table)
  metrics_table = as.data.frame(metrics_table)
  
  if (metrics_table_colnms[1] == "Category") {
    # Produced by cellranger multi
    # https://support.10xgenomics.com/single-cell-gene-expression/software/pipelines/latest/output/metrics-summary-csv
    
    # Subset per-sample metrics
    # Also only keep overall metrics but not the ones calculated for various groups
    metrics_table = metrics_table %>% 
      dplyr::filter(Category=="Cells", is.na(`Grouped By`)) %>%
      dplyr::select(library_type=`Library Type`, Metric=`Metric Name`, Value=`Metric Value`)
    
    # Split by library type and convert into wide table
    metrics_table = split(metrics_table, metrics_table$library_type)
    metrics_table = purrr::map(metrics_table, function(tbl) {
      tbl = tbl %>% dplyr::select(-library_type) %>% tidyr::pivot_wider(names_from="Metric", values_from="Value") %>% as.data.frame()
      return(tbl)
    })
  } else {
    # Produced by other cellranger pipelines (standard, multiome, atac, visium, xenium)
    metrics_table = list(Overall=metrics_table)
  }
  
  return(metrics_table)
}

#' Read Parse Biosciences metrics.
#'
#' @description Reads Parse Biosciences metrics data.
#'
#' @param metrics_file Path to a metrics file.
#' @return A data frame with run metrics.
#'
#' @note AI-assisted documentation.
ReadMetrics_ParseBio = function(metrics_file) {
  #metrics_file = "/projects/seq-work/analysis/annee/bfx2302/splitpipe/L132590_Sl_1_62500cells/BC001/report/analysis_summary.csv"
  
  # Checks
  assertthat::is.readable(metrics_file)
  
  # Read file
  metrics_table = readr::read_delim(metrics_file, col_names=c("Metric", "Value"), col_select=1:2, show_col_types=FALSE, skip=1)
  metrics_table = metrics_table %>% 
    tidyr::pivot_wider(names_from=1, values_from=2) %>%
    as.data.frame()
  metrics_table = list(metrics_table)
  
  return(metrics_table)
}

#' Read Scale Bio metrics.
#'
#' @description Reads Scale Bio metrics data.
#'
#' @param metrics_file Path to a metrics file.
#' @return A data frame with run metrics.
#'
#' @note AI-assisted documentation.
ReadMetrics_ScaleBio = function(metrics_file) {
  #metrics_file = "/projects/seq-work/analysis/SCdev/bfx2279/scalerna/output/reports/csv/BC238.reportStatistics.csv"
  library(magrittr)
  
  # Checks
  assertthat::is.readable(metrics_file)
  
  # Read file
  metrics_table = readr::read_delim(metrics_file, col_names=TRUE, show_col_types=FALSE)

  # Only keep sections "Reads" and "Cells"
  metrics_table = metrics_table %>% dplyr::filter(Sample %in% c("Reads", "Cells"))
  metrics_table = metrics_table %>% 
    dplyr::select(-Sample) %>%
    tidyr::pivot_wider(names_from=1, values_from=2) %>%
    as.data.frame()
  
  metrics_table = list(Overall=metrics_table)
  return(metrics_table)
}

#' Read metrics by technology.
#'
#' @description Dispatches metrics loading for supported sequencing technologies.
#'
#' @param metrics_file Path to a metrics file.
#' @param technology Sequencing or spatial technology name.
#' @return A data frame with technology-specific metrics.
#'
#' @note AI-assisted documentation.
ReadMetrics = function(metrics_file, technology) {
  #metrics_file = datasets$metrics_file[1]
  #technology = "10x"
  
  # Checks
  valid_technologies = c("smartseq2", "smartseq3", "10x", "10x_visium", "10x_visiumhd", "10x_xenium", "parse", "scale")
  assertthat::assert_that(technology %in% valid_technologies,
                          msg=FormatString("Technology is {technology} but must be one of: {valid_technologies*}."))
  
  # Read metrics file
  if (technology %in% c("smartseq2", "smartseq3")) {
    metrics_table = ReadMetrics_SmartSeq(metrics_file=metrics_file)
  } else if(technology %in% c("10x", "10x_visium", "10x_visiumhd", "10x_xenium")) {
    metrics_table = ReadMetrics_10x(metrics_file=metrics_file)
  } else if(technology == "parse") {
    metrics_table = ReadMetrics_ParseBio(metrics_file=metrics_file)
  } else if(technology == "scale") {
    metrics_table = ReadMetrics_ScaleBio(metrics_file=metrics_file)
  }
  
  return(metrics_table)
}

#' Parse plate information from cell names.
#'
#' @description Extracts plate, row and column information from cell names using a regular expression.
#'
#' @param cell_names Cell names to parse.
#' @param pattern Regular expression used for parsing. Default is '_(\\d+)_([A-Z])(\\d+)$'.
#' @return A data frame with parsed plate metadata.
#'
#' @note AI-assisted documentation.
ParsePlateInformation = function(cell_names, pattern='_(\\d+)_([A-Z])(\\d+)$') {
  library(magrittr)
  
  # Split cell name into plate information and rest
  rest = gsub(pattern=pattern, replacement="", x=cell_names)
  plate_information = as.data.frame(stringr::str_match(string=cell_names, pattern=pattern), stringsAsFactors=FALSE)
  plate_information[, 1] = NULL
  
  if (ncol(plate_information) == 2) {
    colnames(plate_information) = c("PlateRow", "PlateCol")
    plate_information$PlateNumber = NA 
  } else if (ncol(plate_information) == 3) {
    colnames(plate_information) = c("PlateNumber", "PlateRow", "PlateCol")
  }
  plate_information = plate_information[, c("PlateNumber", "PlateRow", "PlateCol")]
  plate_information$Rest = rest
  
  plate_information$PlateNumber = as.integer(plate_information$PlateNumber)
  plate_information$PlateRow = as.character(plate_information$PlateRow)
  plate_information$PlateCol = as.integer(plate_information$PlateCol)
  
  # Decide on plate layout
  if ("Q" %in% plate_information$PlateRow | max(c(-Inf,plate_information$PlateCol), na.rm=T) > 24) {
    # super plate?
    plate_information$PlateRow = factor(plate_information$PlateRow, 
                                        levels=c("A","B","C","D","E","F","G","H","I","J","K","L","M","N","O","P","Q","R","S","T","U","V","W","X","Y","Z"), 
                                        ordered=TRUE)
    plate_information$PlateCol = factor(plate_information$PlateCol, levels=1:max(c(-Inf,plate_information$PlateCol), na.rm=T), ordered=TRUE)
  } else if ("I" %in% plate_information$PlateRow | max(c(-Inf,plate_information$PlateCol), na.rm=T) > 12) {
    # 384 plate
    plate_information$PlateRow = factor(plate_information$PlateRow, 
                                        levels=c("A","B","C","D","E","F","G","H","I","J","K","L","M","N","O","P"), 
                                        ordered=TRUE)
    plate_information$PlateCol = factor(plate_information$PlateCol, levels=1:24, ordered=TRUE)
  } else {
    plate_information$PlateRow = factor(plate_information$PlateRow, ordered=TRUE)
    plate_information$PlateCol = factor(plate_information$PlateCol, ordered=TRUE)
  }
  
  return(plate_information)
}

#' Save a Seurat object with on-disk data.
#'
#' @description Saves a Seurat object and optionally copies or reuses associated on-disk matrix layers.
#'
#' @param sc Seurat object.
#' @param outdir Output directory.
#' @param write_disk_data Whether to copy on-disk assay data. Default is TRUE.
#' @param relative_paths Whether stored on-disk paths should be relative. Default is FALSE.
#' @param compress Whether to compress the saved RDS file. Default is FALSE.
#' @return Writes the Seurat object and layer data to disk; no explicit return value.
#'
#' @note AI-assisted documentation.
SaveSeuratRdsWrapper = function(sc, outdir, write_disk_data=TRUE, relative_paths=FALSE, compress=FALSE) {
  # If output directory does not exist, create it
  if (!dir.exists(outdir)) dir.create(outdir, recursive=TRUE)
  
  # Make sure output directory is empty
  files = list.files(outdir)
  assertthat::assert_that(length(files) == 0,
                          msg=FormatString("Target directory for Seurat object and associated matrix directories at {outdir} must be empty but is not. Please delete all files and directories in this directory."))
  
  # Name of seurat object
  file = file.path(outdir, "sc.rds")
  file = normalizePath(path=file, winslash="/", mustWork=FALSE)
  
  # Check that the fs package is installed for file moving (in case there are on-disk matrices)
  assertthat::assert_that(require("fs"), msg="The package 'fs' is required to move on-disk matrices. Please install it.")
  
  # Assays
  assays = SeuratObject::.FilterObjects(sc, classes.keep="StdAssay")
  
  # Progressor
  p = progressr::progressor(along=assays, auto_finish=TRUE)
  on.exit(expr=p(type="finish"), add=TRUE)
  p(message=FormatString("Looking for on-disk matrices in {length(assays)} assays", quote=FALSE), class="sticky", amount=0)
  
  # Set up table with on-disk matrix information
  cache = vector(mode="list", length=length(assays))
  names(cache) = assays
  destdir = dirname(file)
  
  # This table contains information about already existing on-disk directories
  save_seurat_rds = SeuratObject::Tool(sc, "SaveSeuratRds")
  
  # Loop over assays
  for (assay in assays) {
    p(message = FormatString("Searching through assay {assay}"), class="sticky", amount=0)
    
    # Loop over layers and collect information required for on-disk matrices
    layer_disk_info = purrr::map_dfr(SeuratObject::Layers(sc[[assay]]), function(layer) {
      # Get layer data
      layer_data = SeuratObject::LayerData(sc[[assay]], layer=layer)
      
      # Get path(s) to on-disk matrix
      layer_disk_paths = SeuratObject::.FilePath(layer_data)
      
      # Empty means no on-disk data and can be skipped
      layer_disk_paths = layer_disk_paths[nzchar(layer_disk_paths) > 0]
      if (length(layer_disk_paths)==0) layer_disk_paths = NULL
      if (is.null(layer_disk_paths)) return(NULL)
      
      # If a layer consists of multiple on-disk directories, split them
      layer_disk_paths = unlist(strsplit(layer_disk_paths, ","))
      layer_disk_paths = trimws(layer_disk_paths)
      
      # We want to keep the paths relative to the current directory
      layer_disk_paths = fs::path_rel(layer_disk_paths)
      
      # If write_disk_data is FALSE and the on-disk directories already exist 
      # (from previous run, stored in tool SaveSeuratRds) change paths so that 
      # these are used
      if (!write_disk_data & !is.null(save_seurat_rds)) {
        known_disk_paths = unlist(strsplit(save_seurat_rds$path, ","))
        known_disk_paths = trimws(known_disk_paths)
        layer_disk_paths = purrr::map_chr(layer_disk_paths, function(p) {
          i = which(basename(known_disk_paths) %in% basename(p))
          if (length(i) == 1) {
            return(known_disk_paths[i])
          } else if (length(i) == 0) {
            return(p)
          } else {
            stop("Multiple on-disk directories found for the same layer. This should not happen.")
          }
        })
      }
      
      # Return table with information
      layer_disk_fxn = SeuratObject::.DiskLoad(layer_data)
      if (is.null(layer_disk_fxn)) layer_disk_fxn = identity
      return(data.frame(
        # Layer name
        layer=layer,
        # Path(s) to on-disk matrix
        path=paste(layer_disk_paths, collapse=","),
        # Class of on-disk matrix
        class=paste(class(layer_data), collapse=","),
        # Package of on-disk matrix
        pkg=SeuratObject::.ClassPkg(layer_data),
        # Function to load on-disk matrix
        fxn=layer_disk_fxn
      ))
    })
    
    # No on-disk layers found, skip (everything stored in Seurat object)
    if (is.null(layer_disk_info) || !nrow(layer_disk_info)) {
      p(message="No on-disk layers found", class="sticky", amount=0)
      next
    }
    
    # Write on-disk matrices (if needed)
    if (write_disk_data) {
      for (i in seq_len(length.out=nrow(layer_disk_info))) {
        layer = layer_disk_info$layer[i]
        
        # A on-disk matrix can consist of multiple data directories
        layer_disk_paths = unlist(strsplit(layer_disk_info$path[i], ","))
        layer_disk_paths = trimws(layer_disk_paths)
        
        # Iterate over paths of data directories, copy them (if needed) and return new paths
        new_layer_disk_paths = purrr::map(layer_disk_paths, function(p) {
          np = file.path(destdir, basename(p))
          
          # If p already exists and we do not want write the data, do not write, 
          # just return
          if (file.exists(p) & !write_disk_data) return(p)
          
          # If np already exists, do not write, just return
          if (file.exists(np)) return(np)
          
          # Else write
          p(message=FormatString("Writing on-disk directory {basename(p)}, layer {layer}, to {destdir}"), class="sticky", amount = 0)
          np = as.character(.FileMove(path=p, new_path=destdir))
          return(np)
        })

        new_layer_disk_paths = paste(unlist(new_layer_disk_paths), collapse=",")
        layer_disk_info[i, "path"] = new_layer_disk_paths
      }
    }
    
    # If requested, store paths to on-disk matrices relative to Seurat object
    if (relative_paths) {
      p(message=FormatString("Adjusting paths to be relative to {dirname(file)}"), class="sticky", amount=0)
      
      for (i in seq_len(length.out=nrow(layer_disk_info))) {
        layer_disk_paths = unlist(strsplit(layer_disk_info$path[i], ","))
        new_layer_disk_paths = purrr::map(layer_disk_paths, function(p) {
          return(fs::path_rel(path=p, start=dirname(path=file)))
        })
      }
    }
    
    # Add to cache information
    layer_disk_info$assay = assay
    cache[[assay]] = layer_disk_info
    
    if (nrow(layer_disk_info) == length(SeuratObject::Layers(sc[[assay]]))) {
      p(message = FormatString("Clearing layers from {assay}"), class="sticky", amount=0)
      adata = SeuratObject::S4ToList(sc[[assay]])
      adata$layers = list()
      adata$default = 0L
      adata$cells = SeuratObject::LogMap(colnames(sc[[assay]]))
      adata$features = SeuratObject::LogMap(rownames(sc[[assay]]))
      sc[[assay]] = SeuratObject::ListToS4(adata)
    } else {
      p(message = FormatString("Clearing layers from {assay}"), class="sticky", amount=0)
      for (layer in layer_disk_info$layer) {
        SeuratObject::LayerData(sc[[assay]], layer=layer) = NULL
      }
    }
    p()
  }
  
  # Update table with on-disk matrix information in Seurat object
  cache = do.call("rbind", cache)
  if (!is.null(cache) && nrow(cache) > 0) {
    p(message="Saving on-disk cache to object", class="sticky", amount=0)
    row.names(cache) = NULL
    #SeuratObject::Tool(sc) = cache
    sc@tools$SaveSeuratRds = cache
  }
  
  saveRDS(sc, file=file, compress=compress)
}

#' Copy on-disk matrix directories.
#'
#' @description Copies on-disk assay layers to a new directory and updates their paths in a Seurat object.
#'
#' @param sc Seurat object.
#' @param dir Target directory.
#' @param assays Assays to read, write or process. Default is NULL.
#' @param layer Assay layer to use. Default is NULL.
#' @param update_tool_saveseuratrds Whether to update SaveSeuratRds tool metadata. Default is FALSE.
#' @return A Seurat object with updated on-disk layer paths.
#'
#' @note AI-assisted documentation.
UpdateMatrixDirs = function (sc, dir, assays=NULL, layer=NULL, update_tool_saveseuratrds=FALSE) {
  # New directory for on-disk matrices
  dir = normalizePath(path=dir, winslash="/", mustWork=FALSE)
  if (is.null(assays)) assays = SeuratObject::Assays(sc)
  
  # Stores information about on-disk matrices
  cache = SeuratObject::Tool(sc, slot="SaveSeuratRds")
  
  # Iterate over assays
  progr = progressr::progressor(along=assays)
  progr(message=paste("Copying on-disk matrices to directory", dir), class="sticky", amount=0)
  
  for (a in assays) {
    # Skip if assay has no information about on-disk matrices
    if (!a %in% cache$assay) next
    
    progr(message = paste("Searching through assay", a), class="sticky", amount=0)
    
    if (!is.null(layer)) {
      layers = SeuratObject::Layers(sc, assay=a, layers=layer)
    } else {
      layers = SeuratObject::Layers(sc, assay=a)
    }
    
    # Iterate over layers
    for(i in seq_along(layers)) {
      # Get IterableMatrix for layer
      data = SeuratObject::LayerData(sc, assay=a, layer=layers[i])
      
      # Get old path
      path = SeuratObject::.FilePath(x=data)
      path = Filter(f=nzchar, x=path)
      if (is.null(path)) next
      
      # Move on-disk matrix directory to new path
      progr(message = paste("Moving layer", layers[i], "to", dir), class="sticky", amount=0)
      
      path = unlist(strsplit(path, ","))
      new_path = lapply(path, function(p) {
        np = file.path(dir, basename(p))
        assertthat::assert_that(!file.exists(np) & !dir.exists(np),
                                msg=FormatString("Cannot copy matrix directory to already existing path {np}. Please delete this path first."))
        return(as.character(.FileMove(path=p, new_path=dir)))
      })
      new_path = as.character(paste(unlist(new_path), collapse=","))
      
      # Reload matrix directory with new path into Seurat object
      fnx = SeuratObject::.DiskLoad(data)
      fnx = eval(expr = str2lang(fnx))
      SeuratObject::LayerData(sc, assay=a, layer=layers[i]) = fnx(new_path)
      
      # Update path for on-disk matrices
      if (!is.null(cache)) {
        idx = which(cache$assay == a & cache$layer == layers[i])
        cache$path[idx] = new_path
      }
    }
  }
  progr(type='finish')
  
  # Update information about on-disk matrices in Seurat object if requested
  if (update_tool_saveseuratrds) {
    if (!is.null(cache) && nrow(cache) > 0) {
      row.names(cache) = NULL
      sc@tools$SaveSeuratRds = cache
    }
  }
  
  return(sc)
}


#' Export a Loupe file.
#'
#' @description Exports counts, categorical metadata and embeddings from a Seurat object to a Loupe file.
#'
#' @param sc Seurat object.
#' @param assay Assay to use; NULL uses the default assay when supported. Default is NULL.
#' @param categories Categorical metadata columns to include. Default is NULL.
#' @param embeddings Dimensionality reductions or embeddings to include. Default is NULL.
#' @param barcodes Optional barcode vector used to filter, order or rename cells. Default is NULL.
#' @param output_dir Output directory. Default is ".".
#' @param output_name Output file name. Default is "cloupe.cloupe".
#' @return The status returned by loupeR when creating the Loupe file.
#'
#' @note AI-assisted documentation.
ExportLoupe = function(sc, assay=NULL, categories=NULL, embeddings=NULL, barcodes=NULL, output_dir=".", output_name="cloupe.cloupe") {
  # Download executable for loupeR
  loupeR::setup()
  
  # It it does not work, it has to be done manually
  louper_status = loupeR:::needs_setup()
  if (!louper_status$success) stop(louper_status$msg)
  
  # Check requested assays
  if (is.null(assay)) assay = SeuratObject::DefaultAssay(sc)
  assertthat::assert_that(all(assay %in% SeuratObject::Assays(sc)),
                          msg=FormatString("Requested assay {assay} part of the Seurat object."))
  
  # Barcoded and barcode metadata
  if (is.null(barcodes)) barcodes = SeuratObject::Cells(sc[[assay]])
  barcode_metadata = sc[[]][barcodes, ]
  
  # Check and discard numeric columns (Loupe cannot handle them)
  if (is.null(categories)) categories = colnames(barcode_metadata)
  assertthat::assert_that(all(categories %in% colnames(barcode_metadata)),
                          msg="Not all requested categories are part of the cell metadata.")
  categories = purrr::discard(categories, function(i) return(is.numeric(barcode_metadata[, i])))
  
  # Get counts of assay and convert to numeric matrix
  counts = SeuratObject::GetAssayData(sc, assay=assay, layer="counts")
  counts = as(counts[, barcodes], "CsparseMatrix")
  
  # Replace NA with "NA" in barcode metadata
  # Convert character columns to factors
  categorial_data = purrr::map(categories, function(x) {
    v = barcode_metadata[, x]
    if (!is.factor(v)) {
      v = factor(as.character(v))
    }
    if (any(is.na(v))) v = forcats::fct_na_value_to_level(v, level="NA")
    return(v)
  })
  names(categorial_data) = categories
  categorial_data[["active_cluster"]] = categorial_data[["seurat_clusters"]]
  
  # Get embeddings data
  if (is.null(embeddings)) embeddings = SeuratObject::Reductions(sc)
  embedding_names = embeddings
  embeddings = purrr::map(embedding_names, function(r) {
    emb = SeuratObject::Embeddings(sc, r)[,1:2]
    emb = emb[barcodes, , drop=FALSE]
    return(emb)
  })
  names(embeddings) = embedding_names
  
  # Seurat object version
  seurat_obj_version = NULL
  if (!is.null(sc@version)) seurat_obj_version = as.character(sc@version)
  
  # loupeR does not support Visium HD segmentated data and will fail because the barcode names do not match any of the accepted formats defined in the package.
  # The easiest way is to reformat the barcode names so that they match the format accepted for Xenium (which is "closest").
  bcs = colnames(counts)
  segmented_cellids_idx = grep("^cellid_", bcs)
  if (length(segmented_cellids_idx) > 0) {
    segmented_cellids = bcs[segmented_cellids_idx]
    segmented_cellids = gsub("^cellid_", "cellid-", segmented_cellids) 
    segmented_cellids = gsub("-(\\d+)$", "_\\1", segmented_cellids)
    bcs[segmented_cellids_idx] = segmented_cellids
  }
  colnames(counts) = bcs
  
  embeddings = purrr::map(embeddings, function(emb) {
    rownames(emb) = bcs
    return(emb)
  })
  
  # Create Loupe file
  success = loupeR::create_loupe(counts, 
                                 clusters=categorial_data,
                                 projections=embeddings,
                                 output_dir=output_dir,
                                 output_name=gsub("\\.cloupe", "", output_name),
                                 force=TRUE,
                                 seurat_obj_version=seurat_obj_version)
}

#' Export Xenium Explorer categories.
#'
#' @description Exports categorical Seurat metadata to a Xenium Explorer analysis archive.
#'
#' @param sc Seurat object.
#' @param assay Assay to use; NULL uses the default assay when supported. Default is NULL.
#' @param categories Categorical metadata columns to include. Default is NULL.
#' @param barcodes Optional barcode vector used to filter, order or rename cells. Default is NULL.
#' @param output_dir Output directory. Default is ".".
#' @param output_name Output file name. Default is "analysis.zarr.zip".
#' @return Invisibly returns NULL.
#'
#' @note AI-assisted documentation.
ExportXeniumExplorer = function(sc, assay=NULL, categories=NULL, barcodes=NULL, output_dir=".", output_name="analysis.zarr.zip") {
  # For this function, we need a datasets table in the misc slot (to get all barcodes present in the dataset)
  assertthat::assert_that("datasets" %in% names(sc@misc),
                          msg="This function requires the Seurat object to have a 'datasets' table in the misc slot with columns 'experiment' for orig.ident and 'path' for the path to the dataset.")
  datasets = sc@misc$datasets
  
  # Check requested assays
  if (is.null(assay)) assay = SeuratObject::DefaultAssay(sc)
  assertthat::assert_that(all(assay %in% SeuratObject::Assays(sc)),
                          msg=FormatString("Requested assay {assay} part of the Seurat object."))
  
  # Barcoded and barcode metadata
  if (is.null(barcodes)) barcodes = SeuratObject::Cells(sc[[assay]])
  barcode_metadata = sc[[]][barcodes, ]
  
  # Moreover, there needs to be a column 'orig_barcode' in the cell metadata
  assertthat::assert_that("orig_barcode" %in% colnames(barcode_metadata),
                          msg="This function requires the Seurat object to have a column 'orig_barcode' in the cell metadata.")
  
  # Check and discard numeric columns (Xenium Explorer cannot handle them)
  if (is.null(categories)) categories = colnames(barcode_metadata)
  assertthat::assert_that(all(categories %in% colnames(barcode_metadata)),
                          msg="Not all requested categories are part of the cell metadata.")
  categories = purrr::discard(categories, function(i) return(is.numeric(barcode_metadata[, i])))
  
  # Per dataset
  for(smp in levels(barcode_metadata$orig.ident)) {
    dir.create(file.path(output_dir, smp), showWarnings=FALSE, recursive=TRUE)
    
    # Get path to dataset and get a list of all barcodes present in the dataset
    # This is needed because the Xenium Explorer requires all barcodes to be present in the metadata (even if they are not part of the analysis)
    dataset_path = datasets %>% 
      dplyr::filter(experiment == smp) %>% 
      dplyr::pull(path)
    
    # Get a list of all barcodes present in the dataset
    if (dir.exists(dataset_path)) {
      # 10x market exchange format
      barcodes_file = dplyr::case_when(
        file.exists(file.path(dataset_path, "barcodes.tsv")) ~ "barcodes.tsv",
        .default="barcodes.tsv"
      )
      
      unfiltered_barcodes = readLines(file.path(dataset_path, barcodes_file))
    } else {
      # h5 file
      hdf5_fh = hdf5r::H5File$new(dataset_path, mode = "r+")
      unfiltered_barcodes = hdf5_fh[["/matrix/barcodes"]][]
      hdf5_fh$close()
    }
    
    # Get dataset barcodes and metadata
    bcs = barcode_metadata %>% 
      dplyr::filter(orig.ident == smp) %>% 
      rownames()
    categories = categories[categories != "orig_barcode"]
    categorial_data = barcode_metadata[bcs, c("orig_barcode", categories)]
    rownames(categorial_data) = NULL
    
    # Add filtered (removed) barcodes to metadata table
    if (length(unfiltered_barcodes) > length(barcodes)) {
      categorial_data = categorial_data %>% 
        dplyr::bind_rows(
          data.frame(orig_barcode=setdiff(unfiltered_barcodes, barcodes))
        )
    }
    i = match(unfiltered_barcodes, categorial_data$orig_barcode)
    categorial_data = categorial_data[i, ]
    
    # Convert character columns to factors
    categorial_data = purrr::map(categories, function(x) {
      v = categorial_data[, x]
      if (!is.factor(v)) {
        v = factor(as.character(v))
      }
      return(v)
    })
    names(categorial_data) = categories
    
    # Attributes for zarr store
    zarr_attr = list("major_version" = 1,
                     "minor_version" = 0,
                     "number_groupings" = length(categorial_data),
                     "grouping_names" = names(categorial_data),
                     "group_names" = unname(purrr::map(categorial_data, levels)))
    
    # Convert categorial data to zarr-compatible format (lots of indices packed)
    zarr_categorial_data = purrr::map(categorial_data, function(values) {

      # For each categories, get the cell indices (note: we switch now to 0-based indices)
      values_indices = purrr::map(levels(values), function(cat) return(which(values == cat) - 1))
      
      # For each category, get the cumulative length of cell indices
      values_cum_len = purrr::map(values_indices, length) %>% 
        unlist() %>% 
        cumsum() %>%
        as.integer()
      
      # indices: array of the cell indices assigned to one of the categories
      indices = values_indices %>% unlist()
      
      # indptr: indicates the cell index value (row) where a new category begins
      if (length(values_cum_len) == 1) {
        indptr = c(0)
      } else {
        indptr = c(0, values_cum_len[1:length(values_cum_len)-1])
      }
      
      if (length(indices) == 0){
        indptr = as.integer(c())
      }
      
      return(list("indices" = as.integer(indices), "indptr" = as.integer(indptr)))
    })
    names(zarr_categorial_data) = names(categorial_data)
    
    # Now switch to python via reticulate
    # zarr_module is used to access the python module zarr, numpy_module ...
    py_require("zarr")
    zarr_module = import("zarr", convert=FALSE)
    py_require("numpy")
    numpy_module = import("numpy", convert=FALSE)
    
    # Create a zarr store file
    zarr_store = zarr_module$ZipStore(file.path(output_dir, smp, "analysis.zarr.zip"), mode="w")
    
    # Create a hierarchy with root and group "cell_groups"
    root = zarr_module$group(store=zarr_store)
    cell_groups = root$create_group("cell_groups")
    
    # Add zarr groups
    for(i in seq_along(zarr_categorial_data)) {
      indices = zarr_categorial_data[[i]]$indices
      indptr = zarr_categorial_data[[i]]$indptr
      chunk_size = max(length(indices), 1)
      
      group = cell_groups$create_group(as.character(i-1))
      group$array("indices", 
                  numpy_module$array(indices, dtype="uint32"), 
                  dtype="uint32", 
                  chunks=reticulate::tuple(chunk_size))
      group$array("indptr", 
                  numpy_module$array(indptr, dtype="uint32"), 
                  dtype="uint32", 
                  chunks=reticulate::tuple(chunk_size))
    }
    
    cell_groups$attrs$put(zarr_attr)
    zarr_store$close()
  }
}
