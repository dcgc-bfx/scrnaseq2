#################
# Configuration #
#################

# Do not convert character vectors automatically into factors
options(stringsAsFactors=FALSE)

# Get rid of info of dplyr when grouping: `summarise()` regrouping output by 'species' (override with `.groups` argument)
options(dplyr.summarise.inform=FALSE)

# The total size of all global objects that need to be exported for the future expression for parallel computations
options(future.globals.maxSize=+Inf)

# Default cores for BLAS threading. Currently set to 1 because there does not seem to be a performance gain
# but may be relevant for very large projects.
RhpcBLASctl::blas_set_num_threads(1)

# Use v5 assays in Seurat
options(Seurat.object.assay.version="v5")

# Always call gc() garbage collector when done with a Seurat function
# May make it a bit slower but ensures that unused memory is freed
options(Seurat.memsafe=TRUE)

# Deactivated code block. 
# It tests whether python and modules are available. 
# However, loading python at this point seems to automatically load system libraries that are incompatible with some R function RunUMAP.
# Thus, we deactivate this check and load python only when necessary. I created an issue for later.
#
# Conda environment or python path needed for clustering, umap, other python packages
# Note: maybe we can move to this to a _environment.local file
# conda_env = NULL
# python_path = NULL
# 
# if (!is.null(conda_env)) {
#     reticulate::use_condaenv(conda_env)
# } else if (!is.null(python_path)) {
#     Sys.setenv(RETICULATE_PYTHON=python_path)
# } else {
#     python_path = Sys.getenv("RETICULATE_PYTHON")
#     if (is.null(python_path)) python_path = unname(Sys.which("python"))
#     Sys.setenv(RETICULATE_PYTHON=python_path)
# }
# 
# assertthat::assert_that(reticulate::py_available(initialize = TRUE) && !is.null(reticulate::py_config()), msg="Python3 not available")
# python_modules = c("leidenalg", "anndata", "scipy")
# purrr::walk(python_modules, function(x) {
#   assertthat::assert_that(reticulate::py_module_available(x),
#                           msg=paste0("Python package '", x, "' not available"))
# })

# Buffer for reading large text files
Sys.setenv("VROOM_CONNECTION_SIZE" = 131072 * 2)

# Hook to measure the computation time of a chunk
# Activate with '#| timeit: true'. Deactivate with '#| timeit: null'
knitr::knit_hooks$set(timeit = local({
  now <- NULL
  function(before, options) {
    if (before) {
      # record the current time before each chunk
      now <<- Sys.time()
    } else {
      # calculate the time difference after a chunk
      res <- difftime(Sys.time(), now, units = "secs")
      # return a character string to show the time
      paste("Time for this code chunk to run:", round(res,
        2), "seconds")
    }
  }
}))

# Set seed
options(random_seed=11)
set.seed(getOption("random_seed"))

# Number of barcodes at which to start rasterising plots
options(raster.threshold=100000)

# Default resolution and device when rasterising large plots
options(ggrastr.default.dpi=300)
#options(ggrastr.default.dev="ragg_png") - deactivated because ragg seems to be broken

# Use cairo library for pngs
options(bitmapType='cairo')

# ggrepel: maximum number of overlaps
options(ggrepel.max.overlaps=100)

# Seurat and SeuratObject version
seurat_version = packageVersion("Seurat")
seuratobject_version = packageVersion("SeuratObject")

# Increase timeout to be patient with Ensembl
options(timeout = 30000)

# BPCells does not recognize CsparseMatrix yet. Register coercion from BPCells IterableMatrix to CsparseMatrix
setAs("IterableMatrix", "CsparseMatrix", function(from) {
  as(from, "dgCMatrix")
})

###################
# Colour palettes #
###################

# from https://github.com/scverse/scanpy/blob/master/scanpy/plotting/palettes.py
vega_10_scanpy = c('#1f77b4',
                   '#ff7f0e',
                   '#279e68',
                   '#d62728',
                   '#aa40fc',
                   '#8c564b',
                   '#e377c2',
                   '#7f7f7f',
                   '#b5bd61',
                   '#17becf')

# from https://github.com/scverse/scanpy/blob/master/scanpy/plotting/palettes.py
vega_20_scanpy = c('#1f77b4',
                   '#ff7f0e',
                   '#279e68',
                   '#d62728',
                   '#aa40fc',
                   '#8c564b',
                   '#e377c2',
                   '#b5bd61',
                   '#17becf',
                   '#aec7e8',
                   '#ffbb78',
                   '#98df8a',
                   '#ff9896',
                   '#c5b0d5',
                   '#c49c94',
                   '#f7b6d2',
                   '#dbdb8d',
                   '#9edae5',
                   '#ad494a',
                   '#8c6d31')

# from https://github.com/scverse/scanpy/blob/master/scanpy/plotting/palettes.py
# originally from https://graphicdesign.stackexchange.com/questions/3682/where-can-i-find-a-large-palette-set-of-contrasting-colors-for-coloring-many-d
zeileis_28 = c(
  "#023fa5",
  "#7d87b9",
  "#bec1d4",
  "#d6bcc0",
  "#bb7784",
  "#8e063b",
  "#4a6fe3",
  "#8595e1",
  "#b5bbe3",
  "#e6afb9",
  "#e07b91",
  "#d33f6a",
  "#11c638",
  "#8dd593",
  "#c6dec7",
  "#ead3c6",
  "#f0b98d",
  "#ef9708",
  "#0fcfc0",
  "#9cded6",
  "#d5eae7",
  "#f3e1eb",
  "#f6c4e1",
  "#f79cd4",
  # these last ones were added:
  "#7f7f7f",
  "#c7c7c7",
  "#1CE6FF",
  "#336600")

# from https://github.com/scverse/scanpy/blob/master/scanpy/plotting/palettes.py
# originally from https://godsnotwheregodsnot.blogspot.com/2012/09/color-distribution-methodology.html
godsnot_102 = c(
  # "#000000",  # remove the black, as often, we have black colored annotation
  "#FFFF00",
  "#1CE6FF",
  "#FF34FF",
  "#FF4A46",
  "#008941",
  "#006FA6",
  "#A30059",
  "#FFDBE5",
  "#7A4900",
  "#0000A6",
  "#63FFAC",
  "#B79762",
  "#004D43",
  "#8FB0FF",
  "#997D87",
  "#5A0007",
  "#809693",
  "#6A3A4C",
  "#1B4400",
  "#4FC601",
  "#3B5DFF",
  "#4A3B53",
  "#FF2F80",
  "#61615A",
  "#BA0900",
  "#6B7900",
  "#00C2A0",
  "#FFAA92",
  "#FF90C9",
  "#B903AA",
  "#D16100",
  "#DDEFFF",
  "#000035",
  "#7B4F4B",
  "#A1C299",
  "#300018",
  "#0AA6D8",
  "#013349",
  "#00846F",
  "#372101",
  "#FFB500",
  "#C2FFED",
  "#A079BF",
  "#CC0744",
  "#C0B9B2",
  "#C2FF99",
  "#001E09",
  "#00489C",
  "#6F0062",
  "#0CBD66",
  "#EEC3FF",
  "#456D75",
  "#B77B68",
  "#7A87A1",
  "#788D66",
  "#885578",
  "#FAD09F",
  "#FF8A9A",
  "#D157A0",
  "#BEC459",
  "#456648",
  "#0086ED",
  "#886F4C",
  "#34362D",
  "#B4A8BD",
  "#00A6AA",
  "#452C2C",
  "#636375",
  "#A3C8C9",
  "#FF913F",
  "#938A81",
  "#575329",
  "#00FECF",
  "#B05B6F",
  "#8CD0FF",
  "#3B9700",
  "#04F757",
  "#C8A1A1",
  "#1E6E00",
  "#7900D7",
  "#A77500",
  "#6367A9",
  "#A05837",
  "#6B002C",
  "#772600",
  "#D790FF",
  "#9B9700",
  "#549E79",
  "#FFF69F",
  "#201625",
  "#72418F",
  "#BC23FF",
  "#99ADC0",
  "#3A2465",
  "#922329",
  "#5B4534",
  "#FDE8DC",
  "#404E55",
  "#0089A3",
  "#CB7E98",
  "#A4E804",
  "#324E72")
