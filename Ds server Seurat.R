#' Create Seurat Object on DataSHIELD Server
#' @param counts.name Character. Name of the counts matrix object on the server.
#'   Must be a matrix-like object with features as rows and cells as columns.
#'   Can be a regular matrix or sparse dgCMatrix.
#' @param meta.data.name Character (optional). Name of the metadata data.frame
#'   object on the server. Must have one row per cell with rownames matching
#'   the column names of the counts matrix.
#' @param project.name Character (optional). Project name for the Seurat object.
#'   Default is "DataSHIELD_Project".
#' @param assay.name Character. Name for the assay. Default is "RNA".
#' @param min.cells Integer. Include features detected in at least this many cells.
#'   Default is 3.
#' @param min.features Integer. Include cells where at least this many features
#'   are detected. Default is 200.
#' @param names.field Integer. For the initial identity class, choose field from
#'   cell name. Default is 1.
#' @param names.delim Character. Delimiter for parsing cell names. Default is "_".
#'
#' @return A Seurat object stored on the server
#'
#' The function supports both dense matrices and sparse matrices (dgCMatrix).
#' Sparse matrices are recommended for single-cell data to save memory.
#'
#' @examples
#' \dontrun{
#' # On DataSHIELD server, after assigning count data:
#' # ds.createSeurat('counts_matrix', 'cell_metadata', 'MyProject')
#' }
#'
#' @import Seurat
#' @import SeuratObject
#' @export

ds.createSeuratDS <- function(counts.name,
                              meta.data.name = NULL,
                              project.name = "DataSHIELD_Project",
                              assay.name = "RNA",
                              min.cells = 3,
                              min.features = 200,
                              names.field = 1,
                              names.delim = "_") {

  # Load required packages
  if (!requireNamespace("Seurat", quietly = TRUE)) {
    stop("Seurat package is required but not installed on the server")
  }
  if (!requireNamespace("SeuratObject", quietly = TRUE)) {
    stop("SeuratObject package is required but not installed on the server")
  }

  # Retrieve the counts matrix from the server environment
  if (!exists(counts.name)) {
    stop(paste("Counts object", counts.name, "not found on the server"))
  }
  counts <- get(counts.name)

  # Validate counts object
  if (!is.matrix(counts) && !inherits(counts, "dgCMatrix")) {
    stop("Counts must be a matrix or dgCMatrix (sparse matrix)")
  }

  # Check dimensions
  if (nrow(counts) == 0 || ncol(counts) == 0) {
    stop("Counts matrix cannot have zero rows or columns")
  }

  # Retrieve metadata if provided
  meta.data <- NULL
  if (!is.null(meta.data.name)) {
    if (!exists(meta.data.name)) {
      stop(paste("Metadata object", meta.data.name, "not found on the server"))
    }
    meta.data <- get(meta.data.name)

    # Validate metadata
    if (!is.data.frame(meta.data)) {
      stop("Metadata must be a data.frame")
    }

    # Check that metadata rows match counts columns
    if (nrow(meta.data) != ncol(counts)) {
      stop(paste("Metadata must have", ncol(counts), "rows to match counts columns"))
    }

    # Check that rownames match if both exist
    if (!is.null(rownames(meta.data)) && !is.null(colnames(counts))) {
      if (!all(rownames(meta.data) == colnames(counts))) {
        warning("Metadata rownames do not match counts column names. Proceeding with caution.")
      }
    }
  }

  # Create the Seurat object
  tryCatch({
    seurat_obj <- Seurat::CreateSeuratObject(
      counts = counts,
      project = project.name,
      assay = assay.name,
      min.cells = min.cells,
      min.features = min.features,
      names.field = names.field,
      names.delim = names.delim,
      meta.data = meta.data
    )

    # Return success message with non-disclosive summary
    return(list(
      status = "success",
      message = "Seurat object created successfully",
      n_features = nrow(seurat_obj),
      n_cells = ncol(seurat_obj),
      assay_name = assay.name,
      project_name = project.name,
      object = seurat_obj  # The actual object stays on the server
    ))

  }, error = function(e) {
    return(list(
      status = "error",
      message = paste("Error creating Seurat object:", e$message)
    ))
  })
}


#' Get Non-Disclosive Summary Statistics from Seurat Object
#'
#' This server-side function returns only non-disclosive summary statistics
#' from a Seurat object, in accordance with DataSHIELD principles.
#'
#' @param seurat.name Character. Name of the Seurat object on the server.
#'
#' @return A list of non-disclosive summary statistics
#' @export

ds.getSeuratSummaryDS <- function(seurat.name) {

  # Retrieve the Seurat object
  if (!exists(seurat.name)) {
    stop(paste("Seurat object", seurat.name, "not found on the server"))
  }
  seurat_obj <- get(seurat.name)

  # Validate it's a Seurat object
  if (!inherits(seurat_obj, "Seurat")) {
    stop("Object is not a Seurat object")
  }

  # Return non-disclosive summary statistics only
  summary_stats <- list(
    n_cells = ncol(seurat_obj),
    n_features = nrow(seurat_obj),
    project_name = Seurat::Project(seurat_obj),
    assay_names = names(seurat_obj@assays),
    default_assay = Seurat::DefaultAssay(seurat_obj),
    metadata_columns = colnames(seurat_obj@meta.data),
    n_metadata_columns = ncol(seurat_obj@meta.data),
    reductions = names(seurat_obj@reductions),
    graphs = names(seurat_obj@graphs),
    # Summary statistics (not individual values)
    total_counts_summary = summary(colSums(Seurat::GetAssayData(seurat_obj, slot = "counts"))),
    n_features_summary = summary(colSums(Seurat::GetAssayData(seurat_obj, slot = "counts") > 0))
  )

  return(summary_stats)
}


#' Normalize Seurat Object on Server
#'
#' Server-side function to normalize data in a Seurat object
#'
#' @param seurat.name Character. Name of the Seurat object on the server.
#' @param normalization.method Character. Method for normalization.
#'   Default is "LogNormalize".
#' @param scale.factor Numeric. Scale factor for normalization. Default is 10000.
#' @param margin Integer. Margin to normalize over (1 for rows, 2 for columns).
#'   Default is 2.
#'
#' @return Updated Seurat object with normalized data
#' @export

ds.normalizeSeuratDS <- function(seurat.name,
                                 normalization.method = "LogNormalize",
                                 scale.factor = 10000,
                                 margin = 2) {

  # Retrieve the Seurat object
  if (!exists(seurat.name)) {
    stop(paste("Seurat object", seurat.name, "not found on the server"))
  }
  seurat_obj <- get(seurat.name)

  # Validate it's a Seurat object
  if (!inherits(seurat_obj, "Seurat")) {
    stop("Object is not a Seurat object")
  }

  # Normalize the data
  tryCatch({
    seurat_obj <- Seurat::NormalizeData(
      seurat_obj,
      normalization.method = normalization.method,
      scale.factor = scale.factor,
      margin = margin
    )

    # Update the object in the server environment
    assign(seurat.name, seurat_obj, envir = parent.frame())

    return(list(
      status = "success",
      message = "Data normalized successfully",
      method = normalization.method
    ))

  }, error = function(e) {
    return(list(
      status = "error",
      message = paste("Error normalizing data:", e$message)
    ))
  })
}

