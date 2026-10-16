#' Compute Codon Usage from mRNA Gene Expression Data
#' @description
#' Estimates \strong{codon usage profiles} based on gene-level mRNA expression
#' data. It optionally accepts pre-computed codon frequency tables or uses
#' internally generated default tables when not provided. When enabled, it can
#' evaluate the correlation between background codon composition and observed
#' mean codon usage.
#'
#' @param object A \code{\link[MultiAssayExperiment]{MultiAssayExperiment}}
#'     containing a mRNA assay.
#' @param codon_freq Optional; a user-provided codon frequency-per-gene table.
#'     If necessary, it can be computed using \code{\link{getCodonFreq}}.
#' @param species Optional; either \code{"hg38"} (human) or \code{"mm39"}
#'     (mouse) to load the default settings. Required if \code{codon_freq} is
#'     not provided.
#' @param reduce Numeric; a scaling factor used to normalize large expression
#'     values that exceed R's handling capacity. Defaults to 100.
#' @param additional_metrics Logical; if \code{TRUE}, computes: (i) codon
#'     exonic
#'     background, (ii) mean codon usage, and (iii) correlation between the
#'     previous metrics. Defaults to \code{TRUE}.
#' @param corr_method A correlation method accepted by \code{\link{cor}}.
#'     Required if \code{additional_metrics} is \code{TRUE}. Defaults to
#'     \code{"spearman"}.
#' @param overwrite Logical; if \code{TRUE}, overwrites any existing assay and
#'     metadata in the \code{object}. Defaults to \code{FALSE}.
#'
#' @return An updated \code{\link[MultiAssayExperiment]{MultiAssayExperiment}}
#'     containing a new layer of information in the \code{assays}
#'     representing the \code{"CodonUsage"}. Additional computations will be
#'     stored in the \code{param} slot as \code{"CodonUsage_AdditionalMetrics"}.
#' @export
#'
#' @examples
#' data("default_tTEscanR_mRNA_data", package = "tTEscanR")
#' data("default_tTEscanR_metadata", package = "tTEscanR")
#'
#' tTEscanR_obj <- createObject(
#'     counts = default_tTEscanR_mRNA_data,
#'     assay = "mRNA",
#'     meta_data = default_tTEscanR_metadata,
#'     sample_id = "conditions",
#'     params = list("CorrectionFactor" = "tissue")
#' )
#' tTEscanR_obj <- computeCodonUsage(
#'     object = tTEscanR_obj, species = "hg38",
#'     additional_metrics = FALSE, reduce = 1000
#' )
computeCodonUsage <- function(
    object, codon_freq = NULL, species = NULL, additional_metrics = TRUE,
    reduce = 100, corr_method = "spearman", overwrite = FALSE
) {
    get_data <- generalChecksUsage(
        step = "codon", section = "mRNA", object = object,
        codon_freq = codon_freq, species = species
    )
    data <- get_data$mRNA
    codon_freq <- get_data$codon_freq
    messagetTEscanR(
        "1 . COMPLETED\n",
        "2 . Retrieving common mRNAs (mRNA and codon frequency data)."
    )
    common <- intersect(colnames(codon_freq), rownames(data))
    if (length(common) == 0) stop("No common mRNAs in mRNA & codon frequency.")
    messagetTEscanR(
        "2 . COMPLETED\n", "3 . Computing the codon usage matrix.\n",
        "- Filtering the datasets based on the common mRNAs."
    )
    filt_codon_freq <- as.matrix(codon_freq[, common, drop = FALSE])
    codon_usage <- filt_codon_freq %*% as.matrix(data[common, , drop = FALSE])
    checkDataFrame(data = as.matrix(codon_usage))
    codon_usage <- checkIntegerLength(data = codon_usage, reduce = reduce)
    messagetTEscanR("3 . COMPLETED")
    count <- 4
    if (isTRUE(additional_metrics)) {
        object <- getAdditionalMetrics(
            object = object, overwrite = overwrite, codon_usage = codon_usage,
            codon_freq = filt_codon_freq, corr = corr_method
        )
        count <- 5
    }
    messagetTEscanR(count, ". Updating the tTEscanR object.")
    object <- updateObject(
        object = object, counts = codon_usage, assay = "CodonUsage",
        params = list("mRNAsInCommon" = common), overwrite = overwrite
    )
    messagetTEscanR(
        count, ". COMPLETED\n",
        "--- The codon usage has been successfully computed ---\n"
    )
    return(object)
}

getAdditionalMetrics <- function(
    object, overwrite, codon_usage, codon_freq, corr
) {
    ## Check the correction factor
    checkParamPresent(object = object, param_name = "CorrectionFactor")
    batch <- S4Vectors::metadata(object)[["CorrectionFactor"]]

    ## Check the metadata in the object
    meta <- MultiAssayExperiment::colData(object)
    if (S4Vectors::isEmpty(meta)) {
        stop("The 'object' does not contain metadata.")
    }
    checkDataFrame(data = meta)

    if (!(batch %in% colnames(meta))) {
        stop("The correction factor was not found in the metadata.")
    }
    messagetTEscanR(
        "- The metadata and correction factor have",
        " been properly loaded.\n", "4 . Computing the additional metrics."
    )

    additional_metrics <- computeMetricsCodonUsage(
        codon_usage = codon_usage, codon_freq = codon_freq, metadata = meta,
        corr_method = corr, batch = batch
    )
    messagetTEscanR(
        "- Adding the CodonUsage_AdditionalMetrics to the ",
        "meta.data of the tTEscanR object meta.data."
    )
    object <- updateObject(
        object = object,
        params = list("CodonUsage_AdditionalMetrics" = additional_metrics),
        overwrite = overwrite
    )
    messagetTEscanR("4 . COMPLETED")
    return(object)
}

#' Compute Anticodon Usage from tRNA Gene Expression Data
#' @description
#' Calculates \strong{anticodon usage profiles} from tRNA gene
#' abundance data. It summarizes the abundance of tRNAs by their anticodon
#' identity, which can be used to estimate the tRNA supply landscape. The tRNA
#' gene names need to be properly annotated for proper recognition.
#'
#' @param object A \code{\link[MultiAssayExperiment]{MultiAssayExperiment}}
#'     containing a tRNA assay.
#' @param overwrite Logical; if \code{TRUE}, overwrites any existing assay and
#'     metadata in the \code{object}. Defaults to \code{FALSE}.
#'
#' @return An updated \code{\link[MultiAssayExperiment]{MultiAssayExperiment}}
#'     containing a new layer of information in the \code{assays}
#'     representing the \code{"AnticodonUsage"}.
#' @export
#'
#' @examples
#' data("default_tTEscanR_tRNA_data", package = "tTEscanR")
#'
#' tTEscanR_obj <- createObject(
#'     counts = default_tTEscanR_tRNA_data,
#'     assay = "tRNA"
#' )
#' tTEscanR_obj <- computeAnticodonUsage(object = tTEscanR_obj)
computeAnticodonUsage <- function(object, overwrite = FALSE) {
    extract_tRNA_data <- generalChecksUsage(
        step = "anticodon", section = "tRNA", object = object
    )
    tRNA_data <- extract_tRNA_data$tRNA_data
    tRNA_genes <- extract_tRNA_data$tRNA_genes
    messagetTEscanR(
        "1 . COMPLETED\n",
        "2 . Extracting the anticodons of each tRNA gene."
    )
    anticodons <- sub("^[^-]+-[^-]+-([^-]+).*", "\\1", tRNA_genes)
    unique_anticodons <- sort(unique(anticodons))
    messagetTEscanR(
        "2 . COMPLETED\n",
        "3 . Pooling the counts from each tRNA gene with common anticodons."
    )
    ## Initialize mapping matrix
    map_factor <- factor(anticodons, levels = unique_anticodons)
    i_indices <- as.integer(map_factor) # Row positions (anticodons)
    j_indices <- seq_along(anticodons) # Column positions (tRNA genes)
    M <- Matrix::sparseMatrix(
        i = i_indices, j = j_indices,
        x = 1,
        dims = c(length(unique_anticodons), length(anticodons)),
        dimnames = list(unique_anticodons, colnames(tRNA_genes))
    )
    ## Multiply tRNA with same anticodon, anticodons x conditions
    anticodon_usage <- as.matrix(M %*% tRNA_data)
    checkDataFrame(data = anticodon_usage)
    messagetTEscanR("3 . COMPLETED\n", "4 . Updating the tTEscanR object.")
    object <- updateObject(
        object = object, counts = anticodon_usage, assay = "AnticodonUsage",
        params = list("tRNAsAnticodons" = anticodons), overwrite = overwrite
    )
    messagetTEscanR(
        "4 . COMPLETED\n --- The anticodon usage has been successfully ",
        "computed ---\n"
    )
    return(object)
}

generalChecksUsage <- function(
    step, section, object, codon_freq = NULL, species = NULL
) {
    messagetTEscanR(
        "\n--- Computation of the ", step, " usage ---",
        "\n1 . Checking the format of the input data."
    )
    checkObject(object = object)

    ## Check that the data is in object with proper format
    checkAssayPresent(object = object, assay_name = section)
    data <- SummarizedExperiment::assay(object, section)

    if (step == "anticodon") {
        data <- as.matrix(data)
        tRNA_genes <- rownames(data)
        checkNamestRNA(gene_names = tRNA_genes)
    }
    checkDataFrame(data = data)
    messagetTEscanR("- The ", section, " assay has been properly loaded.")

    if (step == "codon") {
        codon_freq <- generalChecksCodonUsage(
            data = data, codon_freq = codon_freq, species = species
        )
    }
    if (step == "codon") {
        messagetTEscanR("- The codon frequency table has been properly loaded.")
        return(list(mRNA = data, codon_freq = codon_freq))
    }

    if (step == "anticodon") {
        messagetTEscanR("- The tRNA genes with a suitable format.")
        return(list(tRNA_data = data, tRNA_genes = tRNA_genes))
    }
}

generalChecksCodonUsage <- function(data, codon_freq, species) {
    ## Loading codon_freq & check consistency with mRNA_data
    if (!is.null(codon_freq)) {
        is_tabular <- isTableLike(codon_freq)
        if (!is_tabular) {
            stop(
                "Wrong 'codon_freq' format.\n Supported formats: dgCMatrix, ",
                "data.frame, matrix"
            )
        }
    }

    codon_freq_table <- consistencyWithCodonFreq(
        data = data, codon_freq = codon_freq, species = species
    )

    return(codon_freq_table)
}
