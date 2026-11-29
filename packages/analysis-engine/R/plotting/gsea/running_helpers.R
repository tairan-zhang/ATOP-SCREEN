# Helpers shared by the ATOP GSEA running-plot pipeline.

resolve_gsea_pathway_colours_atop <- function(colours, selected, direction, palette) {
    count <- length(selected)
    colours <- rep_len(as.character(colours), max(selected))[selected]
    valid <- grepl("^#[0-9A-Fa-f]{6}$", colours)
    if (all(valid)) return(colours)

    defaults <- if (count == 1L) {
        palette[[if (direction == "negative") "depletion" else "enrichment"]]
    } else {
        grDevices::colorRampPalette(palette[c("enrichment", "lightEnrichment", "lightDepletion", "depletion")])(count)
    }
    colours[!valid] <- defaults[!valid]
    colours
}

gsea_pathway_labels_atop <- function(rows) {
    ids <- as.character(rows$ID)
    names_to_display <- as.character(rows$OriginalDescription %||% ids)
    missing <- is.na(names_to_display) | !nzchar(names_to_display)
    names_to_display[missing] <- ids[missing]
    labels <- gsub("_", " ", toupper(gsub("\n", " ", names_to_display)), fixed = TRUE)
    comparable <- stringr::str_squish(labels)
    ambiguous <- duplicated(comparable) | duplicated(comparable, fromLast = TRUE)
    labels[ambiguous] <- ids[ambiguous]
    stats::setNames(labels, ids)
}

format_gsea_p_atop <- function(x) {
    if (!is.finite(x)) return("NA")
    if (x < 0.001) return("<0.001")
    formatC(x, digits = 3, format = "fg")
}

gsea_pathway_rows_atop <- function(gsea_object, pathway_ids) {
    rows <- as.data.frame(gsea_object@result, stringsAsFactors = FALSE)
    rows[match(pathway_ids, rows$ID), , drop = FALSE]
}

gsea_available_pathways_atop <- function(gsea_object) {
    if (!inherits(gsea_object, "gseaResult")) return(character())
    intersect(as.character(gsea_object@result$ID), names(gsea_object@geneSets))
}

gsea_core_genes_atop <- function(result_rows) {
    if (!"core_enrichment" %in% names(result_rows)) return(rep(list(character()), nrow(result_rows)))
    lapply(strsplit(as.character(result_rows$core_enrichment), "/", fixed = TRUE), function(genes) {
        unique(genes[!is.na(genes) & nzchar(genes)])
    })
}

gsea_pathway_highlights_atop <- function(gsea_object) {
    ids <- gsea_available_pathways_atop(gsea_object)
    if (!length(ids)) return(list())
    genes <- gsea_core_genes_atop(gsea_pathway_rows_atop(gsea_object, ids))
    Map(function(id, core) list(pathwayId = id, genes = I(core)), ids, genes, USE.NAMES = FALSE)
}

resolve_gsea_highlighted_genes_atop <- function(gsea_object, pathway_ids, highlighted_genes = NULL) {
    requested <- unique(trimws(as.character(highlighted_genes %||% character())))
    requested <- requested[!is.na(requested) & nzchar(requested)]
    if (length(requested) == 0L) return(NULL)

    result_rows <- gsea_pathway_rows_atop(gsea_object, pathway_ids)
    pathway_genes <- unique(unlist(gsea_core_genes_atop(result_rows), use.names = FALSE))
    missing_genes <- setdiff(requested, pathway_genes)
    if (length(missing_genes) == length(requested)) {
        stop(
            "None of the specified highlight genes are present in the selected pathway(s): ",
            paste(requested, collapse = ", "), ".",
            call. = FALSE
        )
    }
    if (length(missing_genes) > 0L) {
        warning(
            "Ignored highlight genes not present in the selected pathway(s): ",
            paste(missing_genes, collapse = ", "), ".",
            call. = FALSE
        )
    }
    intersect(requested, pathway_genes)
}
