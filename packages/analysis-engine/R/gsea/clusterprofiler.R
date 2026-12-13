























gsea_numeric <- function(value, label, minimum, maximum, integer = FALSE) {
    value <- if (is.numeric(value) || is.character(value)) suppressWarnings(as.numeric(value)) else numeric()
    if (length(value) != 1L || !is.finite(value) || value < minimum || value > maximum ||
        (integer && value != floor(value))) {
        stop(label, " must be ", if (integer) "an integer" else "a number",
             " between ", minimum, " and ", maximum, ".", call. = FALSE)
    }
    if (integer) as.integer(value) else value
}

gsea_run_parameters <- function(clp_n_permutations, clp_pvalue_cutoff, clp_min_gene_set_size,
                                max_gene_set_size, clp_seed_logical, clp_by, permutation_seed) {
    method <- if (identical(clp_by, "permute")) "permute" else "multilevel"
    max_integer <- .Machine$integer.max
    if (method == "permute") {
        clp_n_permutations <- gsea_numeric(clp_n_permutations, "GSEA permutation count", 1L, max_integer, TRUE)
    }
    if (!is.null(clp_pvalue_cutoff)) {
        clp_pvalue_cutoff <- gsea_numeric(clp_pvalue_cutoff, "GSEA P-value cutoff", 0, 1)
    }
    minimum <- gsea_numeric(clp_min_gene_set_size, "Minimum gene-set size", 1L, max_integer, TRUE)
    maximum <- if (identical(max_gene_set_size, Inf)) Inf else {
        gsea_numeric(max_gene_set_size, "Maximum gene-set size", 1L, max_integer, TRUE)
    }
    if (minimum > maximum) stop("Minimum gene-set size cannot exceed the maximum.", call. = FALSE)
    seed <- gsea_numeric(permutation_seed, "GSEA permutation seed", 0L, max_integer, TRUE)
    seed_enabled <- isTRUE(clp_seed_logical)
    list(
        clp_n_permutations = clp_n_permutations, clp_pvalue_cutoff = clp_pvalue_cutoff,
        clp_min_gene_set_size = minimum, max_gene_set_size = maximum, clp_seed_logical = seed_enabled,
        clp_by = clp_by, permutation_seed = seed, method_used = method,
        permutation_count_used = if (method == "permute") clp_n_permutations else NULL,
        multilevel_simple_permutations = if (method == "multilevel") {
            eval(formals(enrichit::gsea)[["nPermSimple"]], envir = environment(enrichit::gsea))
        } else NULL,
        permutation_seed_used = if (seed_enabled) seed else NULL
    )
}

prepare_ranked_gene_list_gsea <- function(df, score_column, gene_id_col) {

    df_filtered <- df[!is.na(df[[score_column]]) & !is.na(df[[gene_id_col]]), ]
    if (nrow(df_filtered) == 0) {
        return(NULL)
    }


    if (any(duplicated(df_filtered[[gene_id_col]]))) {
        df_filtered <- df_filtered %>%
            group_by(!!sym(gene_id_col)) %>%
            slice_max(order_by = abs(!!sym(score_column)), n = 1, with_ties = FALSE) %>%
            ungroup()
    }


    gene_list_vector <- df_filtered[[score_column]]
    names(gene_list_vector) <- df_filtered[[gene_id_col]]


    gene_list_vector <- gene_list_vector[!is.na(names(gene_list_vector)) & !is.na(gene_list_vector)]

    if (length(gene_list_vector) == 0) {
        return(NULL)
    }



    sorted_gene_list <- sort(gene_list_vector, decreasing = TRUE)

    return(sorted_gene_list)
}

perform_gsea_analysis_clusterprofiler <- function(gene_summary_df,
                                                  gmt_file_path,
                                                  gene_id_column,
                                                  clp_n_permutations = 100000,
                                                  clp_pvalue_cutoff = 1,
                                                  clp_min_gene_set_size = 15,
                                                  max_gene_set_size = 500,
                                                  clp_seed_logical = TRUE,
                                                  clp_by = "permute",
                                                  progress_callback = NULL, permutation_seed = 123L) {
    params <- gsea_run_parameters(
        clp_n_permutations, clp_pvalue_cutoff, clp_min_gene_set_size, max_gene_set_size,
        clp_seed_logical, clp_by, permutation_seed
    )
    report_progress <- function(message) {
        if (is.function(progress_callback)) {
            progress_callback(message)
        } else {
            cat(message, "\n")
        }
        invisible(NULL)
    }

    report_progress("Starting GSEA analysis...")
    report_progress("Reading GMT file...")
    term2gene_df <- tryCatch(
        {
            clusterProfiler::read.gmt(gmt_file_path)
        },
        error = function(e) stop(paste("Error reading GMT file:", e$message))
    )


    if (!gene_id_column %in% names(gene_summary_df)) stop(paste("Gene ID column '", gene_id_column, "' not found in gene summary."))
    if (!"GenePositiveScore" %in% names(gene_summary_df)) stop("'GenePositiveScore' not found in gene summary.")
    if (!"GeneNegativeScore" %in% names(gene_summary_df)) stop("'GeneNegativeScore' not found in gene summary.")


    report_progress("Preparing gene lists for GSEA analysis...")



    gene_list_positive <- prepare_ranked_gene_list_gsea(gene_summary_df, "GenePositiveScore", gene_id_column)



    gene_list_negative <- prepare_ranked_gene_list_gsea(gene_summary_df, "GeneNegativeScore", gene_id_column)

    run_single_gsea <- function(gene_list, term2gene, score_type_label) {
        report_progress(paste("Performing GSEA for:", score_type_label))
        if (!length(gene_list)) return(list(table = data.frame(), object = NULL))
        if (!is.null(params$permutation_seed_used)) set.seed(params$permutation_seed_used)
        gsea_s4_result <- tryCatch(
            clusterProfiler::GSEA(
                geneList = gene_list,
                TERM2GENE = term2gene,
                minGSSize = params$clp_min_gene_set_size,
                maxGSSize = params$max_gene_set_size,
                pvalueCutoff = params$clp_pvalue_cutoff,
                nPerm = params$clp_n_permutations,
                method = params$method_used,
                verbose = FALSE
            ),
            error = function(e) stop("GSEA failed: ", conditionMessage(e), call. = FALSE)
        )
        report_progress(paste("GSEA for", score_type_label, "completed."))
        table <- as.data.frame(gsea_s4_result)
        if (!nrow(table)) return(list(table = data.frame(), object = NULL))
        list(table = table, object = gsea_s4_result)
    }


    results_positive <- run_single_gsea(gene_list_positive, term2gene_df, "GenePositiveScore")


    results_negative <- run_single_gsea(gene_list_negative, term2gene_df, "GeneNegativeScore")

    report_progress("GSEA analysis function completed.")

    return(list(
        gsea_results_positive_df = results_positive$table,
        gsea_results_negative_df = results_negative$table,
        gsea_object_positive = results_positive$object,
        gsea_object_negative = results_negative$object,
        gene_list_positive = gene_list_positive,
        gene_list_negative = gene_list_negative,
        parameters = params
    ))
}
