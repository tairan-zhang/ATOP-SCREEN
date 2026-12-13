






















geomean_custom_for_gsea <- function(x, na.rm = TRUE) {
    if (all(is.na(x))) {
        return(NA_real_)
    }
    valid_x <- x[x > 0 & !is.na(x) & is.finite(x)]
    if (length(valid_x) == 0) {
        return(NA_real_)
    }
    exp(mean(log(valid_x), na.rm = na.rm))
}

#' Run the canonical ATOP analysis workflow.
#'
#' This is intentionally an orchestration function: domain logic lives in
#' validation.R, preprocessing.R, scoring.R and statistics.R.
perform_crispr_screen_analysis <- function(raw_data_df,
                                           gRNA_col = "gRNA",
                                           gene_col = "Gene",
                                           sequence_col = NULL,
                                           condition1_replicate_cols,
                                           condition2_replicate_cols,
                                           N_perm = 100000,
                                           pseudo_count_lfc = 1.0,
                                           min_sgrna_threshold = 0,
                                           user_engine_choice = "cpp",
                                           skip_normalization = FALSE,
                                           diff_score_col1 = NULL,
                                           diff_score_col2 = NULL,
                                           progress_callback = NULL,
                                           initial_progress_value_abs = 0,
                                           ncs_delta0 = 0.1, ncs_delta1 = 0.3,
                                           ncs_delta2 = 0.2, ncs_threshold = 0,
                                           comparison_mode = "auto", permutation_seed = 42L) {
    params <- atop_validate_request(
        raw_data_df, gRNA_col, gene_col, sequence_col, condition1_replicate_cols,
        condition2_replicate_cols, N_perm, pseudo_count_lfc, min_sgrna_threshold,
        user_engine_choice, skip_normalization, diff_score_col1, diff_score_col2,
        initial_progress_value_abs, comparison_mode, permutation_seed,
        ncs_delta0, ncs_delta1, ncs_delta2, ncs_threshold
    )
    params$top_n_fraction <- atop_top_n$fraction
    params$top_n_rule <- atop_top_n$rule
    params$top_n_ratio <- atop_top_n$ratio
    progress <- atop_progress_reporter(progress_callback)
    progress("Preparing ATOP input data.")
    prepared <- atop_prepare_input(raw_data_df, params, progress)
    cpp_requested <- identical(params$user_engine_choice, "cpp")
    cpp_load_error <- NULL
    if (cpp_requested && params$ncs_enabled) {
        cpp_load_error <- tryCatch({
            initialize_cpp_engine()
            NULL
        }, error = conditionMessage)
    }
    use_native_ncs <- cpp_requested && is.null(cpp_load_error) && params$ncs_enabled
    params$ncs_engine_used <- if (!params$ncs_enabled) "skipped" else if (use_native_ncs) "C++17" else "R"
    if (params$ncs_enabled && !is.null(cpp_load_error)) {
        progress("C++ NCS unavailable. Using R.")
    }
    guide_scores <- atop_score_guides(prepared, params, progress, use_native_ncs)
    filtered <- atop_filter_ncs(guide_scores$ranked, params)
    progress("Calculating adaptive Top-N gene scores.")
    gene_summary <- atop_score_genes(filtered$ranked, prepared$guide_counts, params$gene_col, params$min_sgrna_threshold)
    eligible <- filtered$ranked[[params$gene_col]] %in% gene_summary[[params$gene_col]]
    gene_summary <- atop_attach_permutation_pvalues(
        filtered$ranked[eligible, , drop = FALSE], gene_summary, params, progress, cpp_load_error
    )
    params$permutation_engine_used <- attr(gene_summary, "permutation_engine") %||% "skipped"
    params$cpp_fallback_reason <- cpp_load_error %||% attr(gene_summary, "cpp_fallback_reason")
    gene_summary <- atop_apply_bh_correction(gene_summary)
    progress("ATOP analysis completed.")
    list(
        processed_sg_data = filtered$ranked,
        ncs_excluded = filtered$excluded,
        sg_ncs_filter_qc = filtered$qc,
        gene_summary_data = gene_summary,
        normalized_counts = guide_scores$normalized,
        filtered_genes_sgrna_data = prepared$removed,
        params = params
    )
}
