# Input contracts for the ATOP workflow. Keeping these checks outside the
# workflow makes new front ends and batch callers share identical semantics.

atop_is_column_name <- function(value) is.character(value) && length(value) == 1L && !is.na(value) && nzchar(value)

atop_scalar <- function(value, label, minimum, integer = FALSE,
                        maximum = if (integer) .Machine$integer.max else Inf,
                        exclusive_min = FALSE, required = TRUE) {
    value <- tryCatch(suppressWarnings(as.numeric(value)), error = function(e) numeric())
    if (length(value) == 1L && is.finite(value) && value >= minimum && value <= maximum &&
        (!exclusive_min || value > minimum) && (!integer || value == floor(value))) {
        return(if (integer) as.integer(value) else value)
    }
    if (!required) return(NULL)
    kind <- if (integer) "an integer" else "a number"
    range <- if (is.finite(maximum)) paste("between", minimum, "and", maximum) else {
        paste(if (exclusive_min) "greater than" else "greater than or equal to", minimum)
    }
    stop(label, " must be ", kind, " ", range, ".", call. = FALSE)
}

atop_replicate_columns <- function(columns, label, available_columns) {
    columns <- as.character(columns %||% character())
    if (anyNA(columns) || any(!nzchar(trimws(columns)))) stop(label, " has an empty sample selection.", call. = FALSE)
    if (length(columns) == 0L) stop(label, " replicate columns are required.", call. = FALSE)
    duplicated_columns <- unique(columns[duplicated(columns)])
    if (length(duplicated_columns) > 0L) stop(label, " repeats columns: ", paste(duplicated_columns, collapse = ", "), call. = FALSE)
    missing <- setdiff(columns, available_columns)
    if (length(missing) > 0L) stop(label, " contains unknown columns: ", paste(missing, collapse = ", "), call. = FALSE)
    columns
}

atop_validate_request <- function(raw_data_df, gRNA_col, gene_col, sequence_col,
                                  condition1_replicate_cols, condition2_replicate_cols,
                                  N_perm, pseudo_count_lfc, min_sgrna_threshold,
                                  user_engine_choice, skip_normalization,
                                  diff_score_col1, diff_score_col2, initial_progress_value_abs,
                                  comparison_mode, permutation_seed,
                                  ncs_delta0, ncs_delta1, ncs_delta2, ncs_threshold) {
    if (!is.data.frame(raw_data_df)) stop("Input data must be a data frame.", call. = FALSE)
    headers <- names(raw_data_df)
    if (!atop_is_column_name(gRNA_col) || !atop_is_column_name(gene_col) ||
        !all(c(gRNA_col, gene_col) %in% headers)) {
        stop("A valid sgRNA and gene column must be selected.", call. = FALSE)
    }
    if (!atop_is_column_name(sequence_col)) sequence_col <- NULL
    if (!is.null(sequence_col) && !sequence_col %in% headers) stop("The selected sequence column is not present in the input data.", call. = FALSE)
    identifiers <- c(gRNA_col, gene_col, sequence_col)
    if (anyDuplicated(identifiers)) stop("Select different columns for guide, gene and sequence identifiers.", call. = FALSE)
    skip_normalization <- isTRUE(skip_normalization)
    requested_mode <- match.arg(comparison_mode, c("auto", "paired", "shared_baseline", "group_means"))
    mode <- requested_mode
    if (skip_normalization) {
        mode <- "precomputed"
        if (!atop_is_column_name(diff_score_col1) || !atop_is_column_name(diff_score_col2)) stop("Skip-normalization mode requires two differential-score columns.", call. = FALSE)
        measurements <- c(diff_score_col1, diff_score_col2)
        if (anyDuplicated(measurements)) stop("Select two different differential-score columns.", call. = FALSE)
        unknown <- setdiff(measurements, headers)
        if (length(unknown) > 0L) stop("Differential-score columns are missing: ", paste(unknown, collapse = ", "), call. = FALSE)
        condition1_replicate_cols <- character()
        condition2_replicate_cols <- character()
    } else {
        condition1_replicate_cols <- atop_replicate_columns(condition1_replicate_cols, "Condition", headers)
        condition2_replicate_cols <- atop_replicate_columns(condition2_replicate_cols, "Control", headers)
        measurements <- c(condition1_replicate_cols, condition2_replicate_cols)
        endpoints <- length(condition1_replicate_cols)
        baselines <- length(condition2_replicate_cols)
        if (mode == "auto") mode <- if (endpoints == baselines) "paired" else if (baselines == 1L) "shared_baseline" else "group_means"
        if (mode == "paired" && endpoints != baselines) stop("Paired LFC requires equally sized groups.")
        if (mode == "shared_baseline" && baselines != 1L) stop("Shared baseline requires one baseline sample.")
        overlap <- intersect(condition1_replicate_cols, condition2_replicate_cols)
        if (length(overlap) > 0L) stop("Condition and control cannot reuse count columns: ", paste(overlap, collapse = ", "), call. = FALSE)
    }
    identifier_measurements <- intersect(identifiers, measurements)
    if (length(identifier_measurements)) {
        stop("Identifier columns cannot be used as measurements: ", paste(identifier_measurements, collapse = ", "), call. = FALSE)
    }
    ambiguous <- intersect(c(identifiers, measurements), headers[duplicated(headers)])
    if (length(ambiguous)) stop("Selected column names must be unique in the matrix: ", paste(ambiguous, collapse = ", "), call. = FALSE)
    ncs_enabled <- mode %in% c("paired", "shared_baseline")
    if (!is.numeric(permutation_seed)) permutation_seed <- NA_real_
    list(
        comparison_mode = mode,
        comparison_mode_requested = requested_mode,
        ncs_enabled = ncs_enabled,
        ncs_delta0 = atop_scalar(ncs_delta0, "NCS direction dead zone", 0, required = ncs_enabled),
        ncs_delta1 = atop_scalar(ncs_delta1, "NCS magnitude scale", 0, exclusive_min = TRUE, required = ncs_enabled),
        ncs_delta2 = atop_scalar(ncs_delta2, "NCS stability scale", 0, exclusive_min = TRUE, required = ncs_enabled),
        ncs_threshold = if (ncs_enabled) atop_scalar(ncs_threshold, "NCS cutoff", 0, maximum = 1) else 0,
        gRNA_col = gRNA_col, gene_col = gene_col, sequence_col = sequence_col,
        condition1_replicate_cols = condition1_replicate_cols, condition2_replicate_cols = condition2_replicate_cols,
        permutation_seed = atop_scalar(permutation_seed, "Permutation seed", 0, TRUE),
        N_perm = atop_scalar(N_perm, "Number of permutations", 0, TRUE),
        pseudo_count_lfc = atop_scalar(pseudo_count_lfc, "LFC pseudo-count", 0),
        min_sgrna_threshold = atop_scalar(min_sgrna_threshold, "Minimum sgRNA count per gene", 1, TRUE),
        user_engine_choice = if (identical(user_engine_choice, "r_parallel")) "r_parallel" else "cpp",
        skip_normalization = skip_normalization, diff_score_col1 = diff_score_col1, diff_score_col2 = diff_score_col2,
        initial_progress_value_abs = atop_scalar(initial_progress_value_abs, "Initial progress value", 0)
    )
}
