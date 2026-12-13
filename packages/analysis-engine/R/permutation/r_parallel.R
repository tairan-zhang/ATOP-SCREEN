perform_permutation <- function(
    sgrna_info_dt,
    gene_summary_dt,
    gene_col,
    N_perm = 100000,
    n_cores = NULL,
    progress_callback = NULL,
    seed = 42L) {

    if (is.null(n_cores)) {
        n_cores <- min(parallel::detectCores() - 1, 8)
        n_cores <- max(n_cores, 1)
    }

    if (!is.null(progress_callback)) {
        progress_callback(paste("Using", n_cores, "CPU cores for parallel calculation"))
    }

    if (!inherits(sgrna_info_dt, "data.table")) {
        sgrna_info_dt <- data.table::as.data.table(sgrna_info_dt)
    }
    if (!inherits(gene_summary_dt, "data.table")) {
        gene_summary_dt <- data.table::as.data.table(gene_summary_dt)
    }

    genes <- gene_summary_dt[[gene_col]]
    unique_genes <- unique(genes[!is.na(genes)])
    n_genes <- length(unique_genes)
    if (n_genes == 0) {
        if (!is.null(progress_callback)) {
            progress_callback("No valid genes for permutation test")
        }
        return(list(
            P_positive = rep(NA_real_, nrow(gene_summary_dt)),
            P_negative = rep(NA_real_, nrow(gene_summary_dt))
        ))
    }

    guides <- sgrna_info_dt[, c(gene_col, "diff_score"), with = FALSE]
    data.table::setnames(guides, gene_col, "gene")
    guides <- guides[!is.na(diff_score)]
    data.table::setkey(guides, gene)
    run_batch <- make_permutation_batch(
        guides, genes, unique_genes, gene_summary_dt$GenePositiveScore, gene_summary_dt$GeneNegativeScore,
        atop_top_n$score
    )

    cluster <- NULL
    worker_binding <- ".atop_permutation_batch"
    if (n_cores > 1) {
        if (!is.null(progress_callback)) {
            progress_callback("Setting up parallel calculation environment...")
        }
        cluster <- parallel::makeCluster(n_cores)
        on.exit(parallel::stopCluster(cluster), add = TRUE)
        register_batch <- function(name, batch) {
            assign(name, batch, envir = .GlobalEnv)
            invisible(NULL)
        }
        environment(register_batch) <- baseenv()
        parallel::clusterCall(cluster, register_batch, worker_binding, run_batch)
    }

    if (n_genes > 15000) {
        batch_size <- min(25, N_perm)
    } else if (n_genes > 5000) {
        batch_size <- min(50, N_perm)
    } else {
        batch_size <- min(100, N_perm)
    }
    n_batches <- ceiling(N_perm / batch_size)

    if (!is.null(progress_callback)) {
        progress_callback(paste("Using batch size:", batch_size, "- Total", n_batches, "batches"))
    }

    global_tracker <- NULL
    if (!is.null(progress_callback)) {
        progress_callback(paste("Counting directional extremes for", n_genes, "genes across", N_perm, "permutations."))
        global_tracker <- create_global_permutation_tracker(
            total_permutations = N_perm,
            progress_callback = progress_callback
        )
        global_tracker(0, "Preparing to start permutation test...", force_update = TRUE)
    }

    totals <- NULL
    for (batch_idx in seq_len(n_batches)) {
        first <- (batch_idx - 1) * batch_size + 1
        last <- min(batch_idx * batch_size, N_perm)
        indices <- seq.int(first, last)
        seeds <- (as.double(seed) + indices - 1) %% 2147483648

        partials <- if (is.null(cluster)) {
            list(run_batch(seeds))
        } else {
            groups <- parallel::splitIndices(length(seeds), min(length(seeds), length(cluster)))
            chunks <- lapply(groups, function(indices) seeds[indices])
            parallel::clusterApply(cluster, chunks, worker_binding)
        }

        for (counts in partials) {
            totals <- if (is.null(totals)) counts else Map(`+`, totals, counts)
        }
        if (!is.null(global_tracker)) global_tracker(length(seeds))
    }

    if (!is.null(global_tracker)) {
        global_tracker(0, "Calculating p-values...", force_update = TRUE)
    }

    p_values <- function(extremes, valid) {
        reported <- valid > 0
        p <- rep(NA_real_, length(valid))
        p[reported] <- (extremes[reported] + 1) / (valid[reported] + 1)
        p
    }
    list(
        P_positive = p_values(totals$positive_extremes, totals$positive_valid),
        P_negative = p_values(totals$negative_extremes, totals$negative_valid),
        engine = "R parallel", seed = seed
    )
}

make_permutation_batch <- function(guides, genes, unique_genes, observed_positive, observed_negative, score_top_n) {
    # Force the data so worker serialization never follows promises into the caller.
    force(guides)
    force(genes)
    force(unique_genes)
    force(score_top_n)
    has_positive <- !is.na(observed_positive)
    has_negative <- !is.na(observed_negative)

    function(seeds) {
        positive_extremes <- negative_extremes <- numeric(length(genes))
        positive_valid <- negative_valid <- numeric(length(genes))
        for (seed in seeds) {
            set.seed(seed, kind = "Mersenne-Twister", sample.kind = "Rejection")
            permuted <- data.table::copy(guides)
            permuted[, shuffled_gene := sample(gene)]
            data.table::setkey(permuted, shuffled_gene)
            scores <- permuted[, as.list(score_top_n(diff_score)), by = shuffled_gene]
            scores <- scores[shuffled_gene %in% unique_genes]

            # Match summary rows so repeated genes can have distinct observed scores.
            positions <- match(genes, scores$shuffled_gene)
            null_positive <- scores$positive[positions]
            null_negative <- scores$negative[positions]
            valid_positive <- !is.na(null_positive) & has_positive
            valid_negative <- !is.na(null_negative) & has_negative
            positive_valid <- positive_valid + valid_positive
            negative_valid <- negative_valid + valid_negative
            positive_extremes <- positive_extremes + (valid_positive & null_positive >= observed_positive)
            negative_extremes <- negative_extremes + (valid_negative & null_negative <= observed_negative)
        }

        list(
            positive_extremes = positive_extremes, negative_extremes = negative_extremes,
            positive_valid = positive_valid, negative_valid = negative_valid
        )
    }
}
# The callback carries inputs and code, with no references to the R worker domain.
environment(make_permutation_batch) <- baseenv()
