
analyze_binary_proteins <- function(
    protein_mat, sample_info,
    cancer_code = "T", control_code = "C",
    fdr_method = c("BH", "BY"), alpha = 0.05,
    min_delta = 0.20, target_min = 0.80, other_max = 0.20,
    run_interaction = FALSE, verbose = TRUE) {

  fdr_method <- match.arg(fdr_method)

  check_scalar <- function(x, name, lower = 0, upper = 1, open = FALSE) {
    ok <- is.numeric(x) && length(x) == 1L && !is.na(x) &&
      is.finite(x) && x >= lower && x <= upper
    if (ok && open) ok <- x > lower && x < upper
    if (!ok) stop(name, " failed", call. = FALSE)
  }
  check_scalar(alpha, "alpha", open = TRUE)
  check_scalar(min_delta, "min_delta")
  check_scalar(target_min, "target_min")
  check_scalar(other_max, "other_max")
  if (target_min <= other_max) {
    stop("target_min must greater than other_max。", call. = FALSE)
  }
  for (flag in list(run_interaction, verbose)) {
    if (!is.logical(flag) || length(flag) != 1L || is.na(flag)) {
      stop("run_interaction and verbose must be TRUE/FALSE。", call. = FALSE)
    }
  }
  valid_code <- function(z) {
    is.character(z) && length(z) == 1L && !is.na(z) && nzchar(trimws(z))
  }
  if (!valid_code(cancer_code) || !valid_code(control_code)) {
    stop("cancer_code and control_code must be non-empty", call. = FALSE)
  }
  cancer_code <- trimws(cancer_code)
  control_code <- trimws(control_code)
  if (cancer_code == control_code) {
    stop("Type of control/cancer can't be the same", call. = FALSE)
  }
  if (!(is.matrix(protein_mat) || is.data.frame(protein_mat))) {
    stop("protein_mat must be matrix or data.frame。", call. = FALSE)
  }
  x <- as.matrix(protein_mat)
  if (nrow(x) == 0L || ncol(x) == 0L ||
      !(is.numeric(x) || is.logical(x))) {
    stop("protein_mat must be non-empty", call. = FALSE)
  }
  if (anyNA(x) || any(!is.finite(x)) || any(!(x %in% c(0, 1)))) {
    stop("matrix must only contail 0/1；NA is not treated as 0 automatically", call. = FALSE)
  }
  check_ids <- function(ids, name) {
    if (is.null(ids) || anyNA(ids) || any(!nzchar(trimws(ids))) ||
        anyDuplicated(ids)) {
      stop(name, "bust be valid, non-empty and not duplicated", call. = FALSE)
    }
  }
  check_ids(rownames(x), "protein row names")
  check_ids(colnames(x), "column sample names")
  if (!is.data.frame(sample_info) ||
      !all(c("Tissue", "Type") %in% colnames(sample_info)) ||
      anyDuplicated(colnames(sample_info))) {
    stop("sample_info must contain only Tissue, Type column", call. = FALSE)
  }
  check_ids(rownames(sample_info), "sample_info")
  missing_ids <- setdiff(colnames(x), rownames(sample_info))
  if (length(missing_ids)) {
    stop("the following matrix need sample information", paste(missing_ids, collapse = ", "),
         call. = FALSE)
  }
  extra_ids <- setdiff(rownames(sample_info), colnames(x))
  if (length(extra_ids)) {
    warning(length(extra_ids), " sample information are not in the matrix", call. = FALSE)
  }
  meta <- sample_info[colnames(x), , drop = FALSE]
  stopifnot(identical(rownames(meta), colnames(x)))
  tissue <- tolower(trimws(as.character(meta$Tissue)))
  disease <- trimws(as.character(meta$Type))
  if (anyNA(tissue) || !all(tissue %in% c("plasma", "tissue"))) {
    stop("Tissue must be plasma/tissue。", call. = FALSE)
  }
  if (anyNA(disease) || !all(disease %in% c(cancer_code, control_code))) {
    stop("Type must only contain cancer_code and control_code。", call. = FALSE)
  }
  groups <- list(
    TC = which(tissue == "tissue" & disease == cancer_code),
    TN = which(tissue == "tissue" & disease == control_code),
    PC = which(tissue == "plasma" & disease == cancer_code),
    PN = which(tissue == "plasma" & disease == control_code)
  )
  sizes <- lengths(groups)
  if (any(sizes == 0L)) {
    stop("four group needs to have samples",
         paste(names(sizes)[sizes == 0L], collapse = ", "), call. = FALSE)
  }
  if (run_interaction && !requireNamespace("logistf", quietly = TRUE)) {
    stop('interact analysis needs logistf：run install.packages("logistf")。',
         call. = FALSE)
  }
  if (verbose) {
    message("Type mapping：cancer=", cancer_code, "；normal=", control_code,
            ". Group size：", paste(names(sizes), sizes, sep = "=", collapse = ", "))
  }
  m <- nrow(x)
  detected <- matrix(0L, nrow = m, ncol = 4L,
                     dimnames = list(rownames(x), names(groups)))
  for (g in names(groups)) {
    detected[, g] <- rowSums(x[, groups[[g]], drop = FALSE])
  }
  rates <- sweep(detected, 2L, sizes, "/")

  compare_groups <- function(a, n_a, b, n_b) {
    tab <- rbind(c(a, n_a - a), c(b, n_b - b))
    if (any(colSums(tab) == 0L)) {
      return(c(p = 1, OR = NA_real_, OR95_low = NA_real_, OR95_high = NA_real_))
    }
    one <- stats::fisher.test(tab, alternative = "greater", conf.int = FALSE)
    ci <- stats::fisher.test(tab, alternative = "two.sided", conf.level = 0.95)
    c(p = one$p.value, OR = unname(ci$estimate),
      OR95_low = unname(ci$conf.int[1L]), OR95_high = unname(ci$conf.int[2L]))
  }
  comparisons <- list(
    TC_vs_TN = c("TC", "TN"), PC_vs_PN = c("PC", "PN"),
    TC_vs_PC = c("TC", "PC"), TC_vs_PN = c("TC", "PN")
  )
  tests <- lapply(comparisons, function(pair) {
    t(vapply(seq_len(m), function(i) {
      compare_groups(detected[i, pair[1L]], sizes[[pair[1L]]],
                     detected[i, pair[2L]], sizes[[pair[2L]]])
    }, c(p = 0, OR = 0, OR95_low = 0, OR95_high = 0)))
  })

  result <- data.frame(protein_id = rownames(x), stringsAsFactors = FALSE)
  result$constant <- rowSums(x) %in% c(0L, ncol(x))
  for (g in names(groups)) {
    result[[paste0("n_", g)]] <- sizes[[g]]
    result[[paste0("detected_", g)]] <- detected[, g]
    result[[paste0("rate_", g)]] <- rates[, g]
  }
  result$delta_tissue <- rates[, "TC"] - rates[, "TN"]
  result$delta_plasma <- rates[, "PC"] - rates[, "PN"]
  result$delta_TC_vs_PC <- rates[, "TC"] - rates[, "PC"]
  result$delta_TC_vs_PN <- rates[, "TC"] - rates[, "PN"]
  for (comparison in names(tests)) {
    for (stat in colnames(tests[[comparison]])) {
      result[[paste0(stat, "_", comparison)]] <- tests[[comparison]][, stat]
    }
  }
  p <- cbind(
    tissue = result$p_TC_vs_TN,
    plasma = result$p_PC_vs_PN,
    shared = pmax(result$p_TC_vs_TN, result$p_PC_vs_PN)
  )
  q <- matrix(stats::p.adjust(as.vector(p), method = fdr_method),
              nrow = m, ncol = ncol(p), dimnames = dimnames(p))
  for (target in colnames(p)) {
    result[[paste0("p_", target)]] <- p[, target]
    result[[paste0("FDR_", target)]] <- q[, target]
    result[[paste0("sig_", target)]] <- q[, target] < alpha
  }
  result$p_TC_highest <- pmax(result$p_TC_vs_TN, result$p_TC_vs_PC, result$p_TC_vs_PN)
  result$FDR_TC_highest <- rep(NA_real_, m)
  result$sig_TC_highest <- rep(FALSE, m)

  tol <- 16 * .Machine$double.eps
  result$candidate_tissue <- result$sig_tissue & result$delta_tissue >= min_delta - tol
  result$candidate_plasma <- result$sig_plasma & result$delta_plasma >= min_delta - tol
  result$candidate_shared <- result$sig_shared &
    result$delta_tissue >= min_delta - tol & result$delta_plasma >= min_delta - tol
  result$candidate_TC_specific <- rep(FALSE, m)
  candidate_cols <- c("candidate_tissue", "candidate_plasma", "candidate_shared",
                      "candidate_TC_specific")
  candidate_names <- c("tissue_cancer_up", "plasma_cancer_up", "shared_cancer_up",
                       "TC_specific_candidate")
  result$candidate_any <- rowSums(result[, candidate_cols, drop = FALSE]) > 0L
  result$candidate_labels <- vapply(seq_len(m), function(i) {
    chosen <- as.logical(unlist(result[i, candidate_cols], use.names = FALSE))
    if (any(chosen)) paste(candidate_names[chosen], collapse = ";") else "none"
  }, character(1L))

  if (run_interaction) {
    fit_data <- data.frame(tissue = as.integer(tissue == "tissue"),
                           cancer = as.integer(disease == cancer_code))
    ctrl <- logistf::logistf.control(maxit = 200L)
    plctrl <- logistf::logistpl.control(maxit = 200L)
    fit_one <- function(i) {
      ans <- list(beta_interaction = NA_real_, OR_ratio_interaction = NA_real_,
                  OR_ratio95_low = NA_real_, OR_ratio95_high = NA_real_,
                  p_interaction = NA_real_, interaction_status = "not_fitted",
                  interaction_note = "")
      if (result$constant[i]) {
        ans$p_interaction <- 1
        ans$interaction_status <- "constant"
        return(ans)
      }
      dat <- fit_data
      dat$y <- as.numeric(x[i, ])
      warnings_seen <- character()
      fit <- tryCatch(withCallingHandlers(
        logistf::logistf(y ~ tissue * cancer, data = dat, firth = TRUE,
                         pl = TRUE, plconf = 4L, alpha = 0.05,
                         control = ctrl, plcontrol = plctrl),
        warning = function(w) {
          warnings_seen <<- c(warnings_seen, conditionMessage(w))
          invokeRestart("muffleWarning")
        }), error = function(e) e)
      if (inherits(fit, "error")) {
        ans$interaction_status <- "error"
        ans$interaction_note <- conditionMessage(fit)
        return(ans)
      }
      if (length(warnings_seen)) {
        ans$interaction_status <- "warning_review_required"
        ans$interaction_note <- paste(unique(warnings_seen), collapse = " | ")
        return(ans)
      }
      conv_ok <- length(fit$conv) == 3L && all(is.finite(fit$conv)) &&
        all(abs(fit$conv) <= c(ctrl$lconv, ctrl$gconv, ctrl$xconv))
      k <- match("tissue:cancer", names(fit$coefficients))
      if (!conv_ok || is.na(k)) {
        ans$interaction_status <- "not_converged"
        ans$interaction_note <- ""
        return(ans)
      }
      beta <- unname(fit$coefficients[k])
      p_int <- unname(fit$prob[k])
      lo <- unname(fit$ci.lower[k])
      hi <- unname(fit$ci.upper[k])
      if (!is.finite(beta) || !is.finite(p_int) || p_int < 0 || p_int > 1 ||
          is.na(lo) || is.na(hi) || lo > beta || hi < beta) {
        ans$interaction_status <- "invalid_result"
        ans$interaction_note <- ""
        return(ans)
      }
      ans$beta_interaction <- beta
      ans$OR_ratio_interaction <- exp(beta)
      ans$OR_ratio95_low <- exp(lo)
      ans$OR_ratio95_high <- exp(hi)
      ans$p_interaction <- p_int
      ans$interaction_status <- "ok"
      ans
    }
    if (verbose) message("Firth interaction analysis……")
    interaction <- lapply(seq_len(m), function(i) {
      if (verbose && i %% 250L == 0L) message("Firth: ", i, "/", m)
      as.data.frame(fit_one(i), stringsAsFactors = FALSE)
    })
    interaction <- do.call(rbind, interaction)
    result <- cbind(result, interaction)
    p_int <- result$p_interaction
    failed <- is.na(p_int)
    p_for_adjust <- p_int
    p_for_adjust[failed] <- 1
    result$FDR_interaction <- stats::p.adjust(p_for_adjust, method = fdr_method)
    result$FDR_interaction[failed] <- NA_real_
    result$sig_interaction <- result$FDR_interaction < alpha
    if (any(failed)) {
      warning(sum(failed), "proteins interaction analysis did not yield reliable results; please check interaction_status/note。",
              call. = FALSE)
    }
  }

  attr(result, "analysis_settings") <- list(
    cancer_code = cancer_code, control_code = control_code, group_sizes = sizes,
    fdr_method = fdr_method, main_family_size = 3L * m, alpha = alpha,
    alternative = "greater", min_delta = min_delta, target_min = target_min,
    other_max = other_max, run_interaction = run_interaction,
    interaction_family_size = if (run_interaction) m else 0L)
  if (verbose) message("complted：", m, " proteins；three main targets ", 3L * m,
                       " hypothesis， ", fdr_method, " corrected")
  result
}
