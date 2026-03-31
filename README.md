isosource_single <- function(
    mixture,
    sources,
    increment = 0.01,
    tolerances = c(0.05, 0.1, 0.2),
    tracers = NULL,
    fallback_tracers = NULL,
    summary_quantiles = c(0.05, 0.5, 0.95)
) {
  # ============================================================
  # Generic IsoSource-style mixing model
  #
  # mixture: named numeric vector of tracer values for one sample
  #          e.g. c(d18O = -10.4, d2H = -72.1)
  #
  # sources: data.frame with rows = source end-members
  #          columns = tracer names matching mixture
  #          rownames(sources) should contain source names
  #
  # increment: fraction step size (0.01 = 1%)
  #
  # tolerances: numeric vector of tolerances to test in order
  #
  # tracers: tracers to use in primary run
  #          default = all tracers shared by mixture and sources
  #
  # fallback_tracers: optional list of reduced tracer sets to try
  #                   if no solution is found with primary tracers
  #                   e.g. list(c("d2H"), c("d18O"))
  #
  # summary_quantiles: quantiles to report for feasible source fractions
  # ============================================================
  
  # -------------------------
  # Input checks
  # -------------------------
  if (!is.numeric(mixture) || is.null(names(mixture))) {
    stop("mixture must be a named numeric vector.")
  }
  
  if (!is.data.frame(sources)) {
    stop("sources must be a data.frame.")
  }
  
  if (nrow(sources) < 2) {
    stop("sources must contain at least two source end-members.")
  }
  
  if (is.null(rownames(sources))) {
    rownames(sources) <- paste0("Source_", seq_len(nrow(sources)))
  }
  
  common_tracers <- intersect(names(mixture), colnames(sources))
  
  if (length(common_tracers) == 0) {
    stop("No shared tracer names between mixture and sources.")
  }
  
  if (is.null(tracers)) {
    tracers <- common_tracers
  }
  
  if (!all(tracers %in% common_tracers)) {
    stop("All requested tracers must exist in both mixture and sources.")
  }
  
  if (!is.null(fallback_tracers) && !is.list(fallback_tracers)) {
    fallback_tracers <- list(fallback_tracers)
  }
  
  source_names <- rownames(sources)
  n_sources <- nrow(sources)
  
  # -------------------------
  # Generate all source-fraction combinations
  # such that fractions sum to 1
  # -------------------------
  vals <- seq(0, 1, by = increment)
  
  generate_combinations <- function(n, remaining = 1) {
    if (n == 1) {
      if (any(abs(vals - remaining) < 1e-10)) {
        return(matrix(remaining, nrow = 1))
      } else {
        return(NULL)
      }
    }
    
    out <- lapply(vals[vals <= remaining + 1e-10], function(v) {
      sub <- generate_combinations(n - 1, round(remaining - v, 10))
      if (!is.null(sub)) cbind(v, sub) else NULL
    })
    
    out <- out[!vapply(out, is.null, logical(1))]
    if (length(out) == 0) return(NULL)
    
    do.call(rbind, out)
  }
  
  combos <- generate_combinations(n_sources)
  combos <- as.data.frame(combos)
  colnames(combos) <- source_names
  
  # -------------------------
  # Internal solver for one tracer set
  # -------------------------
  evaluate_tracer_set <- function(tracer_set) {
    tracer_set <- unique(tracer_set)
    
    if (!all(tracer_set %in% common_tracers)) {
      return(NULL)
    }
    
    # Predict mixture values for every combination
    predicted <- sapply(tracer_set, function(tr) {
      as.vector(as.matrix(combos) %*% as.matrix(sources[, tr, drop = FALSE]))
    })
    
    predicted <- as.data.frame(predicted)
    colnames(predicted) <- tracer_set
    
    # Test tolerances in order
    for (tol in tolerances) {
      keep <- rep(TRUE, nrow(predicted))
      
      for (tr in tracer_set) {
        keep <- keep & (abs(predicted[[tr]] - mixture[tr]) <= tol)
      }
      
      if (any(keep)) {
        feasible_props <- combos[keep, , drop = FALSE]
        feasible_pred  <- predicted[keep, , drop = FALSE]
        
        # Summary statistics
        summary_df <- data.frame(
          source = source_names,
          mean = colMeans(feasible_props),
          min = apply(feasible_props, 2, min),
          max = apply(feasible_props, 2, max),
          sd = apply(feasible_props, 2, sd),
          stringsAsFactors = FALSE
        )
        
        # Add requested quantiles
        for (q in summary_quantiles) {
          qname <- paste0("q", gsub("\\.", "", format(q, trim = TRUE)))
          summary_df[[qname]] <- apply(
            feasible_props, 2, quantile, probs = q, names = FALSE
          )
        }
        
        return(list(
          tracers_used = tracer_set,
          tolerance = tol,
          n_feasible = nrow(feasible_props),
          feasible_proportions = feasible_props,
          feasible_predictions = feasible_pred,
          summary = summary_df
        ))
      }
    }
    
    return(NULL)
  }
  
  # -------------------------
  # Primary run
  # -------------------------
  result <- evaluate_tracer_set(tracers)
  
  if (!is.null(result)) {
    result$mode <- "primary"
    result$increment <- increment
    result$n_sources <- n_sources
    return(result)
  }
  
  # -------------------------
  # Fallback runs
  # -------------------------
  if (!is.null(fallback_tracers)) {
    for (ft in fallback_tracers) {
      result <- evaluate_tracer_set(ft)
      
      if (!is.null(result)) {
        result$mode <- "fallback"
        result$increment <- increment
        result$n_sources <- n_sources
        return(result)
      }
    }
  }
  
  # -------------------------
  # No solution found
  # -------------------------
  return(list(
    mode = "no_solution",
    tracers_used = NULL,
    tolerance = NA,
    increment = increment,
    n_sources = n_sources,
    n_feasible = 0,
    feasible_proportions = NULL,
    feasible_predictions = NULL,
    summary = NULL
  ))
}
