# S3 functions 

# Print GMR fit

print.gmr_fit <- function(x, ...) {
  cat("Gaussian mixture regression fit\n")
  cat("--------------------------------\n")
  
  cat("Formula:        ")
  print(x$formula)
  
  if (!is.null(x$common)) {
    cat("Common effects: ")
    print(x$common)
  }
  
  cat("\n")
  cat("Method:         ", x$method, "\n", sep = "")
  cat("Selection:      ", x$criterion, "\n", sep = "")
  cat("Best G:         ", x$best_G, "\n", sep = "")
  cat("Log-likelihood: ", round(x$loglik, 4), "\n", sep = "")
  cat("BIC:            ", round(x$bic, 4), "\n", sep = "")
  cat("Parameters:     ", x$k, "\n", sep = "")
  cat("Iterations:     ", x$iterations, "\n", sep = "")
  cat("Converged:      ", x$converged, "\n", sep = "")
  cat("Best init:      ", x$best_init, " of ", x$n_init, "\n", sep = "")
  cat("\n")
  
  cat("Candidate models:\n")
  print(x$results, row.names = FALSE)
  
  invisible(x)
}

# Summarize GMR fit

summary.gmr_fit <- function(object, ...) {
  
  component_coefficients <- object$beta_g
  common_coefficients <- object$beta
  
  if (!is.null(component_coefficients)) {
    colnames(component_coefficients) <- object$A_colnames
    rownames(component_coefficients) <- paste0("g", seq_len(nrow(component_coefficients)))
  }
  
  if (!is.null(common_coefficients)) {
    names(common_coefficients) <- object$B_colnames
  }
  
  out <- list(
    call = object$call,
    formula = object$formula,
    common = object$common,
    
    method = object$method,
    criterion = object$criterion,
    best_G = object$best_G,
    
    loglik = object$loglik,
    bic = object$bic,
    k = object$k,
    iterations = object$iterations,
    converged = object$converged,
    
    pi_g = object$pi_g,
    sigma_g = object$sigma_g,
    beta_g = component_coefficients,
    beta = common_coefficients,
    
    results = object$results,
    n_init = object$n_init,
    best_init = object$best_init,
    n_valid_init = object$n_valid_init
  )
  
  class(out) <- "summary.gmr_fit"
  
  out
}

# Print GMR fit summary

print.summary.gmr_fit <- function(x, ...) {
  cat("Summary of Gaussian mixture regression fit\n")
  cat("------------------------------------------\n")
  
  cat("Call:\n")
  print(x$call)
  cat("\n")
  
  cat("Model:\n")
  cat("  Formula:        ")
  print(x$formula)
  
  cat("  Common effects: ")
  print(x$common)
  
  cat("\n")
  cat("Fitting information:\n")
  cat("  Method:         ", x$method, "\n", sep = "")
  cat("  Criterion:      ", x$criterion, "\n", sep = "")
  cat("  Selected G:     ", x$best_G, "\n", sep = "")
  cat("  Log-likelihood: ", round(x$loglik, 4), "\n", sep = "")
  cat("  BIC:            ", round(x$bic, 4), "\n", sep = "")
  cat("  Parameters:     ", x$k, "\n", sep = "")
  cat("  Iterations:     ", x$iterations, "\n", sep = "")
  cat("  Converged:      ", x$converged, "\n", sep = "")
  cat("  Best init:      ", x$best_init, " of ", x$n_init, "\n", sep = "")
  cat("  Valid init:     ", x$n_valid_init, " of ", x$n_init, "\n", sep = "")
  
  cat("\n")
  cat("Mixing proportions:\n")
  print(round(x$pi_g, 4))
  
  cat("\n")
  cat("Component standard deviations:\n")
  print(round(x$sigma_g, 4))
  
  cat("\n")
  cat("Component-specific coefficients:\n")
  print(round(x$beta_g, 4))
  
  if (!is.null(x$beta) && length(x$beta) > 0) {
    cat("\n")
    cat("Common-effect coefficients:\n")
    print(round(x$beta, 4))
  }
  
  cat("\n")
  cat("Model selection table:\n")
  print(x$results, row.names = FALSE)
  
  invisible(x)
}