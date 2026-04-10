#!/usr/bin/env Rscript
# Fit a single scenario with nlmixr2 and write results.
#
# Usage:
#   Rscript fit_nlmixr2.R <model_name> <data_csv> <output_dir> [nthreads]
#
# Example:
#   Rscript fit_nlmixr2.R 1cpt_iv /work/data.csv /work/output

library(nlmixr2)
library(rxode2)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("Usage: fit_nlmixr2.R <model_name> <data_csv> <output_dir> [nthreads]")
}

model_name <- args[1]
data_csv   <- args[2]
output_dir <- args[3]
nthreads   <- if (length(args) >= 4) as.integer(args[4]) else 1L

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
setRxThreads(nthreads)

# ---------------------------------------------------------------------------
# Model definitions (nlmixr2 function-based syntax)
# ---------------------------------------------------------------------------

models <- list(

  "1cpt_iv" = function() {
    ini({
      lcl <- log(7.5)
      lv  <- log(75.0)
      eta.cl ~ 0.135
      eta.v  ~ 0.135
      prop.sd <- sqrt(0.06)
    })
    model({
      cl <- exp(lcl + eta.cl)
      v  <- exp(lv  + eta.v)
      linCmt() ~ prop(prop.sd)
    })
  },

  "1cpt_oral" = function() {
    ini({
      lcl <- log(7.5)
      lv  <- log(75.0)
      lka <- log(1.05)
      eta.cl ~ 0.135
      eta.v  ~ 0.135
      eta.ka ~ 0.225
      prop.sd <- sqrt(0.06)
    })
    model({
      cl <- exp(lcl + eta.cl)
      v  <- exp(lv  + eta.v)
      ka <- exp(lka + eta.ka)
      linCmt() ~ prop(prop.sd)
    })
  },

  "2cpt_iv" = function() {
    ini({
      lcl  <- log(7.5)
      lv1  <- log(30.0)
      lq   <- log(4.5)
      lv2  <- log(60.0)
      eta.cl ~ 0.135
      eta.v1 ~ 0.135
      eta.q  ~ 0.135
      eta.v2 ~ 0.135
      prop.sd <- sqrt(0.06)
    })
    model({
      cl <- exp(lcl + eta.cl)
      v  <- exp(lv1 + eta.v1)
      q  <- exp(lq  + eta.q)
      v2 <- exp(lv2 + eta.v2)
      linCmt() ~ prop(prop.sd)
    })
  },

  "2cpt_oral" = function() {
    ini({
      lcl  <- log(7.5)
      lv1  <- log(30.0)
      lq   <- log(4.5)
      lv2  <- log(60.0)
      lka  <- log(1.05)
      eta.cl ~ 0.135
      eta.v1 ~ 0.135
      eta.q  ~ 0.135
      eta.v2 ~ 0.135
      eta.ka ~ 0.225
      prop.sd <- sqrt(0.06)
    })
    model({
      cl <- exp(lcl + eta.cl)
      v  <- exp(lv1 + eta.v1)
      q  <- exp(lq  + eta.q)
      v2 <- exp(lv2 + eta.v2)
      ka <- exp(lka + eta.ka)
      linCmt() ~ prop(prop.sd)
    })
  }
)

if (!model_name %in% names(models)) {
  stop(paste("Unknown model:", model_name, "— available:", paste(names(models), collapse=", ")))
}

# ---------------------------------------------------------------------------
# Load data
# ---------------------------------------------------------------------------

d <- read.csv(data_csv, na.strings = ".")

# nlmixr2 expects uppercase column names and standard NONMEM format
names(d) <- toupper(names(d))

# For oral models with nlmixr2 linCmt(), CMT must be correct:
#   Dose → depot (CMT=1 for 1cpt oral, or as default)
#   Obs  → central (CMT=2 for 2cpt oral, but linCmt handles this automatically)
# nlmixr2's linCmt() auto-detects compartments from the model (1cpt vs 2cpt, oral vs IV)

# ---------------------------------------------------------------------------
# Fit
# ---------------------------------------------------------------------------

mod_fn <- models[[model_name]]

cat(sprintf("Fitting %s with nlmixr2 FOCEI (%d thread(s))...\n", model_name, nthreads))

# Warm-up: compile the model (maxOuterIterations=0 triggers compilation only)
cat("Compiling model...\n")
t_compile_start <- proc.time()["elapsed"]
suppressMessages(tryCatch(
  nlmixr2(mod_fn, d, est = "focei",
          control = foceiControl(maxOuterIterations = 0, print = 0, covMethod = "")),
  error = function(e) NULL
))
compile_time <- as.numeric(proc.time()["elapsed"] - t_compile_start)
cat(sprintf("Compilation: %.2fs\n", compile_time))

# Timed fit: model is already compiled/cached
cat("Starting estimation...\n")
t_start <- proc.time()["elapsed"]

fit <- tryCatch(
  nlmixr2(mod_fn, d, est = "focei",
          control = foceiControl(maxOuterIterations = 500, print = 5)),
  error = function(e) {
    cat("ERROR:", conditionMessage(e), "\n")
    NULL
  }
)

elapsed <- as.numeric(proc.time()["elapsed"] - t_start)

if (is.null(fit)) {
  # Write failure summary
  writeLines(c(
    paste0("model=", model_name),
    "converged=false",
    "ofv=NA",
    paste0("runtime_seconds=", round(elapsed, 2)),
    paste0("compile_seconds=", round(compile_time, 2)),
    "engine=nlmixr2"
  ), file.path(output_dir, "summary.txt"))
  cat("Fit FAILED\n")
  quit(status = 0)
}

# ---------------------------------------------------------------------------
# Extract results — back-transform from log-scale to natural scale
# ---------------------------------------------------------------------------

thetas_raw <- fixef(fit)
omega  <- fit$omega

# nlmixr2 reports prop.sd as fixed effect — extract it
prop_sd <- thetas_raw["prop.sd"]
prop_var <- prop_sd^2

# Remove prop.sd from theta list (it's a sigma parameter)
log_theta_names <- setdiff(names(thetas_raw), "prop.sd")
log_theta_vals  <- thetas_raw[log_theta_names]

# Back-transform: log-scale params (lcl, lv, ...) -> natural scale (TVCL, TVV, ...)
# Mapping: lcl -> TVCL, lv -> TVV, lv1 -> TVV1, lq -> TVQ, lv2 -> TVV2, lka -> TVKA
log_to_natural <- c(
  lcl = "TVCL", lv = "TVV", lv1 = "TVV1", lq = "TVQ", lv2 = "TVV2", lka = "TVKA"
)

theta_names <- character(length(log_theta_names))
theta_vals  <- numeric(length(log_theta_names))
for (i in seq_along(log_theta_names)) {
  nm <- log_theta_names[i]
  theta_names[i] <- if (nm %in% names(log_to_natural)) log_to_natural[nm] else toupper(nm)
  theta_vals[i]  <- exp(log_theta_vals[i])  # back-transform from log
}
names(theta_vals) <- theta_names

# Omega diagonal
omega_diag <- diag(omega)
omega_names <- names(omega_diag)

# OFV
ofv <- fit$objective

# Convergence
converged <- !is.null(fit$message) && grepl("successful|relative", fit$message, ignore.case = TRUE)
# nlmixr2 focei uses different convergence messages
if (is.null(fit$message)) converged <- TRUE  # assume success if no error

# Standard errors (if available)
se_avail <- tryCatch({
  vcov_mat <- vcov(fit)
  !is.null(vcov_mat)
}, error = function(e) FALSE)

# ---------------------------------------------------------------------------
# Write parameter table
# ---------------------------------------------------------------------------

params_df <- data.frame(
  Parameter = c(theta_names, omega_names, "PROP_ERR"),
  Estimate  = c(theta_vals, omega_diag, prop_var),
  Type      = c(rep("THETA", length(theta_names)),
                rep("OMEGA", length(omega_diag)),
                "SIGMA"),
  stringsAsFactors = FALSE
)
row.names(params_df) <- NULL
write.csv(params_df, file.path(output_dir, "params.csv"), row.names = FALSE)

# ---------------------------------------------------------------------------
# Write sdtab-like output
# ---------------------------------------------------------------------------

sdtab <- tryCatch({
  data.frame(
    ID    = fit$ID,
    TIME  = fit$TIME,
    DV    = fit$DV,
    PRED  = fit$PRED,
    IPRED = fit$IPRED,
    CWRES = fit$CWRES
  )
}, error = function(e) NULL)

if (!is.null(sdtab)) {
  write.csv(sdtab, file.path(output_dir, "sdtab.csv"), row.names = FALSE)
}

# ---------------------------------------------------------------------------
# Write summary
# ---------------------------------------------------------------------------

n_params <- length(theta_names) + length(omega_diag) + 1  # thetas + omegas + sigma
lines <- c(
  paste0("model=", model_name),
  paste0("converged=", tolower(as.character(converged))),
  paste0("ofv=", ofv),
  paste0("aic=", ofv + 2 * n_params),
  paste0("bic=", ofv + n_params * log(sum(!is.na(fit$DV)))),
  paste0("n_subjects=", length(unique(fit$ID))),
  paste0("n_obs=", sum(!is.na(fit$DV))),
  paste0("n_parameters=", n_params),
  paste0("n_iterations=", tryCatch(fit$niter, error = function(e) "")),
  paste0("covariance_ok=", tolower(as.character(se_avail))),
  paste0("runtime_seconds=", round(elapsed, 2)),
  paste0("compile_seconds=", round(compile_time, 2)),
  paste0("engine=nlmixr2"),
  paste0("timestamp=", Sys.time())
)

# Theta estimates
for (nm in theta_names) {
  lines <- c(lines, paste0("theta_", toupper(nm), "=", theta_vals[nm]))
}

# Omega diagonal
for (i in seq_along(omega_diag)) {
  lines <- c(lines, paste0("omega_", omega_names[i], "=", omega_diag[i]))
}

# Sigma
lines <- c(lines, paste0("sigma_PROP_ERR=", prop_var))

writeLines(lines, file.path(output_dir, "summary.txt"))

cat(sprintf("\nResults written to %s/\n", output_dir))
cat(sprintf("  OFV: %.4f\n", ofv))
cat(sprintf("  Runtime: %.2fs\n", elapsed))
for (nm in theta_names) {
  cat(sprintf("  %s = %.6f\n", nm, theta_vals[nm]))
}
