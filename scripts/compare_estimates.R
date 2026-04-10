#!/usr/bin/env Rscript
# Compare parameter estimates across engines against true values
#
# Usage: Rscript scripts/compare_estimates.R
# Output: analysis/parameter_comparison.png

library(ggplot2)
library(dplyr)
library(tidyr)
library(stringr)
library(yaml)

args <- commandArgs(trailingOnly = FALSE)
script_path <- sub("--file=", "", args[grep("--file=", args)])
if (length(script_path) > 0) {
  experiment_dir <- normalizePath(file.path(dirname(script_path), ".."))
} else {
  experiment_dir <- getwd()
}
results_dir    <- file.path(experiment_dir, "results")
analysis_dir   <- file.path(experiment_dir, "analysis")
dir.create(analysis_dir, showWarnings = FALSE, recursive = TRUE)

# ---------------------------------------------------------------------------
# True parameter values (from config.toml)
# ---------------------------------------------------------------------------

true_params <- list(
  "1cpt_iv" = list(
    theta = c(TVCL = 5.0, TVV = 50.0),
    omega = c(ETA_CL = 0.09, ETA_V = 0.09),
    sigma = c(PROP_ERR = 0.04)
  ),
  "1cpt_oral" = list(
    theta = c(TVCL = 5.0, TVV = 50.0, TVKA = 0.7),
    omega = c(ETA_CL = 0.09, ETA_V = 0.09, ETA_KA = 0.15),
    sigma = c(PROP_ERR = 0.04)
  ),
  "2cpt_iv" = list(
    theta = c(TVCL = 5.0, TVV1 = 20.0, TVQ = 3.0, TVV2 = 40.0),
    omega = c(ETA_CL = 0.09, ETA_V1 = 0.09, ETA_Q = 0.09, ETA_V2 = 0.09),
    sigma = c(PROP_ERR = 0.04)
  ),
  "2cpt_oral" = list(
    theta = c(TVCL = 5.0, TVV1 = 20.0, TVQ = 3.0, TVV2 = 40.0, TVKA = 0.7),
    omega = c(ETA_CL = 0.09, ETA_V1 = 0.09, ETA_Q = 0.09, ETA_V2 = 0.09, ETA_KA = 0.15),
    sigma = c(PROP_ERR = 0.04)
  )
)

# Flatten true params into a data.frame for joining
true_df <- do.call(rbind, lapply(names(true_params), function(model) {
  spec <- true_params[[model]]
  rbind(
    data.frame(model = model, parameter = names(spec$theta),
               true_value = unname(spec$theta), type = "theta", stringsAsFactors = FALSE),
    data.frame(model = model, parameter = names(spec$omega),
               true_value = unname(spec$omega), type = "omega", stringsAsFactors = FALSE),
    data.frame(model = model, parameter = names(spec$sigma),
               true_value = unname(spec$sigma), type = "sigma", stringsAsFactors = FALSE)
  )
}))

# ---------------------------------------------------------------------------
# Parse Julia results
# ---------------------------------------------------------------------------

parse_julia <- function(scenario_dir) {
  summary_file <- file.path(scenario_dir, "summary.txt")
  if (!file.exists(summary_file)) return(NULL)

  lines <- readLines(summary_file)
  kv <- setNames(
    sub("^[^=]+=", "", lines),
    sub("=.*", "", lines)
  )

  rows <- list()

  # Theta
  theta_lines <- grep("^theta_", names(kv), value = TRUE)
  for (k in theta_lines) {
    param <- sub("^theta_", "", k)
    rows[[length(rows) + 1]] <- data.frame(
      parameter = param, estimate = as.numeric(kv[[k]]), type = "theta",
      stringsAsFactors = FALSE
    )
  }

  # Omega (diagonal)
  omega_lines <- grep("^omega_", names(kv), value = TRUE)
  for (k in omega_lines) {
    param <- sub("^omega_", "", k)
    rows[[length(rows) + 1]] <- data.frame(
      parameter = param, estimate = as.numeric(kv[[k]]), type = "omega",
      stringsAsFactors = FALSE
    )
  }

  # Sigma
  sigma_lines <- grep("^sigma_", names(kv), value = TRUE)
  for (k in sigma_lines) {
    param <- sub("^sigma_", "", k)
    rows[[length(rows) + 1]] <- data.frame(
      parameter = param, estimate = as.numeric(kv[[k]]), type = "sigma",
      stringsAsFactors = FALSE
    )
  }

  if (length(rows) == 0) return(NULL)
  do.call(rbind, rows)
}

# ---------------------------------------------------------------------------
# Parse ferx results (YAML)
# ---------------------------------------------------------------------------

parse_ferx <- function(scenario_dir) {
  yaml_files <- list.files(scenario_dir, pattern = "-fit\\.yaml$", full.names = TRUE)
  if (length(yaml_files) == 0) return(NULL)

  y <- tryCatch(yaml::read_yaml(yaml_files[1]), error = function(e) NULL)
  if (is.null(y)) return(NULL)

  rows <- list()

  # Theta
  if (!is.null(y$theta)) {
    for (name in names(y$theta)) {
      est <- y$theta[[name]]$estimate
      if (!is.null(est) && !is.na(est)) {
        rows[[length(rows) + 1]] <- data.frame(
          parameter = name, estimate = est, type = "theta",
          stringsAsFactors = FALSE
        )
      }
    }
  }

  # Omega (diagonal only)
  if (!is.null(y$omega)) {
    omega_names <- names(y$omega)
    # Map omega_11 -> ETA_1, etc. We need the model's eta names
    for (i in seq_along(omega_names)) {
      est <- y$omega[[omega_names[i]]]$variance
      if (!is.null(est) && !is.na(est)) {
        rows[[length(rows) + 1]] <- data.frame(
          parameter = paste0("omega_", i), estimate = est, type = "omega",
          stringsAsFactors = FALSE
        )
      }
    }
  }

  # Sigma — ferx reports proportional error as SD, convert to variance for comparison
  if (!is.null(y$sigma)) {
    for (i in seq_along(y$sigma)) {
      est <- y$sigma[[i]]$estimate
      if (!is.null(est) && !is.na(est)) {
        rows[[length(rows) + 1]] <- data.frame(
          parameter = "PROP_ERR", estimate = est^2, type = "sigma",
          stringsAsFactors = FALSE
        )
      }
    }
  }

  if (length(rows) == 0) return(NULL)
  do.call(rbind, rows)
}

# ---------------------------------------------------------------------------
# Parse NONMEM results (.ext file)
# ---------------------------------------------------------------------------

parse_nonmem <- function(scenario_dir) {
  ext_file <- file.path(scenario_dir, "run.ext")
  if (!file.exists(ext_file)) return(NULL)

  lines <- readLines(ext_file)

  # Find header line (starts with " ITERATION")
  header_idx <- grep("^\\s*ITERATION", lines)
  if (length(header_idx) == 0) return(NULL)

  header <- str_trim(lines[header_idx[1]])
  col_names <- str_split(header, "\\s+")[[1]]

  # Find final estimates line (iteration = -1000000000)
  final_idx <- grep("^\\s*-1000000000\\b", lines)
  if (length(final_idx) == 0) return(NULL)

  final_vals <- as.numeric(str_split(str_trim(lines[final_idx[1]]), "\\s+")[[1]])
  names(final_vals) <- col_names

  rows <- list()

  # Extract theta estimates
  theta_cols <- grep("^THETA", col_names, value = TRUE)
  for (col in theta_cols) {
    rows[[length(rows) + 1]] <- data.frame(
      parameter = col, estimate = final_vals[col], type = "theta",
      stringsAsFactors = FALSE
    )
  }

  # Extract omega diagonal
  omega_diag_cols <- grep("^OMEGA\\(\\d+,\\d+\\)$", col_names, value = TRUE)
  for (col in omega_diag_cols) {
    m <- regmatches(col, regexec("OMEGA\\((\\d+),(\\d+)\\)", col))[[1]]
    if (m[2] == m[3]) {  # diagonal only
      rows[[length(rows) + 1]] <- data.frame(
        parameter = col, estimate = final_vals[col], type = "omega",
        stringsAsFactors = FALSE
      )
    }
  }

  # Extract sigma
  sigma_cols <- grep("^SIGMA", col_names, value = TRUE)
  for (col in sigma_cols) {
    m <- regmatches(col, regexec("SIGMA\\((\\d+),(\\d+)\\)", col))[[1]]
    if (m[2] == m[3]) {
      rows[[length(rows) + 1]] <- data.frame(
        parameter = col, estimate = final_vals[col], type = "sigma",
        stringsAsFactors = FALSE
      )
    }
  }

  if (length(rows) == 0) return(NULL)
  do.call(rbind, rows)
}

# ---------------------------------------------------------------------------
# Parameter name mapping (normalize across engines)
# ---------------------------------------------------------------------------

# Map from engine-specific names to canonical names per model
param_map <- list(
  "1cpt_iv" = list(
    theta = c(THETA1 = "TVCL", THETA2 = "TVV", TVCL = "TVCL", TVV = "TVV"),
    omega = c(`OMEGA(1,1)` = "ETA_CL", `OMEGA(2,2)` = "ETA_V",
              omega_1 = "ETA_CL", omega_2 = "ETA_V",
              ETA_CL = "ETA_CL", ETA_V = "ETA_V",
              eta.cl = "ETA_CL", eta.v = "ETA_V"),
    sigma = c(`SIGMA(1,1)` = "PROP_ERR", PROP_ERR = "PROP_ERR")
  ),
  "1cpt_oral" = list(
    theta = c(THETA1 = "TVCL", THETA2 = "TVV", THETA3 = "TVKA",
              TVCL = "TVCL", TVV = "TVV", TVKA = "TVKA"),
    omega = c(`OMEGA(1,1)` = "ETA_CL", `OMEGA(2,2)` = "ETA_V", `OMEGA(3,3)` = "ETA_KA",
              omega_1 = "ETA_CL", omega_2 = "ETA_V", omega_3 = "ETA_KA",
              ETA_CL = "ETA_CL", ETA_V = "ETA_V", ETA_KA = "ETA_KA",
              eta.cl = "ETA_CL", eta.v = "ETA_V", eta.ka = "ETA_KA"),
    sigma = c(`SIGMA(1,1)` = "PROP_ERR", PROP_ERR = "PROP_ERR")
  ),
  "2cpt_iv" = list(
    theta = c(THETA1 = "TVCL", THETA2 = "TVV1", THETA3 = "TVQ", THETA4 = "TVV2",
              TVCL = "TVCL", TVV1 = "TVV1", TVQ = "TVQ", TVV2 = "TVV2"),
    omega = c(`OMEGA(1,1)` = "ETA_CL", `OMEGA(2,2)` = "ETA_V1",
              `OMEGA(3,3)` = "ETA_Q", `OMEGA(4,4)` = "ETA_V2",
              omega_1 = "ETA_CL", omega_2 = "ETA_V1", omega_3 = "ETA_Q", omega_4 = "ETA_V2",
              ETA_CL = "ETA_CL", ETA_V1 = "ETA_V1", ETA_Q = "ETA_Q", ETA_V2 = "ETA_V2",
              eta.cl = "ETA_CL", eta.v1 = "ETA_V1", eta.q = "ETA_Q", eta.v2 = "ETA_V2"),
    sigma = c(`SIGMA(1,1)` = "PROP_ERR", PROP_ERR = "PROP_ERR")
  ),
  "2cpt_oral" = list(
    theta = c(THETA1 = "TVCL", THETA2 = "TVV1", THETA3 = "TVQ", THETA4 = "TVV2", THETA5 = "TVKA",
              TVCL = "TVCL", TVV1 = "TVV1", TVQ = "TVQ", TVV2 = "TVV2", TVKA = "TVKA"),
    omega = c(`OMEGA(1,1)` = "ETA_CL", `OMEGA(2,2)` = "ETA_V1",
              `OMEGA(3,3)` = "ETA_Q", `OMEGA(4,4)` = "ETA_V2", `OMEGA(5,5)` = "ETA_KA",
              omega_1 = "ETA_CL", omega_2 = "ETA_V1", omega_3 = "ETA_Q",
              omega_4 = "ETA_V2", omega_5 = "ETA_KA",
              ETA_CL = "ETA_CL", ETA_V1 = "ETA_V1", ETA_Q = "ETA_Q",
              ETA_V2 = "ETA_V2", ETA_KA = "ETA_KA",
              eta.cl = "ETA_CL", eta.v1 = "ETA_V1", eta.q = "ETA_Q",
              eta.v2 = "ETA_V2", eta.ka = "ETA_KA"),
    sigma = c(`SIGMA(1,1)` = "PROP_ERR", PROP_ERR = "PROP_ERR")
  )
)

normalize_param <- function(param_name, type, model) {
  map <- param_map[[model]]
  if (is.null(map)) return(param_name)
  type_map <- map[[type]]
  if (is.null(type_map)) return(param_name)
  mapped <- type_map[param_name]
  if (is.na(mapped)) return(param_name)
  unname(mapped)
}

# ---------------------------------------------------------------------------
# Collect all results
# ---------------------------------------------------------------------------

parse_scenario_name <- function(scenario) {
  # Model name may contain underscores; size is "small" or "medium"
  m <- regmatches(scenario, regexec("^(.+)_(small|medium|large)_(sparse|dense|mixed)$", scenario))[[1]]
  if (length(m) == 0) return(NULL)
  list(model = m[2], size = m[3], sampling = m[4])
}

all_rows <- list()

for (engine in c("julia", "ferx", "nonmem", "nlmixr2")) {
  engine_dir <- file.path(results_dir, engine)
  if (!dir.exists(engine_dir)) next

  for (scenario in list.dirs(engine_dir, full.names = FALSE, recursive = FALSE)) {
    scenario_dir <- file.path(engine_dir, scenario)
    parsed <- parse_scenario_name(scenario)
    if (is.null(parsed)) next
    if (!(parsed$model %in% names(true_params))) next

    df <- switch(engine,
      julia   = parse_julia(scenario_dir),
      ferx    = parse_ferx(scenario_dir),
      nonmem  = parse_nonmem(scenario_dir),
      nlmixr2 = parse_julia(scenario_dir)
    )
    if (is.null(df) || nrow(df) == 0) next

    # Normalize parameter names
    df$parameter <- mapply(normalize_param, df$parameter, df$type, parsed$model)

    df$engine   <- engine
    df$model    <- parsed$model
    df$size     <- parsed$size
    df$sampling <- parsed$sampling
    df$scenario <- scenario

    all_rows[[length(all_rows) + 1]] <- df
  }
}

if (length(all_rows) == 0) {
  cat("No results found. Run the experiment first.\n")
  quit(status = 1)
}

estimates <- bind_rows(all_rows)

# Join with true values
estimates <- estimates %>%
  left_join(true_df, by = c("model", "parameter", "type")) %>%
  filter(!is.na(true_value)) %>%
  mutate(
    relative_error = (estimate - true_value) / true_value,
    engine = factor(engine, levels = c("julia", "ferx", "nonmem", "nlmixr2"),
                    labels = c("Julia", "Ferx (Rust)", "NONMEM", "nlmixr2"))
  )

cat(sprintf("Collected %d parameter estimates across %d scenarios\n",
            nrow(estimates), length(unique(estimates$scenario))))

# ---------------------------------------------------------------------------
# Plot: parameter estimates vs true value (ratio)
# ---------------------------------------------------------------------------

# Create label for facets
estimates <- estimates %>%
  mutate(
    param_label = paste0(parameter, " (", type, ")"),
    size_sampling = paste0(size, " / ", sampling)
  )

# Plot 1: Facet by model and parameter, color by engine
p1 <- ggplot(estimates, aes(x = size_sampling, y = estimate / true_value,
                             color = engine, shape = engine)) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "grey40") +
  geom_point(size = 2.5, position = position_dodge(width = 0.5), alpha = 0.8) +
  facet_grid(parameter ~ model, scales = "free_y", labeller = label_wrap_gen(width = 12)) +
  scale_color_manual(values = c("Julia" = "#4063D8", "Ferx (Rust)" = "#E5531A",
                                 "NONMEM" = "#2CA02C", "nlmixr2" = "#9467BD")) +
  labs(
    title = "Parameter Recovery: Estimate / True Value",
    subtitle = "Dashed line = perfect recovery (ratio = 1)",
    x = "Dataset (size / sampling)",
    y = "Estimate / True Value",
    color = "Engine",
    shape = "Engine"
  ) +
  theme_bw(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
    strip.text = element_text(size = 8),
    legend.position = "bottom",
    plot.title = element_text(face = "bold")
  )

# Save with dynamic height based on number of parameters
n_params <- length(unique(estimates$parameter))
n_models <- length(unique(estimates$model))
plot_height <- 2 + n_params * 1.5
plot_width  <- 3 + n_models * 3

ggsave(file.path(analysis_dir, "parameter_comparison.png"), p1,
       width = min(plot_width, 20), height = min(plot_height, 24), dpi = 150)
cat("Saved: analysis/parameter_comparison.png\n")

# Plot 2: Boxplot of relative error by engine (across all scenarios)
p2 <- ggplot(estimates, aes(x = engine, y = relative_error, fill = engine)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
  geom_boxplot(alpha = 0.7, outlier.size = 1.5) +
  facet_wrap(~ type, scales = "free_y", ncol = 3) +
  scale_fill_manual(values = c("Julia" = "#4063D8", "Ferx (Rust)" = "#E5531A",
                                "NONMEM" = "#2CA02C", "nlmixr2" = "#9467BD")) +
  labs(
    title = "Relative Error by Engine and Parameter Type",
    subtitle = "(Estimate - True) / True across all scenarios",
    x = NULL,
    y = "Relative Error",
    fill = "Engine"
  ) +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "bottom",
    plot.title = element_text(face = "bold")
  )

ggsave(file.path(analysis_dir, "relative_error_boxplot.png"), p2,
       width = 10, height = 5, dpi = 150)
cat("Saved: analysis/relative_error_boxplot.png\n")

# Plot 3: Dot plot per model — estimate vs true for each parameter
p3 <- ggplot(estimates, aes(x = true_value, y = estimate, color = engine, shape = engine)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey40") +
  geom_point(size = 2, alpha = 0.7) +
  facet_wrap(~ model, scales = "free", ncol = 2) +
  scale_color_manual(values = c("Julia" = "#4063D8", "Ferx (Rust)" = "#E5531A",
                                 "NONMEM" = "#2CA02C", "nlmixr2" = "#9467BD")) +
  labs(
    title = "Estimated vs True Parameter Values",
    subtitle = "Dashed line = identity (perfect recovery)",
    x = "True Value",
    y = "Estimated Value",
    color = "Engine",
    shape = "Engine"
  ) +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "bottom",
    plot.title = element_text(face = "bold")
  )

ggsave(file.path(analysis_dir, "estimated_vs_true.png"), p3,
       width = 10, height = 8, dpi = 150)
cat("Saved: analysis/estimated_vs_true.png\n")

# Write raw data for further analysis
write.csv(estimates, file.path(analysis_dir, "parameter_estimates.csv"), row.names = FALSE)
cat("Saved: analysis/parameter_estimates.csv\n")

# ---------------------------------------------------------------------------
# Plot 4: Runtime comparison
# ---------------------------------------------------------------------------

# Collect runtimes from all engines
runtime_rows <- list()

for (engine in c("julia", "ferx", "nonmem", "nlmixr2")) {
  engine_dir <- file.path(results_dir, engine)
  if (!dir.exists(engine_dir)) next

  for (scenario in list.dirs(engine_dir, full.names = FALSE, recursive = FALSE)) {
    scenario_dir <- file.path(engine_dir, scenario)
    parsed <- parse_scenario_name(scenario)
    if (is.null(parsed)) next

    rt <- NA_real_

    if (engine %in% c("julia", "nlmixr2")) {
      sf <- file.path(scenario_dir, "summary.txt")
      if (file.exists(sf)) {
        lines <- readLines(sf)
        m <- grep("^runtime_seconds=", lines, value = TRUE)
        if (length(m) > 0) rt <- as.numeric(sub("^runtime_seconds=", "", m[1]))
      }
    } else if (engine == "ferx") {
      tf <- list.files(scenario_dir, pattern = "-timing\\.txt$", full.names = TRUE)
      if (length(tf) > 0) {
        lines <- readLines(tf[1])
        m <- grep("^elapsed_seconds=", lines, value = TRUE)
        if (length(m) > 0) rt <- as.numeric(sub("^elapsed_seconds=", "", m[1]))
      }
    } else if (engine == "nonmem") {
      lf <- file.path(scenario_dir, "run.lst")
      if (file.exists(lf)) {
        content <- readLines(lf)
        est <- grep("Elapsed estimation\\s+time", content, value = TRUE)
        cov <- grep("Elapsed covariance\\s+time", content, value = TRUE)
        t_est <- if (length(est) > 0) as.numeric(str_extract(est[1], "[\\d.]+")) else 0
        t_cov <- if (length(cov) > 0) as.numeric(str_extract(cov[1], "[\\d.]+")) else 0
        rt <- t_est + t_cov
      }
    }

    if (!is.na(rt)) {
      runtime_rows[[length(runtime_rows) + 1]] <- data.frame(
        engine   = engine,
        model    = parsed$model,
        size     = parsed$size,
        sampling = parsed$sampling,
        scenario = scenario,
        runtime  = rt,
        stringsAsFactors = FALSE
      )
    }
  }
}

if (length(runtime_rows) > 0) {
  runtimes <- bind_rows(runtime_rows) %>%
    mutate(
      engine = factor(engine, levels = c("julia", "ferx", "nonmem", "nlmixr2"),
                      labels = c("Julia", "Ferx (Rust)", "NONMEM", "nlmixr2")),
      size_sampling = paste0(size, " / ", sampling)
    )

  p4 <- ggplot(runtimes, aes(x = size_sampling, y = runtime, fill = engine)) +
    geom_col(position = position_dodge(width = 0.7), width = 0.6, alpha = 0.85) +
    facet_wrap(~ model, scales = "free_y", ncol = 2) +
    scale_fill_manual(values = c("Julia" = "#4063D8", "Ferx (Rust)" = "#E5531A",
                                  "NONMEM" = "#2CA02C", "nlmixr2" = "#9467BD")) +
    scale_y_log10() +
    labs(
      title = "Runtime Comparison (estimation + covariance)",
      x = "Dataset (size / sampling)",
      y = "Runtime (seconds, log scale)",
      fill = "Engine"
    ) +
    theme_bw(base_size = 12) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
      legend.position = "bottom",
      plot.title = element_text(face = "bold")
    )

  ggsave(file.path(analysis_dir, "runtime_comparison.png"), p4,
         width = 12, height = 8, dpi = 150)
  cat("Saved: analysis/runtime_comparison.png\n")

  write.csv(runtimes, file.path(analysis_dir, "runtimes.csv"), row.names = FALSE)
  cat("Saved: analysis/runtimes.csv\n")
}
