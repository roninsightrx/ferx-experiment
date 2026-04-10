library(tidyverse)

res <- read.csv(file = "analysis/parameter_estimates.csv")

limit <- 3

res |> 
  filter(engine == "nlmixr2", type == "theta")

parsed <- res |>
  filter(type == "theta") |>
  mutate(rel_est = estimate / true_value) |>
  # mutate(rel_est = ifelse(rel_est > limit, limit, rel_est)) |>
  # mutate(rel_est = ifelse(rel_est < -limit, -limit, rel_est)) |>
  mutate(parameter = ifelse(parameter == "TVV", "TVV1", parameter)) |>
  mutate(scenario_short = stringr::str_replace_all(scenario, "_(sparse|mixed|dense)", ""))

parsed |>
  ggplot(aes(x = scenario_short, y = rel_est, colour = engine)) +
    geom_point(alpha = 1) +
    scale_y_log10(limits = c(0.3, 3)) + # one outlier from nlmixr2 fall off!
    geom_hline(yintercept = 1, linetype = "dotted") +
    theme_bw() +
    facet_grid(sampling ~ parameter) +
    coord_flip()

parsed |>
  group_by(sampling, engine) |>
  summarise(
    nRMSE = irxreports::nrmse(true_value, estimate),
    MAPE = 100 * irxreports::mape(true_value, estimate)
  ) |>
  ggplot(aes(x = sampling, fill = engine, y=MAPE)) +
    geom_col(position = "dodge") +
    xlab("")

parsed |>
  arrange(relative_error) |>
  slice(1:20)

ggsave("analysis/results.pdf", width = 12, height = 8)


## Speed
speed <- read.csv(file = "analysis/summary.csv") |>
  dplyr::filter(!stringr::str_detect(.data$scenario, "mm"))
speed_summ <- speed |>
  select(scenario, engine, sampling, runtime_seconds) |>
  group_by(scenario) |>
  mutate(ref_time = runtime_seconds[.data$engine == "nonmem"]) |>
  mutate(rel_time = runtime_seconds / ref_time) |>
  mutate(scenario_short = stringr::str_replace_all(scenario, "_(sparse|mixed|dense)", "")) |>
  filter(engine != "nonmem")

speed_summ |>
  ggplot(aes(x = scenario_short, y = rel_time, fill = engine)) +
    geom_col(position = "dodge") +
    coord_flip() +
    geom_hline(yintercept = 1) +
    scale_y_log10() +
    facet_grid(sampling ~ .)
  
speed_summ |>
  group_by(engine, sampling) |>
  summarise(
    mean = mean(rel_time)
  ) |>
  ggplot(aes(x = engine, y = mean, fill = engine)) +
    geom_col(position = "dodge") +
    coord_flip() +
    geom_hline(yintercept = 1) +
    scale_y_log10() +
    facet_grid(sampling ~ .)
  
  
