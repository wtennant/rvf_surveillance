# plot_dt_forecast_seroprev.R: plot the output of a set
# of model forecasts from a model fitted to the seroprevalence
# data degraded in time. This includes uncertainty for
# both the forecasting and fitting periods.

# Clear the workspace.
rm(list = ls())

# Load data manipulation and visualisation libraries.
library(tidyr)
library(dplyr)
library(ggplot2)
library(data.table)
library(lubridate)

# Load in our favourite ggplot theme.
source("gg_theme.R")

# Define the time-horizon of forecasting.
forecast_horizon <- years(3)

# Define the desired trajectory to visualise.
trajectory <- 0

# Define the list of waiting times to visualise.
waiting_times <- c(3, 4, 6, 12, 18, 24, 36, 72)

# Define the baseline file path.
base_forecast_dir <- "../cpp/model_forecasting/out/data_2008/degrade_time/"

# Define the intervals to calculate for the summary statistic.
# Define these in increasing order.
summary_intervals <- c(0, 0.5, 0.95)
names(summary_intervals) <- ifelse(
  summary_intervals < 1e-6,
  "Median",
  paste0(
    round(100 * summary_intervals),
    "% credible interval"
  )
)

# Create space to store the simulated data and
# survey data and trajectory data.
sim <- data.frame()
sero <- data.frame()
true_sim <- data.frame()

# Append a leading zero to the trajectory if necessary.
trajectory <- sprintf("%.2d", trajectory)

# Load in the original trajectory used to generate synthetic data.
one_true_sim <- fread(
  file = paste0(
    gsub(
      "out", "in", gsub("forecasting", "fitting", base_forecast_dir)
    ),
    "trajectory_",
    trajectory, "/true_simulation.csv"
  ),
  header = TRUE,
  nThread = 1
)

# Summarise seroprevalence across age groups and bind
# into data frame containing all true simulations.
true_sim <- one_true_sim %>%
  group_by(TIME, ISLAND_ID) %>%
  reframe(across(.cols = S:R, .fns = sum)) %>%
  mutate(TRAJ_ID = trajectory) %>%
  bind_rows(true_sim, .)

# Load in the forecasted trajectory.
# Define the complete forecast directory.
forecast_dir <- paste0(
  base_forecast_dir, "trajectory_", trajectory, "/"
)

# Load in the alread summarised data.
one_sim <- fread(
  file = paste0(forecast_dir, "combined_sim.csv"),
  header = TRUE,
  nThread = 1
) %>%
  mutate(
    TRAJ_ID = trajectory,
    WAIT_ID = 0
  )

# Combine into the overall data frame containined simulated info.
sim <- rbind(
  sim,
  one_sim
)

# For every waiting time...
for (waiting_time in waiting_times) {
  # Append a leading zero to the waiting time if necessary.
  waiting_time <- sprintf("%.2d", waiting_time)

  # Define the complete forecast directory.
  forecast_dir <- paste0(
    base_forecast_dir, "trajectory_",
    trajectory, "/waiting_time_", waiting_time, "/"
  )

  # Load in the alread summarised data.
  one_sim <- fread(
    file = paste0(forecast_dir, "combined_sim.csv"),
    header = TRUE,
    nThread = 1
  ) %>%
    mutate(
      TRAJ_ID = trajectory,
      WAIT_ID = waiting_time
    )

  # Combine into the overall data frame containined simulated info.
  sim <- rbind(
    sim,
    one_sim
  )

  # Load in the survey data.
  one_sero <- fread(
    file = paste0(
      gsub(
        "out", "in",
        gsub("model_forecasting", "model_fitting", forecast_dir)
      ),
      "seroprev.csv"
    ),
    header = TRUE,
    nThread = 1
  ) %>%
    mutate(
      TRAJ_ID = trajectory,
      WAIT_ID = waiting_time
    )

  # Combine in the data set for all survey data.
  sero <- rbind(
    one_sero,
    sero
  )
}

# Calculate the total proportion of immune at each time point.
sim <- sim %>%
  mutate(
    PROP_R = R / (S + E + I + R)
  )
true_sim <- true_sim %>%
  mutate(
    PROP_R = R / (S + E + I + R)
  )

# Collect the metrics of interest into long-format.
sim <- sim %>%
  pivot_longer(PROP_R, names_to = "METRIC_NAME", values_to = "METRIC_VALUE")
true_sim <- true_sim %>%
  pivot_longer(PROP_R, names_to = "METRIC_NAME", values_to = "METRIC_VALUE")

# Load in the complete NDVI data and format.
ndvi <- fread("../cpp/model_fitting/in/data_2008/ndvi.csv", header = TRUE) %>%
  mutate(DATE = as.Date(DATE)) %>%
  group_by(ISLAND_ID) %>%
  mutate(TIME = 0:(n() - 1))

# Join the NDVI data into the simulation information.
sim <- sim %>%
  left_join(ndvi, by = c("ISLAND_ID", "TIME"), relationship = "many-to-one")
true_sim <- true_sim %>%
  left_join(ndvi, by = c("ISLAND_ID", "TIME"), relationship = "many-to-one")

# Calculate summary statistics for the proportions.
summary_sim <- sim %>%
  group_by(WAIT_ID, DATE, ISLAND_ID, METRIC_NAME) %>%
  reframe(
    METRIC_VALUE_DOWN = quantile(
      METRIC_VALUE,
      probs = 0.5 - summary_intervals / 2,
      na.rm = TRUE
    ),
    METRIC_VALUE_UP = quantile(
      METRIC_VALUE,
      probs = 0.5 + summary_intervals / 2,
      na.rm = TRUE
    ),
    METRIC_QUAN_LOW = 0.5 - summary_intervals / 2,
    METRIC_QUAN_UP = 0.5 + summary_intervals / 2,
    METRIC_CRINT = names(summary_intervals)
  )

# For the survey data, compute the dates that the surveys occurred.
sero <- sero %>%
  mutate(
    YEAR_START = ifelse(
      EPI_MONTH == 13,
      EPI_YEAR_START,
      ifelse(EPI_MONTH <= 6, EPI_YEAR_START, EPI_YEAR_END)
    ),
    YEAR_END = ifelse(EPI_MONTH == 13, EPI_YEAR_END, YEAR_START),
    MONTH_START = ifelse(EPI_MONTH == 13, 7, ((EPI_MONTH + 5) %% 12) + 1),
    MONTH_END = ifelse(EPI_MONTH == 13, 6, MONTH_START),
    DAY_START = 1,
    DAY_END = 28,
    DATE_START = as.Date(paste(YEAR_START, MONTH_START, DAY_START, sep = "-")),
    DATE_END = as.Date(paste(YEAR_END, MONTH_END, DAY_END, sep = "-"))
  ) %>%
  select(TRAJ_ID, WAIT_ID, ISLAND_ID, DATE_START, DATE_END) %>%
  unique()

# Define the ordering of island IDs as a factor.
island_id_levels <- c("1", "3", "0", "2")

# Convert the islands to a factor.
summary_sim <- summary_sim %>%
  mutate(ISLAND_ID = factor(ISLAND_ID, levels = island_id_levels))
sero <- sero %>%
  mutate(ISLAND_ID = factor(ISLAND_ID, levels = island_id_levels))
true_sim <- true_sim %>%
  mutate(ISLAND_ID = factor(ISLAND_ID, levels = island_id_levels))

# Define links between island indices and island names.
island_labels <- c(
  "1" = "Grande Comore",
  "3" = "Mohéli",
  "0" = "Anjouan",
  "2" = "Mayotte"
)

# Defiene labels for the waiting times.
wait_id_labels <- paste0(
  "Survey every\n",
  as.numeric(unique(sero$WAIT_ID)),
  " months"
)
wait_id_labels <- c(
  wait_id_labels,
  "Outbreak\nscenario"
)
names(wait_id_labels) <- c(unique(sero$WAIT_ID), 0)

# Plot seroprevalence over time.
gg_seroprev <- summary_sim %>%
  mutate(GROUP = factor(paste(
    WAIT_ID, ISLAND_ID, METRIC_NAME, METRIC_CRINT
  ))) %>%
  filter(METRIC_NAME == "PROP_R") %>%
  filter(!is.na(METRIC_VALUE_DOWN), !is.na(DATE)) %>%
  filter(DATE <= max(sero$DATE_END, na.rm = TRUE) + forecast_horizon) %>%
  mutate(
    PERIOD = ifelse(DATE <= max(sero$DATE_END, na.rm = TRUE), "Surveillance period", "Forecasting period"),
    PERIOD = factor(PERIOD, levels = c("Surveillance period", "Forecasting period"))
  ) %>%
  ggplot(.) +
  geom_rect(
    data = sero %>%
      mutate(
        PERIOD = "Surveillance period",
        PERIOD = factor(PERIOD, levels = c("Surveillance period", "Forecasting period"))
      ),
    mapping = aes(
      xmin = DATE_START, xmax = DATE_END, linetype = "SURVEY"
    ),
    ymin = -Inf, ymax = Inf, colour = NA, fill = "grey90"
  ) +
  geom_ribbon(mapping = aes(
    x = DATE, ymin = METRIC_VALUE_DOWN, ymax = METRIC_VALUE_UP,
    fill = ISLAND_ID, alpha = METRIC_CRINT, group = GROUP
  ), colour = NA) +
  geom_line(
    data = . %>% filter(
      METRIC_CRINT == "Median",
      !((WAIT_ID == 0) & (DATE <= max(sero$DATE_END)))
    ),
    mapping = aes(
      x = DATE, y = METRIC_VALUE_DOWN,
      colour = ISLAND_ID, alpha = METRIC_CRINT,
      group = GROUP
    )
  ) +
  geom_line(
    data = filter(true_sim, METRIC_NAME == "PROP_R") %>%
      mutate(
        PERIOD = "Surveillance period",
        PERIOD = factor(PERIOD, levels = c("Surveillance period", "Forecasting period"))
      ),
    mapping = aes(
      x = DATE, y = METRIC_VALUE, colour = ISLAND_ID, linewidth = "TRUE"
    ),
    linetype = "dashed"
  ) +
  scale_x_date(
    "Calendar year",
    date_breaks = "1 year",
    date_labels = "%Y"
  ) +
  scale_y_continuous(
    "Percentage of the livestock population IgG-seropositive to RVFV",
    labels = scales::percent,
    limits = c(0, 1),
    breaks = c(0, 0.5, 1),
    minor_breaks = c(0.25, 0.75)
  ) +
  scale_colour_brewer(
    "Island", palette = "Set1", labels = island_labels, guide = "none"
  ) +
  scale_fill_brewer("Island", palette = "Pastel1", labels = island_labels) +
  scale_alpha_ordinal(
    "Model simulations",
    limits = names(summary_intervals),
    range = c(0.65, 0.25)
  ) +
  scale_linetype_manual(
    "Seroprevalence\nsurvey",
    values = c("SURVEY" = "solid"),
    labels = c("SURVEY" = "Time-window\nconducted")
  ) +
  scale_linewidth_manual(
    "Outbreak scenario",
    values = c("TRUE" = 0.5),
    labels = c("TRUE" = "Used to generate\nsets of seroprevalence\nsurveys with different\nfrequency")
  ) +
  facet_grid(
    WAIT_ID ~ PERIOD,
    space = "free_x",
    scales = "free_x",
    labeller = labeller(WAIT_ID = wait_id_labels)
  ) +
  gg_theme +
  theme(
    legend.position = "right",
    panel.border = element_rect(colour = "black", fill = NA)
  ) +
  guides(
    y = guide_axis(minor.ticks = TRUE),
    fill = guide_legend(order = 3),
    alpha = guide_legend(order = 4),
    linewidth = guide_legend(order = 1),
    linetype = guide_legend(order = 2)
  )

# Build the figure.
gg_seroprev <- ggplotGrob(gg_seroprev)

# Get where the guide box info is located.
guide_box_idx <- grep("guide-box-right", gg_seroprev$layout$name)

# The legends should be in an expected order...
# Reduce the width of the 2nd legend.
gg_seroprev$grobs[guide_box_idx][[1]]$grobs[2][[1]]$grobs[2][[1]]$width <- 0.2 *
  gg_seroprev$grobs[guide_box_idx][[1]]$grobs[2][[1]]$grobs[2][[1]]$width

# Eliminate the rectangle for the median in the 4th legend.
gg_seroprev$grobs[guide_box_idx][[1]]$grobs[4][[1]]$grobs[2][[1]] <- zeroGrob()

# Store the figure to file.
filename <- paste0("fig_dt_forecast_seroprev_", trajectory)
ggsave(
  filename = paste0(filename, ".png"),
  plot = gg_seroprev, path = "figures",
  width = 12, height = 15, scale = 1.0, dpi = 300
)
ggsave(
  filename = paste0(filename, ".pdf"),
  plot = gg_seroprev, path = "figures",
  width = 12, height = 15, scale = 1.0, dpi = 300
)

# Calculate the proportion of simulations which experience
# an outbreak each epidemiological year during the surveillance period.
prop_outbreak_df <- sim %>%
  filter(DATE < max(sero$DATE_START)) %>%
  mutate(
    EPI_YEAR = ifelse(MONTH >= 7, YEAR, YEAR - 1),
    N = S + E + I + R
  ) %>%
  group_by(WAIT_ID, SAMPLE_ID, ISLAND_ID, EPI_YEAR) %>%
  reframe(INF = sum(E) / mean(N)) %>%
  group_by(WAIT_ID, ISLAND_ID, EPI_YEAR) %>%
  reframe(
    PROP_NO_OUTBREAK = mean(INF < 0.01),
    PROP_MINOR_OUTBREAK = mean(INF >= 0.01 & INF < 0.1),
    PROP_MAJOR_OUTBREAK = mean(INF >= 0.1)
  )

# Also calculate the number of minor and major outbreaks
# over the surveillance period.
n_outbreaks_df <- sim %>%
  filter(DATE < max(sero$DATE_START)) %>%
  mutate(
    EPI_YEAR = ifelse(MONTH >= 7, YEAR, YEAR - 1),
    N = S + E + I + R
  ) %>%
  group_by(WAIT_ID, SAMPLE_ID, ISLAND_ID, EPI_YEAR) %>%
  reframe(INF = sum(E) / mean(N)) %>%
  group_by(WAIT_ID, SAMPLE_ID, ISLAND_ID) %>%
  reframe(
    MINOR_OUTBREAK = sum(INF >= 0.01 & INF < 0.1),
    MAJOR_OUTBREAK = sum(INF >= 0.1)
  ) %>%
  pivot_longer(
    cols = MINOR_OUTBREAK:MAJOR_OUTBREAK,
    names_to = "OUTBREAK_TYPE",
    values_to = "N_OUTBREAKS"
  ) %>%
  group_by(WAIT_ID, ISLAND_ID, OUTBREAK_TYPE) %>%
  reframe(
    MEDIAN = median(N_OUTBREAKS),
    LOWER_95 = quantile(N_OUTBREAKS, probs = 0.025),
    UPPER_95 = quantile(N_OUTBREAKS, probs = 0.975)
  )
