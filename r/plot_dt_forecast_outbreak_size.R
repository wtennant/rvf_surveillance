# plot_dt_forecast_outbreak_size.R: plot the expected number of infections
# of model forecasts from a model fitted to the seroprevalence
# data degraded in time.

# Clear the workspace.
rm(list = ls())

# Load data manipulation and visualisation libraries.
library(tidyr)
library(dplyr)
library(ggplot2)
library(data.table)
library(lubridate)
library(ggridges)

# Load in our favourite ggplot theme.
source("gg_theme.R")

# Define the desired trajectories to visualise.
trajectories <- 0:4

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

# For each trajectory...
for (trajectory in trajectories){

  # Append a leading zero to the trajectory if necessary.
  trajectory <- sprintf("%.2d", trajectory)

  # Load in the forecasted trajectory.
  # Define the complete forecast directory.
  forecast_dir <- paste0(
    base_forecast_dir, "trajectory_", trajectory, "/"
  )

  # Load in the already summarised data.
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
  }
}

# Calculate the total proportion of immune at each time point.
sim <- sim %>%
  mutate(
    PROP_R = R / (S + E + I + R)
  )

# Collect the metrics of interest into long-format.
sim <- sim %>%
  pivot_longer(PROP_R, names_to = "METRIC_NAME", values_to = "METRIC_VALUE")

# Load in the complete NDVI data and format.
ndvi <- fread("../cpp/model_fitting/in/data_2008/ndvi.csv", header = TRUE) %>%
  mutate(DATE = as.Date(DATE)) %>%
  group_by(ISLAND_ID) %>%
  mutate(TIME = 0:(n() - 1))

# Join the NDVI data into the simulation information.
sim <- sim %>%
  left_join(ndvi, by = c("ISLAND_ID", "TIME"), relationship = "many-to-one")

# Define the ordering of island IDs as a factor.
island_id_levels <- c("1", "3", "0", "2")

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
  as.numeric(unique(sim$WAIT_ID)),
  " months"
)
wait_id_labels <- c(
  wait_id_labels,
  NA, NA  # Buff out for visualisation purposes.
)
names(wait_id_labels) <- c(unique(sim$WAIT_ID), 0, 1)

# Get the date after forecasting started.
last_sero_date <- fread(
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
  ) %>%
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
  unique() %>%
  tail(n = 1) %>%
  .$DATE_END

# Which simulation time is associated with the start of forecasting?
first_forecasting_time <- sim$TIME[which.max(sim$DATE > last_sero_date)]

# Number of population infected per island each (epi) year?
inf <- sim %>%
  mutate(
    FORECAST_TIME = TIME - first_forecasting_time,
    FORECAST_YEAR = FORECAST_TIME %/% 48
  ) %>%
  filter(FORECAST_YEAR >= 0, FORECAST_YEAR <= 2) %>%
  group_by(TRAJ_ID, WAIT_ID, SAMPLE_ID, FORECAST_YEAR, ISLAND_ID) %>%
  reframe(INF = sum(E), N = mean(S + E + I + R)) %>%
  mutate(FORECAST_NAME = paste0(
    "Forecast period: ",
    FORECAST_YEAR, "\u2013", FORECAST_YEAR + 1, " years"
  )) %>%
  mutate(
    ISLAND_ID = factor(ISLAND_ID, levels = names(island_labels))
  )

# Create the visualisation.
gg_inf <- inf %>%
  ggplot() +
  geom_density_ridges(
    data = ~ filter(., WAIT_ID != "0"),
    mapping = aes(
      x = INF,
      y = paste(TRAJ_ID, WAIT_ID),
      fill = WAIT_ID,
      height = after_stat(ndensity)
    ),
    scale = 1.5,
    colour = "grey75",
    rel_min_height = 0.05,
    bandwidth = 0.15
  ) +
  geom_density_ridges(
    data = ~ filter(., WAIT_ID == "0"),
    mapping = aes(
      x = INF,
      y = paste(TRAJ_ID, WAIT_ID),
      height = after_stat(ndensity),
      alpha = "Test"
    ),
    scale = 1.5/8,
    colour = "grey75",
    fill = "black",
    rel_min_height = 0.05,
    bandwidth = 0.15
  ) +
  scale_x_continuous(
    "Forecasted number of livestock infections",
    trans = scales::pseudo_log_trans(sigma = 1e-1, base = 10),
    breaks = c(0, 10^(0:5)),
    labels = c(0, scales::number(10^(0:5), big.mark = "")),
    minor_breaks = rep(seq(2, 10, by = 2), each = 7) * 10^(0:6)
  ) +
  scale_y_discrete(
    "Inferred outbreak scenario",
    breaks = paste(sprintf("%.2d", trajectories), names(wait_id_labels)[floor(length(wait_id_labels) / 2)]),
    labels = sprintf("%.2d", trajectories),
    limits = paste(rep(sprintf("%.2d", trajectories), each = length(wait_id_labels)), names(wait_id_labels)),
    expand = c(0, 0)
  ) +
  scale_fill_brewer(
    "Time period between seroprevalence surveys",
    palette = "YlGnBu",
    labels = gsub("\n", " ", gsub(
      "Survey every\n", "",
      wait_id_labels
    )),
    direction = -1
  ) +
  scale_alpha_manual(
    "",
    values = 1,
    labels = "Outbreak scenario"
  ) +
  facet_grid(
    FORECAST_NAME ~ ISLAND_ID,
    labeller = labeller(
      ISLAND_ID = island_labels
    ),
    axes = "all_x",
    axis.labels = "margins"
  ) +
  gg_theme +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
    axis.line.y = element_blank()
  ) +
  guides(
    x = guide_axis(minor.ticks = TRUE),
    fill = guide_legend(
      title.position = "top",
      nrow = 2,
      byrow = TRUE,
      order = 1
    ),
    alpha = guide_legend(
      title.position = "top",
      order = 2
    )
  )

# Eliminate y-axis details if there is only one trajectory being plotted.
if (length(trajectories) == 1) {
  gg_inf <- gg_inf +
    theme(
      axis.text.y = element_blank(),
      axis.title.y = element_blank(),
      axis.ticks.y = element_blank()
    )
}

# Save the figure. Adjust the height depending on the number of trajectories being visualised.
filename <- paste0("fig_dt_forecast_outbreak_size_", paste0(sprintf("%.2d", trajectories), collapse = "_"))
ggsave(
  filename = paste0(filename, ".png"), plot = gg_inf,
  path = "figures",
  width = 11, height = ifelse(length(trajectories) == 1, 11, 14), scale = 1.0, dpi = 300
)
ggsave(
  filename = paste0(filename, ".pdf"), plot = gg_inf,
  path = "figures",
  width = 11, height = ifelse(length(trajectories) == 1, 11, 14), scale = 1.0, dpi = 300
)

# Summarise and format the data giving the mean predicted infections and probability of an outbreak.
summary_df <- inf %>%
  group_by(TRAJ_ID, ISLAND_ID, WAIT_ID, FORECAST_YEAR) %>%
  reframe(
    MEDIAN = round(median(INF)),
    LOWER_95 = round(quantile(INF, probs = 0.025)),
    UPPER_95 = round(quantile(INF, probs = 0.975)),
    PROP_NO_OUTBREAK = mean(INF / N < 0.01),
    PROP_MINOR_OUTBREAK = mean((INF / N >= 0.01) & (INF / N < 0.1)),
    PROP_MAJOR_OUTBREAK = mean(INF / N >= 0.1)
  ) %>%
  mutate(
    ISLAND_ID = island_labels[ISLAND_ID],
    WAIT_ID = ifelse(WAIT_ID == "0", "Outbreak scenario", as.character(as.numeric(WAIT_ID)))
  ) %>%
  rename(
    OUTBREAK_SCENARIO_ID = TRAJ_ID,
    SURVEY_FREQ = WAIT_ID
  )

# Write the summary data to file.
fwrite(
  summary_df,
  file = "data/dt_forecast_outbreak_size.csv",
  sep = ",",
  encoding = "UTF-8"
)
