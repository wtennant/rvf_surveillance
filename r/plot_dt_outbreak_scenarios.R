# plot_dt_outbreak_scenarios.R: plot the outbreak scenarios used to generate
# synthetic seroprevalence surveys conducted at different time intervals.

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

# Define the desired trajectories to visualise.
trajectories <- 0:4

# Define the baseline file path.
base_forecast_dir <- "../cpp/model_forecasting/out/data_2008/degrade_time/"

# Create space to store the simulated data.
true_sim <- data.frame()

# For every outbreak scenario...
for (trajectory in trajectories) {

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

}

# Calculate the total proportion of immune at each time point.
true_sim <- true_sim %>%
  mutate(
    PROP_R = R / (S + E + I + R)
  )

# Collect the metrics of interest into long-format.
true_sim <- true_sim %>%
  pivot_longer(PROP_R, names_to = "METRIC_NAME", values_to = "METRIC_VALUE")

# Load in the complete NDVI data and format.
ndvi <- fread("../cpp/model_fitting/in/data_2008/ndvi.csv", header = TRUE) %>%
  mutate(DATE = as.Date(DATE)) %>%
  group_by(ISLAND_ID) %>%
  mutate(TIME = 0:(n() - 1))

# Join the NDVI data into the simulation information.
true_sim <- true_sim %>%
  left_join(ndvi, by = c("ISLAND_ID", "TIME"), relationship = "many-to-one")

# Define the ordering of island IDs as a factor.
island_id_levels <- c("1", "3", "0", "2")

# Convert the islands to a factor.
true_sim <- true_sim %>%
  mutate(ISLAND_ID = factor(ISLAND_ID, levels = island_id_levels))

# Define links between island indices and island names.
island_labels <- c(
  "1" = "Grande Comore",
  "3" = "Mohéli",
  "0" = "Anjouan",
  "2" = "Mayotte"
)

# Plot seroprevalence over time.
gg_seroprev <- true_sim %>%
  filter(METRIC_NAME == "PROP_R") %>%
  ggplot() +
  geom_line(
    mapping = aes(
      x = DATE, y = METRIC_VALUE, colour = ISLAND_ID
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
    "Island", palette = "Set1", labels = island_labels
  ) +
  facet_wrap(
    . ~ TRAJ_ID,
    ncol = 1,
    strip.position = "right",
    labeller = labeller(TRAJ_ID = \(x) paste("Outbreak scenario:", x))
  ) +
  gg_theme +
  theme(
    panel.border = element_rect(colour = "black", fill = NA)
  ) +
  guides(
    y = guide_axis(minor.ticks = TRUE),
    colour = guide_legend(title.position = "top")
  )

# Store the figure to file.
filename <- paste0("fig_dt_outbreak_scenarios_", paste0(sprintf("%.2d", trajectories), collapse = "_"))
ggsave(
  filename = paste0(filename, ".png"),
  plot = gg_seroprev, path = "figures",
  width = 10, height = 12, scale = 1.0, dpi = 300
)
ggsave(
  filename = paste0(filename, ".pdf"),
  plot = gg_seroprev, path = "figures",
  width = 10, height = 12, scale = 1.0, dpi = 300
)
