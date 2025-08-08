# data_dt_seroprev.R: coalesces the seroprevalence data of requested outbreak scenarios and surveillance
# frequencies into a single data file (for the manuscript).

# Clear the workspace.
rm(list = ls())

# Load data manipulation libraries.
library(dplyr)
library(tidyr)
library(data.table)

# Define the trajectories and waiting times to bind.
trajectories <- 0:4
waiting_times <- c(3, 4, 6, 12, 18, 24, 36, 72)

# Define the base folder containing the seroprevalence data.
base_folder <- "../cpp/model_fitting/in/data_2008/degrade_time/"

# Define labels for each island.
island_labels <- c(
  "1" = "Grande Comore",
  "3" = "Mohéli",
  "0" = "Anjouan",
  "2" = "Mayotte"
)

# Define a data frame to contain all seroprevalence surveys.
sero <- data.frame()

# For every outbreak scenario...
for (trajectory in trajectories) {
  # Transform the trajectory to have a leading zero.
  trajectory_id <- sprintf("%.2d", trajectory)

  # For every surveillance frequency...
  for (waiting_time in waiting_times) {
    # Transform the frequency to have a leading zero.
    waiting_id <- sprintf("%.2d", waiting_time)

    # Load in the seroprevalence data.
    one_sero <- fread(
      file = paste0(
        base_folder,
        "trajectory_", trajectory_id,
        "/waiting_time_", waiting_id,
        "/seroprev.csv"
      ),
      nThread = 1
    )

    # Calculate the month number and year of the survey,
    # add in the outbreak scenario and surveillance frequency
    one_sero <- one_sero %>%
      mutate(
        MONTH = (EPI_MONTH + 5) %% 12 + 1,
        YEAR = ifelse(EPI_MONTH <= 6, EPI_YEAR_START, EPI_YEAR_END),
        SURVEY_FREQ = waiting_time,
        OUTBREAK_SCENARIO_ID = trajectory,
        ISLAND_ID = island_labels[as.character(ISLAND_ID)]
      ) %>%
      select(OUTBREAK_SCENARIO_ID, SURVEY_FREQ, YEAR, MONTH, ISLAND_ID, AGE_GROUP, N_POSITIVE, N_TESTED)

    # Combine into the overall data frame.
    sero <- bind_rows(sero, one_sero)
  }
}

# Write the summary data to file.
fwrite(
  sero,
  file = "data/dt_seroprev.csv",
  sep = ",",
  encoding = "UTF-8"
)
