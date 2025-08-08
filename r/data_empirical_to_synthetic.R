# data_empirical_to_synthetic.R: a method of generating sero-surveys
# at different time intervals. This samples from the model fitted
# to the full empirical data, and conducts synthetic seroprevalence
# surveys at different time intervals.
# This assumes that surveys start at the beginning of the
# epidemiological year.

# Clear the workspace.
rm(list = ls())

# Load in data manipulation and visualisation libraries.
library(dplyr)
library(tidyr)
library(ggplot2)
library(data.table)
library(VGAM)
library(numbers)

# Load in the favourite ggplot theme.
source("gg_theme.R")

# Define the number of true states to sample from the empirical data.
# Each of these will form a single trajectory on which to conduct
# synthetic surveys.
n_sim_samples <- 5

# Define the time between surveys that will be generated for each
# simulation trajectory (in months).
waiting_times <- c(3, 4, 6, 12, 18, 24, 36, 72)

# Set the size of synthetic surveys.
# This is roughly the mean of the survey size in the empirical data.
n_samples <- 100

# Define a burn-in period for discarding parameters in the posterior.
burn_in <- 75000

# Define the folder containing the fully fitted model.
cpp_folder <- "../cpp/model_fitting/out/data_2008/baseline_03/"

# Calculate the maximum number of months in the fully fitted model.
# Read the first 100000 lines of the simulation data to find out
# how long the simulation ran for.
n_months <- fread(
  file = paste0(cpp_folder, "simulation_00.csv"),
  header = TRUE,
  nrows = 100000
) %>%
  slice_max(TIME, n = 1) %>%
  slice_head(n = 1) %>%
  mutate(TIME = floor((TIME + 1) / 4)) %>%
  .$TIME

# It's a good idea for all waiting times to have a lowest-common multiple
# that is less than the maximum possible waiting time (number of months in data
# minus one).
# This way, all synthetic data (can) start at the same time point and end at
# the same time point.
if (mLCM(waiting_times) >= n_months) {
  stop(
    paste(
      "Time between surveys will",
      "not start and end at the same",
      "time point. Revise requested waiting times."
    )
  )
}

# Load in the chain information.
chains <- fread(file = paste0(cpp_folder, "pmcmc_00.csv"), header = TRUE)

# Load in the chain information file to get the maximum number of mcmc steps
# that were completed.
n_mcmc_steps <- chains %>%
  tail(n = 1) %>%
  .$MCMC_STEP + 1

# Used this to determine which step IDs to preserve in a sample.
keep_ids <- floor(seq(n_mcmc_steps - 1, burn_in, length.out = n_sim_samples))

# Load in the simulation IDs only first.
sim_ids <- fread(
  file = paste0(cpp_folder, "simulation_00.csv"),
  header = TRUE, select = c("MCMC_STEP", "BLOCK_STEP")
)

# Get the unique simulation IDs.
unique_sim_ids <- unique(sim_ids) %>%
  group_by(MCMC_STEP) %>%
  filter(BLOCK_STEP == max(BLOCK_STEP))

# Define a function which retrieves the highest value
# of y that is less than or equal to x.
maxima <- function(x, y) {
  return(y[max(which(y <= x))])
}

# Determine the corresponding simulation ids to keep.
keep_sim_ids <- sapply(keep_ids, FUN = maxima, y = unique_sim_ids$MCMC_STEP)

# For efficiency, calculate the row numbers of the
# simulation data frame that will be kept.
keep_sim_row_ids <- sim_ids %>%
  mutate(ROW = row_number()) %>%
  filter(MCMC_STEP %in% keep_sim_ids) %>%
  group_by(MCMC_STEP) %>%
  filter(BLOCK_STEP == max(BLOCK_STEP)) %>%
  .$ROW

# Load in the simulation data, skipping the first keep_sim_row_ids[1] rows.
sim <- fread(
  file = paste0(cpp_folder, "simulation_00.csv"),
  header = FALSE, skip = keep_sim_row_ids[1]
)

# Filter the simulation data by row numbers calculated before.
# Remember to offset them by keep_sim_row_ids[1] (+ 1).
sim <- sim[keep_sim_row_ids - keep_sim_row_ids[1] + 1, ]

# Add the header to the simulation file.
names(sim) <- names(fread(
  file = paste0(cpp_folder, "simulation_00.csv"),
  nrows = 0
))

# Determine the maximum waiting time which can be divided by
# all waiting times and is less than the number of months in the
# simulation.
max_sim_months <- floor((n_months - 1) / mLCM(waiting_times)) *
  mLCM(waiting_times)

# Discard time points not required to generate synthetic data.
sim <- sim %>%
  filter(TIME < (max_sim_months + 1) * 4) %>%
  mutate(ISLAND_ID = factor(ISLAND_ID, levels = c(1, 3, 0, 2)))

# Define a mapping from island abbreviation to island ID number.
island_abb_to_id <- c("anj" = 0, "gra" = 1, "may" = 2, "moh" = 3)

# Extract only the overdispersion parameters
# for each island and the corresponding MCMC sample IDs for the simulated data.
# Note here that we don't have to be precious that the block matches that of the
# simulation data, since we will always use the maximum block ID in the
# simulation data anyway (i.e. the simulation data only contains trajectories
# of newly acceptanced parameters).
overdispersion_pars <- chains %>%
  filter(
    MCMC_STEP %in% keep_sim_ids,
    BLOCK_STEP == max(BLOCK_STEP),
    grepl("^overdispersion", PAR_NAME)
  ) %>%
  separate(
    PAR_NAME,
    into = c("PAR_NAME", "ISLAND_ID"),
    sep = "_", fill = "right"
  ) %>%
  mutate(
    ISLAND_ID = factor(island_abb_to_id[ISLAND_ID], levels = c(1, 3, 0, 2))
  ) %>%
  select(MCMC_STEP, ISLAND_ID, PAR_VALUE) %>%
  rename(OVERDISPERSION = PAR_VALUE)

# Calculate the population-level sero-positivity for
# each month, island and MCMC sample.
pop_sero <- sim %>%
  mutate(MONTH_NUM = TIME %/% 4) %>%
  group_by(MCMC_STEP, ISLAND_ID, MONTH_NUM, AGE) %>%
  reframe(
    TOTAL_POP = sum(S + E + I + R),
    PROP_IMMUNE = sum(R) / TOTAL_POP,
    SIM_START = min(TIME),
    SIM_END = max(TIME)
  )

# Join in the sampled overdispersion parameters.
pop_sero <- pop_sero %>%
  left_join(
    overdispersion_pars,
    by = c("MCMC_STEP", "ISLAND_ID"),
    relationship = "many-to-one"
  )

# Load in the original NDVI data.
ndvi <- fread(
  file = paste0(gsub(
    "out",
    "in",
    cpp_folder
  ), "ndvi.csv"),
  header = TRUE
)

# Extract the starting year.
start_year <- ndvi$YEAR[1]

# Declare a data frame to store in all sampled synthetic survey data.
synth_surveys <- data.frame()

# For each possible waiting time...
for (waiting_time in waiting_times) {
  # Filter to the surveys with the corresponding waiting time.
  survey <- pop_sero %>%
    filter(MONTH_NUM %% waiting_time == 0)

  # Determine how many samples need to be drawn from each age group.
  survey <- survey %>%
    group_by(MCMC_STEP, ISLAND_ID, MONTH_NUM) %>%
    mutate(N_TESTED = as.numeric(
      rmultinom(1, size = n_samples, prob = TOTAL_POP)
    ))

  # We can then sample from a beta binomial distribution
  # (i.e. our observation process), given
  # the number of animals we tested per age group.
  survey <- survey %>%
    group_by(MCMC_STEP, ISLAND_ID, MONTH_NUM, AGE) %>%
    mutate(N_POSITIVE = rbetabinom.ab(1,
      size = N_TESTED,
      shape1 = PROP_IMMUNE / OVERDISPERSION,
      shape2 = (1 - PROP_IMMUNE) / OVERDISPERSION
    ))

  # Calculate the corresponding epidemiological year and month of each survey.
  # Format the set of surveys in the same way as the empirical data.
  synth_surveys <- survey %>%
    ungroup() %>%
    mutate(
      EPI_MONTH = MONTH_NUM %% 12 + 1,
      EPI_YEAR_START = start_year + MONTH_NUM %/% 12,
      EPI_YEAR_END = EPI_YEAR_START + 1,
    ) %>%
    rename(AGE_GROUP = AGE) %>%
    mutate(AGE_GROUP = AGE_GROUP + 1) %>%
    select(
      ISLAND_ID, N_POSITIVE, N_TESTED, AGE_GROUP,
      EPI_YEAR_START, EPI_YEAR_END, EPI_MONTH, MCMC_STEP
    ) %>%
    arrange(EPI_YEAR_START, EPI_MONTH, ISLAND_ID) %>%
    mutate(WAITING_TIME = waiting_time) %>%
    bind_rows(synth_surveys, .)
}

# Discard any surveys that tested zero animals.
synth_surveys <- synth_surveys %>%
  filter(N_TESTED != 0)

# Extract all posterior parameters that were used to generate
# the extracted simulations.
true_posteriors <- sim %>%
  select(MCMC_STEP, BLOCK_STEP) %>%
  unique() %>%
  left_join(
    chains,
    by = c("MCMC_STEP", "BLOCK_STEP"),
    relationship = "one-to-many"
  )

# Now we want to save every synthetic set of surveys.
# These are split by the repeat (which true simulation trajectory was used)
# and the waiting times between surveys.
# So, for each trajectory...
for (i in 0:(n_sim_samples - 1)) {
  # Create a folder for that trajectories information.
  dir_name <- sprintf(
    "../cpp/model_fitting/in/data_2008/degrade_time/trajectory_%.2d/",
    i
  )
  if (!dir.exists(dir_name)) {
    dir.create(dir_name, recursive = TRUE)
  }

  # Get the MCMC step ID of the i-th the trajectory.
  mcmc_step <- true_posteriors %>%
    group_by(MCMC_STEP) %>%
    reframe(ID = cur_group_id()) %>%
    filter(ID == i + 1) %>%
    .$MCMC_STEP

  # Save the posterior information.
  true_posteriors %>%
    filter(MCMC_STEP == mcmc_step) %>%
    fwrite(file = paste0(dir_name, "true_posterior.csv"), sep = ",")

  # Save the true simulation data.
  sim %>%
    filter(MCMC_STEP == mcmc_step) %>%
    fwrite(file = paste0(dir_name, "true_simulation.csv"), sep = ",")

  # For each possible waiting time...
  for (j in waiting_times) {
    # Define the output directory of the synthetic data.
    dir_name <- sprintf(
      paste0(
        "../cpp/model_fitting/in/data_2008/",
        "degrade_time/trajectory_%.2d/waiting_time_%.2d/"
      ),
      i,
      j
    )

    # If the directory does not exist yet...
    if (!dir.exists(dir_name)) {
      # Create the directory.
      dir.create(dir_name)

      # Write the survey data to file.
      synth_surveys %>%
        filter(MCMC_STEP == mcmc_step, WAITING_TIME == j) %>%
        select(-MCMC_STEP, -WAITING_TIME) %>%
        fwrite(file = paste0(dir_name, "seroprev.csv"), sep = ",")

      # Write the updated NDVI data.
      fwrite(x = ndvi, file = paste0(dir_name, "ndvi.csv"), sep = ",")
    } else {

      # If the directory does exist, then warn the user that the data
      # has not been created for the trajectory and waiting time.
      warning(paste(
        "Rejuvinated data already exists for trajectory", i,
        "with waiting time of", j, "months.",
        "\nPlease delete corresponding output folder manually",
        "if you want to replace it."
      ))
    }
  }
}
