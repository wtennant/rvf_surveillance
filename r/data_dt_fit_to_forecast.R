# data_dt_fit_to_forecast.R: prepare the posterior distribution of the model
# fitted to synthetic data that was degraded in time for forecasting.

# Clear the workspace.
rm(list = ls())

# Load in data manipulation and visualisation libraries.
library(dplyr)
library(tidyr)
library(data.table)

# Define the range of trajectories and waiting times that you want to prepare
# for forecasting.
# A waiting time of zero corresponds to preparing the original trajectory
# (that was used to generate the synthetic at different time intervals)
# for forecasting.
trajectories <- c(0, 1, 2, 3, 4)
waiting_times <- c(3)

# Define a burn-in period for discarding parameters in the posterior.
burn_in <- 75000

# Define a trajectory number and waiting time.
for (trajectory in trajectories) {
  for (waiting_time in waiting_times) {
    # Define the folder containing the MCMC of the fitted model.
    fit_folder <- "../cpp/model_fitting/out/data_2008/degrade_time/"
    fit_folder <- paste0(
      fit_folder,
      "trajectory_", sprintf("%.2d", trajectory),
      "/waiting_time_", sprintf("%.2d", waiting_time), "/"
    )

    # Check if the model has been fitted to the data of the given trajectory
    # and waiting time.
    if (!dir.exists(fit_folder)) {
      stop(paste0(
        "Model has not been fitted to data for trajectory ",
        trajectory, " with waiting time ", waiting_time
      ))
    }

    # Now load the parameter chain.
    pars <- fread(
      nThread = 1,
      file = paste0(fit_folder, "pmcmc_00.csv"),
      header = TRUE
    )

    # Filter out parameters in the burn-in period and
    # add an identification number for the posterior sample.
    pars <- pars %>%
      filter(BLOCK_STEP == max(BLOCK_STEP), MCMC_STEP >= burn_in) %>%
      arrange(MCMC_STEP) %>%
      group_by(MCMC_STEP) %>%
      mutate(POST_ID = cur_group_id() - 1)

    # Format the posterior parameters as desired for reading into
    # the forecasting simulation.
    pars <- pars %>%
      select(POST_ID, PAR_NAME, PAR_VALUE, MCMC_STEP, BLOCK_STEP)

    # Load in the simulation IDs only first.
    sim <- fread(
      file = paste0(fit_folder, "simulation_00.csv"),
      header = TRUE, select = c("MCMC_STEP", "BLOCK_STEP"),
      nThread = 1
    )

    # For efficiency, calculate the row numbers of the
    # simulation data frame that will be kept.
    # Only acceptances appear in the simulation data, so
    # extract the final acceptance before the burn-in period ends.
    skip_sim_row_ids <- sim %>%
      mutate(ROW = row_number()) %>%
      filter(MCMC_STEP >= max(sim$MCMC_STEP[sim$MCMC_STEP < burn_in])) %>%
      .$ROW %>%
      .[1]

    # Load in the simulation data, skipping the first keep_sim_row_ids[1] rows.
    sim <- fread(
      file = paste0(fit_folder, "simulation_00.csv"),
      header = FALSE, skip = skip_sim_row_ids,
      nThread = 1
    )

    # Add the header to the simulation file.
    names(sim) <- names(
      fread(
        file = paste0(
          fit_folder,
          "simulation_00.csv"
        ), nrows = 0,
        nThread = 1
      )
    )

    # Load in the original seroprevalence data.
    sero_folder <- gsub("out", "in", fit_folder)
    sero <- fread(
      file = paste0(sero_folder, "seroprev.csv"),
      header = TRUE,
      nThread = 1
    )

    # Calculate the final time point where particles are filtered.
    final_filter_time <- mutate(
      sero,
      YEAR_START = ifelse(EPI_MONTH == 13, EPI_YEAR_START,
        ifelse(EPI_MONTH <= 6, EPI_YEAR_START, EPI_YEAR_END)
      ),
      YEAR_END = ifelse(EPI_MONTH == 13, EPI_YEAR_END, YEAR_START),
      MONTH_START = ifelse(EPI_MONTH == 13, 7, ((EPI_MONTH + 5) %% 12) + 1),
      MONTH_END = ifelse(EPI_MONTH == 13, 6, MONTH_START),
      SIM_START = YEAR_START * 48 + (MONTH_START - 1) * 4,
      SIM_END = YEAR_END * 48 + (MONTH_END - 1) * 4 + 3
    ) %>%
      mutate(
        SIM_END = SIM_END - min(SIM_START),
        SIM_START = SIM_START - min(SIM_START)
      ) %>%
      tail(n = 1) %>%
      .$SIM_END

    # Filter the simulation data to only include that final filtering time.
    sim <- sim %>%
      filter(TIME == final_filter_time)

    # Now duplicate samples to reconstruct the entire chain of model states
    # (i.e. include the 'rejects' from the MCMC).
    sim <- sim %>%
      filter(BLOCK_STEP == max(BLOCK_STEP)) %>%
      group_by(ISLAND_ID, AGE) %>%
      arrange(MCMC_STEP) %>%
      mutate(
        DIFF_MCMC_STEP = lead(
          MCMC_STEP, default = max(pars$MCMC_STEP) + 1
        ) - MCMC_STEP
      ) %>%
      rowwise() %>%
      mutate(MCMC_STEP_OFFSET = list(seq_len(DIFF_MCMC_STEP) - 1)) %>%
      unnest(cols = c(MCMC_STEP_OFFSET)) %>%
      mutate(MCMC_STEP = MCMC_STEP + MCMC_STEP_OFFSET) %>%
      arrange(MCMC_STEP, BLOCK_STEP, ISLAND_ID, AGE)

    # Filter out the burn-in period and remove columns usd to reconstruct
    # the chain.
    sim <- sim %>%
      filter(MCMC_STEP >= burn_in) %>%
      select(-DIFF_MCMC_STEP, -MCMC_STEP_OFFSET)

    # Add an index for the posterior sample, and preserve the ID of the MCMC
    # sample.
    sim <- pars %>%
      select(POST_ID, MCMC_STEP, BLOCK_STEP) %>%
      unique() %>%
      right_join(
        sim,
        by = c("MCMC_STEP", "BLOCK_STEP"),
        relationship = "one-to-many"
      ) %>%
      select(POST_ID, TIME:R, MCMC_STEP, BLOCK_STEP)

    # Load in the full NDVI data.
    ndvi <- fread(
      file = "../cpp/model_fitting/in/data_2008/ndvi.csv",
      header = TRUE,
      nThread = 1
    )

    # Calculate the corresponding simulation times.
    ndvi <- ndvi %>%
      group_by(ISLAND_ID) %>%
      mutate(SIM_TIME = 0:(n() - 1))

    # Only use simulating times that are geq than
    # the final filtering time.
    ndvi <- ndvi %>%
      filter(SIM_TIME >= final_filter_time) %>%
      select(-SIM_TIME)

    # We need to be careful when forecasting.
    # The transmission parameters were calculated relative to a
    # truncated time series of NDVI. And the minimum NDVI over that
    # time period is crucial in the calculation.
    # Calculate the minimum ndvi during the fitted model period.
    # Load in the full NDVI data.
    min_ndvi <- fread(
      file = paste0(
        gsub("out", "in", fit_folder),
        "ndvi.csv"
      ),
      header = TRUE,
      nThread = 1
    ) %>%
      group_by(ISLAND_ID) %>%
      slice_min(NDVI, n = 1)

    # Save the ndvi and posterior parameter and state data to the
    # corresponding forecast folder.
    forecast_folder <- gsub(
      "model_fitting", "model_forecasting", fit_folder
    ) %>%
      gsub("out", "in", .)

    # If the directory does not exist, create it.
    if (!dir.exists(forecast_folder)) {
      dir.create(forecast_folder, recursive = TRUE)
    }

    # Now save the posterior files.
    fwrite(
      min_ndvi,
      file = paste0(forecast_folder, "min_ndvi.csv"),
      row.names = FALSE,
      col.names = TRUE
    )
    fwrite(
      ndvi,
      file = paste0(forecast_folder, "ndvi.csv"),
      row.names = FALSE,
      col.names = TRUE
    )
    fwrite(
      pars,
      file = paste0(forecast_folder, "posterior_pars.csv"),
      row.names = FALSE,
      col.names = TRUE
    )
    fwrite(
      sim,
      file = paste0(forecast_folder, "posterior_states.csv"),
      row.names = FALSE,
      col.names = TRUE
    )
  }

  # For each trajectory, we also want to forecast on the original trajectory.
  # Define the folder containing the original trajectory data.
  fit_folder <- "../cpp/model_fitting/in/data_2008/degrade_time/"
  fit_folder <- paste0(
    fit_folder,
    "trajectory_", sprintf("%.2d", trajectory), "/"
  )

  # Load in the original simulation data
  sim <- fread(
    file = paste0(fit_folder, "true_simulation.csv"),
    header = TRUE, nThread = 1
  )

  # Select only the final filtering time, add
  # a posterior ID and reorganise columns.
  sim <- sim %>%
    filter(TIME == final_filter_time) %>%
    mutate(POST_ID = 0) %>%
    select(POST_ID, TIME:R, MCMC_STEP, BLOCK_STEP)

  # Load in the original posterior.
  pars <- fread(
    file = paste0(fit_folder, "true_posterior.csv"),
    header = TRUE, nThread = 1
  )

  # Add an ID for the sample, and reoganise columns.
  pars <- pars %>%
    mutate(POST_ID = 0) %>%
    select(POST_ID, PAR_NAME, PAR_VALUE, MCMC_STEP, BLOCK_STEP)

  # Save the data along with the ndvi information
  # to the corresponding forecasting folder.
  forecast_folder <- gsub(
    "model_fitting", "model_forecasting", fit_folder
  ) %>%
    gsub("out", "in", .)

  # If the directory does not exist, create it.
  if (!dir.exists(forecast_folder)) {
    dir.create(forecast_folder, recursive = TRUE)
  }

  # Now save the posterior files.
  fwrite(
    min_ndvi,
    file = paste0(forecast_folder, "min_ndvi.csv"),
    row.names = FALSE,
    col.names = TRUE
  )
  fwrite(
    ndvi,
    file = paste0(forecast_folder, "ndvi.csv"),
    row.names = FALSE,
    col.names = TRUE
  )
  fwrite(
    pars,
    file = paste0(forecast_folder, "posterior_pars.csv"),
    row.names = FALSE,
    col.names = TRUE
  )
  fwrite(
    sim,
    file = paste0(forecast_folder, "posterior_states.csv"),
    row.names = FALSE,
    col.names = TRUE
  )
}
