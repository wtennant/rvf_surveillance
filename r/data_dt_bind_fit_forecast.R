# data_dt_bind_fit_forecast.R: binds together the forecasted simulation data
# and the model fitted simulation data.
# This data is then summarised (age is integrated out).

# Clear the workspace.
rm(list = ls())

# Load in data manipulation libraries.
library(data.table)
library(dplyr)
library(tidyr)

# Define the desired trajectories and waiting times that you
# want to bind.
trajectories <- c(0, 1, 2, 3, 4)
waiting_times <- c(3)

# Define the baseline file path.
base_forecast_dir <- "../cpp/model_forecasting/out/data_2008/degrade_time/"

# For every trajectory...
for (trajectory in trajectories) {
  # Append a leading zero to the trajectory if necessary.
  trajectory <- sprintf("%.2d", trajectory)

  # Define the complete forecast directory for the original trajectory.
  forecast_dir <- paste0(
    base_forecast_dir, "trajectory_", trajectory, "/"
  )

  # If the directory exists, then warn the user.
  if (!file.exists(paste0(forecast_dir, "simulation_00.csv"))) {
    warning(paste0(
      "Requested forecast (",
      forecast_dir,
      ") does not exist. Skipping..."
    ))
  } else {
    # Otherwise, proceed with combining the data.
    # Load in the original simulation data.
    sim <- fread(
      file = paste0(
        gsub(
          "model_forecasting",
          "model_fitting",
          gsub("out", "in", forecast_dir)
        ),
        "true_simulation.csv"
      ),
      nThread = 1,
      header = TRUE
    )

    # Load in the forecasted data.
    forecast_sim <- fread(
      file = paste0(forecast_dir, "simulation_00.csv"),
      nThread = 1,
      header = TRUE
    )

    # Load in the corresponding posterior values that were
    # used in forecasting.
    forecast_ids <- fread(
      file = paste0(forecast_dir, "posterior_ids.csv"),
      nThread = 1,
      header = TRUE
    )

    # Load in the original posterior parameters to obtain
    # which step in the MCMC the values came from.
    post_pars <- fread(
      file = paste0(
        gsub("out", "in", forecast_dir),
        "posterior_pars.csv"
      ),
      nThread = 1,
      header = TRUE
    )

    # Create a look-up table for the sample-id in the forecast,
    # the posterior id used to generate it, and the MCMC step
    # that the posterior came from.
    id_table <- post_pars %>%
      select(POST_ID, MCMC_STEP, BLOCK_STEP) %>%
      unique() %>%
      right_join(forecast_ids, by = "POST_ID") %>%
      select(SAMPLE_ID, MCMC_STEP, BLOCK_STEP) %>%
      arrange(SAMPLE_ID)

    # The original simulation data only contains the step
    # at which the model states were accepted, so we also need
    # a mapping of the forecast sample to the original simulation sample.
    id_table$MCMC_STEP_SIM <- sapply(
      id_table$MCMC_STEP,
      FUN = function(x, y) {
        return(y[max(which(y <= x))])
      },
      y = unique(sim$MCMC_STEP)
    )

    # Now load in the posterior states used to initialise the
    # forecasting model.
    post_states <- fread(
      file = paste0(
        gsub("out", "in", forecast_dir),
        "posterior_states.csv"
      ),
      nThread = 1,
      header = TRUE
    )

    # Discard all simulation times in the fitted simulation data
    # greater than or equal to the start of the forecasting.
    sim <- sim %>%
      filter(TIME < post_states$TIME[1])

    # Offset the times in the forecasted simulation by
    # the end time of the fitted model.
    forecast_sim <- forecast_sim %>%
      mutate(TIME = TIME + post_states$TIME[1])

    # For every forecasting sample, join in the original
    # fitted states.
    sim <- id_table %>%
      left_join(
        sim, by = c(
          "MCMC_STEP_SIM" = "MCMC_STEP",
          "BLOCK_STEP" = "BLOCK_STEP"
        ),
        relationship = "many-to-many"
      )

    # Discard the posterior ID and MCMC step columns.
    sim <- sim %>%
      select(-MCMC_STEP, -BLOCK_STEP, -MCMC_STEP_SIM)

    # Bind the rows of the forecasted data.
    sim <- sim %>%
      bind_rows(forecast_sim)

    # We no longer require forecast_sim.
    rm(forecast_sim)
    gc()

    # Aggregate across age groups.
    sim <- sim %>%
      group_by(SAMPLE_ID, TIME, PARTICLE, ISLAND_ID) %>%
      reframe(
        across(
          .cols = S:R,
          .fns = sum
        )
      )

    # Write the bound simulation data to file.
    fwrite(
      x = sim,
      file = paste0(forecast_dir, "combined_sim.csv"),
      nThread = 1
    )
  }

  # For every waiting time...
  for (waiting_time in waiting_times) {
    # Append a leading zero to the waiting time if necessary.
    waiting_time <- sprintf("%.2d", waiting_time)

    # Define the complete forecast directory.
    forecast_dir <- paste0(
      base_forecast_dir, "trajectory_",
      trajectory, "/waiting_time_", waiting_time, "/"
    )

    # If the directory exists, then warn the user.
    if (!dir.exists(forecast_dir)) {
      warning(paste0(
        "Requested forecast directory (",
        forecast_dir,
        ") does not exist. Skipping..."
      ))
    } else {
      # Otherwise, proceed with combining the data.
      # Load in the original simulation data.
      sim <- fread(
        file = paste0(
          gsub("model_forecasting", "model_fitting", forecast_dir),
          "simulation_00.csv"
        ),
        nThread = 1,
        header = TRUE
      )

      # Load in the forecasted data.
      forecast_sim <- fread(
        file = paste0(forecast_dir, "simulation_00.csv"),
        nThread = 1,
        header = TRUE
      )

      # Load in the corresponding posterior values that were
      # used in forecasting.
      forecast_ids <- fread(
        file = paste0(forecast_dir, "posterior_ids.csv"),
        nThread = 1,
        header = TRUE
      )

      # Load in the original posterior parameters to obtain
      # which step in the MCMC the values came from.
      post_pars <- fread(
        file = paste0(
          gsub("out", "in", forecast_dir),
          "posterior_pars.csv"
        ),
        nThread = 1,
        header = TRUE
      )

      # Create a look-up table for the sample-id in the forecast,
      # the posterior id used to generate it, and the MCMC step
      # that the posterior came from.
      id_table <- post_pars %>%
        select(POST_ID, MCMC_STEP, BLOCK_STEP) %>%
        unique() %>%
        right_join(forecast_ids, by = "POST_ID") %>%
        select(SAMPLE_ID, MCMC_STEP, BLOCK_STEP) %>%
        arrange(SAMPLE_ID)

      # The original simulation data only contains the step
      # at which the model states were accepted, so we also need
      # a mapping of the forecast sample to the original simulation sample.
      id_table$MCMC_STEP_SIM <- sapply(
        id_table$MCMC_STEP,
        FUN = function(x, y) {
          return(y[max(which(y <= x))])
        },
        y = unique(sim$MCMC_STEP)
      )

      # Now load in the posterior states used to initialise the
      # forecasting model.
      post_states <- fread(
        file = paste0(
          gsub("out", "in", forecast_dir),
          "posterior_states.csv"
        ),
        nThread = 1,
        header = TRUE
      )

      # Discard all simulation times in the fitted simulation data
      # greater than or equal to the start of the forecasting.
      sim <- sim %>%
        filter(TIME < post_states$TIME[1])

      # Offset the times in the forecasted simulation by
      # the end time of the fitted model.
      forecast_sim <- forecast_sim %>%
        mutate(TIME = TIME + post_states$TIME[1])

      # For every forecasting sample, join in the original
      # fitted states.
      sim <- id_table %>%
        left_join(
          sim, by = c(
            "MCMC_STEP_SIM" = "MCMC_STEP",
            "BLOCK_STEP" = "BLOCK_STEP"
          ),
          relationship = "many-to-many"
        )

      # Discard the posterior ID and MCMC step columns.
      sim <- sim %>%
        select(-MCMC_STEP, -BLOCK_STEP, -MCMC_STEP_SIM)

      # Bind the rows of the forecasted data.
      sim <- sim %>%
        bind_rows(forecast_sim)

      # We no longer require forecast_sim.
      rm(forecast_sim)
      gc()

      # Aggregate across age groups.
      sim <- sim %>%
        group_by(SAMPLE_ID, TIME, PARTICLE, ISLAND_ID) %>%
        reframe(
          across(
            .cols = S:R,
            .fns = sum
          )
        )

      # Write the bound simulation data to file.
      fwrite(
        x = sim,
        file = paste0(forecast_dir, "combined_sim.csv"),
        nThread = 1
      )
    }
  }
}
