# plot_dt_control.R: plot the output of control scenarios
# for the time-degraded data.

# Clear the workspace.
rm(list = ls())

# Load data manipulation and visualisation libraries.
library(tidyr)
library(dplyr)
library(ggplot2)
library(ggokabeito)
library(data.table)
library(colorspace)
library(egg)
library(ggpubr)
library(ggridges)

# Load in our favourite ggplot theme.
source("gg_theme.R")

# Define the desired trajectories to visualise.
trajectories <- 0:4

# Define the list of waiting times to visualise.
waiting_times <- c(0, 3, 4, 6, 12, 18, 24, 36, 72)

# Define how many simulation weeks to allow in the forecast.
max_forecast_time <- 3 * 48

# Define the baseline file path.
base_dir <- "../cpp/model_forecasting/out/data_2008/degrade_time/"

# Create space to store the simulated data.
sim <- data.frame()

# Define a progress bar.
cat("\nSummarising control simulations...")
pb <- txtProgressBar(min = 0, max = length(waiting_times) * length(trajectories), style = 3)

# For every trajectory...
for (trajectory in trajectories) {

  # Append a leading zero to the trajectory if necessary
  # and update the input directory.
  trajectory <- sprintf("%.2d", trajectory)
  in_dir <- paste0(base_dir, "trajectory_", trajectory, "/")

  # For every waiting time...
  for (waiting_time in waiting_times) {
    # If the waiting time is zero, there is nothing to do.
    waiting_time_path <- ""

    # Otherwise
    if (waiting_time != 0) {
      # Append a leading zero to the waiting time if necessary.
      waiting_time <- sprintf("%.2d", waiting_time)

      # Set the relative path to get to the desired waiting itme.
      waiting_time_path <- paste0("waiting_time_", waiting_time, "/")
    }

    # Get all control options for the waiting time.
    controls <- dir(
      path = paste0(in_dir, waiting_time_path),
      pattern = "^control_"
    )

    # For every control directory...
    for (control in controls) {
      # Get the summarised simulation data for that waiting time.
      one_sim <- fread(
        file = paste0(
          in_dir, waiting_time_path,
          control, "/simulation_summary_00.csv"
        ),
        header = TRUE,
        nThread = 1,
        showProgress = FALSE
      ) %>%
        # First time point is not a forecast.
        filter(TIME > 0, TIME <= max_forecast_time) %>%
        mutate(
          YEAR = (TIME - 1) %/% 48,
          I = rowSums(across(matches("^I[UV12]{1,2}$"))),
          N = rowSums(across(matches("^[SEIR]{1}[UV12]{1,2}$")))
        ) %>%
        group_by(SAMPLE_ID, ISLAND_ID, YEAR) %>%
        reframe(
          TOTAL_INF = sum(I)
        ) %>%
        group_by(SAMPLE_ID, ISLAND_ID) %>%
        reframe(
          TOTAL_INF = sum(TOTAL_INF)
        ) %>%
        mutate(
          TRAJ_ID = trajectory,
          WAIT_ID = waiting_time,
          CONTROL_ID = control
        )

      # Append to the data file containing all simulation data.
      sim <- rbind(
        sim,
        one_sim
      )
    }

    # Update the user on progress.
    setTxtProgressBar(
      pb,
      (which(as.numeric(trajectory) == trajectories) - 1) * length(waiting_times) +
        which(as.numeric(waiting_time) == waiting_times)
    )
  }
}

# Define the ordering of islands.
island_labels <- c(
  "1" = "Grande Comore",
  "3" = "Mohéli",
  "0" = "Anjouan",
  "2" = "Mayotte"
)

# Re-order the islands as a factor.
sim$ISLAND_ID <- factor(sim$ISLAND_ID, levels = names(island_labels))

# Define labels for the waiting times.
wait_id_labels <- paste0(
  "Survey every\n",
  as.numeric(unique(sim$WAIT_ID)),
  " months"
)
wait_id_labels <- c(
  wait_id_labels,
  "Outbreak scenario"
)
names(wait_id_labels) <- c(unique(sim$WAIT_ID), 0)

# Define the labels and colours for each control scenario.
controls <- data.frame(
  CONTROL_ID = unique(sim$CONTROL_ID)
) %>%
  separate_wider_regex(
    cols = CONTROL_ID,
    patterns = c(
      "CONTROL" = "[A-z]+",
      "STRENGTH" = "[0-9]+"
    ),
    too_few = "align_start",
    cols_remove = FALSE
  ) %>%
  mutate(STRENGTH_LABEL = paste0("(", as.numeric(STRENGTH), "%)")) %>%
  mutate(STRENGTH_LABEL = ifelse(
    STRENGTH_LABEL == "(0%)",
    "",
    STRENGTH_LABEL
  )) %>%
  mutate(CONTROL_LABEL = ifelse(
    grepl("move", CONTROL),
    "Movement",
    "."
  )) %>%
  mutate(CONTROL_LABEL = ifelse(
    grepl("trans", CONTROL),
    "Transmission",
    CONTROL_LABEL
  )) %>%
  mutate(CONTROL_LABEL = ifelse(
    grepl("vac", CONTROL),
    "Vaccination",
    CONTROL_LABEL
  )) %>%
  mutate(CONTROL_LABEL = ifelse(
    grepl("000$", CONTROL_ID),
    "None",
    CONTROL_LABEL
  )) %>%
  unite(
    col = LABEL,
    c(CONTROL_LABEL, STRENGTH_LABEL),
    sep = " ",
    remove = FALSE
  ) %>%
  mutate(
    CONTROL_LABEL = factor(CONTROL_LABEL, levels = unique(CONTROL_LABEL))
  ) %>%
  group_by(CONTROL_LABEL) %>%
  mutate(
    GROUP_ID = (cur_group_id() - 2) %% 9 + 1,
    SHAPE = cur_group_id() + 21 - 1,
    GROUP_ID = ifelse(GROUP_ID == 2, 7, GROUP_ID),
    GROUP_NUM = seq_len(n()) - n() + 0.5
  ) %>%
  mutate(
    COLOUR = palette_okabe_ito(order = GROUP_ID),
    COLOUR = colorspace::darken(
      COLOUR,
      amount = 0.45 * GROUP_NUM,
      space = "HCL"
    ),
    COLOUR = ifelse(GROUP_ID == 9, "#CCCCCC", COLOUR),
  )

# Visualise the summary statistic for all wait times and control scenarios for each outbreak scenario.
# First plot and save the total number of infections over the forecast period.
for (trajectory in trajectories) {
  gg_control <- sim %>%
    filter(as.numeric(TRAJ_ID) == trajectory) %>%
    ggplot(
      mapping = aes(
        x = WAIT_ID,
        y = TOTAL_INF,
        fill = CONTROL_ID
      )
    ) +
    geom_violin(
      linewidth = 0.1,
      colour = "grey75",
      scale = "width"
    ) +
    scale_x_discrete(
      "Time period between seroprevalence surveys",
      labels = gsub("\n", " ", gsub(
        "Survey every\n", "",
        wait_id_labels
      ))
    ) +
    scale_y_continuous(
      name = "Predicted number of livestock infections over a 3-year forecast",
      trans = scales::pseudo_log_trans(sigma = 0.1, base = 10),
      breaks = c(0, 10^seq(0, ceiling(log10(max(sim$TOTAL_INF))))),
      labels = \(x) scales::number(x, accuracy = 1, big.mark = ",")
    ) +
    scale_fill_manual(
      name = "Control (strength)",
      values = setNames(controls$COLOUR, controls$CONTROL_ID),
      labels = setNames(controls$LABEL, controls$CONTROL_ID)
    ) +
    facet_wrap(
      ISLAND_ID ~ .,
      labeller = labeller(
        ISLAND_ID = island_labels
      ),
      ncol = 1
    ) +
    gg_theme +
    theme(
      panel.background = element_rect(colour = "black", fill = NA),
      axis.text.x = element_text(angle = 45, hjust = 1)
    ) +
    guides(
      fill = guide_legend(
        title.position = "top",
        nrow = 3
      )
    )

  # Save the figure.
  filename <- paste0("fig_dt_control_inf_", sprintf("%.2d", trajectory))
  ggsave(
    filename = paste0(filename, ".png"), plot = gg_control,
    path = "figures",
    width = 9, height = 11, scale = 1.2, dpi = 300
  )
  ggsave(
    filename = paste0(filename, ".pdf"), plot = gg_control,
    path = "figures",
    width = 9, height = 11, scale = 1.2, dpi = 300
  )
}

# How do the controls compare with one another; which control measure appears
# to be the best; and what is the level of confidence in that best strategy?
# For each simulation, compare the outcomes in terms of total number of infections,
# and then rank them. The overall rank is then determined from the mean rankings.
sim_rank <- sim %>%
  group_by(SAMPLE_ID, TRAJ_ID, WAIT_ID, ISLAND_ID) %>%
  mutate(RANK = min_rank(TOTAL_INF)) %>%
  group_by(TRAJ_ID, WAIT_ID, ISLAND_ID, CONTROL_ID) %>%
  reframe(RANK = mean(RANK)) %>%
  group_by(TRAJ_ID, WAIT_ID, ISLAND_ID) %>%
  mutate(RANK = min_rank(RANK))

# Calculate the proportion of times where each control is the optimal policy.
optimal_df <- sim %>%
  group_by(SAMPLE_ID, TRAJ_ID, WAIT_ID, ISLAND_ID) %>%
  mutate(RANK = min_rank(TOTAL_INF)) %>%
  group_by(TRAJ_ID, WAIT_ID, ISLAND_ID, CONTROL_ID) %>%
  reframe(PROP_OPT = mean(RANK == 1)) %>%
  group_by(TRAJ_ID, WAIT_ID, ISLAND_ID) %>%
  mutate(PROP_OPT = PROP_OPT / sum(PROP_OPT))

# We will plot each outbreak scenario separately, but combine them into a single figure.
# Set up a plot list.
gg_control <- list()

# For each trajectory...
for (trajectory in trajectories) {
  # Visualise the ranks.
  gg_control[[(which(trajectory == trajectories) - 1) * 4 + 1]] <- sim_rank %>%
    filter(as.numeric(TRAJ_ID) == trajectory) %>%
    ggplot(
      mapping = aes(
        x = WAIT_ID,
        y = RANK
      )
    ) +
    geom_blank() +
    geom_line(
      mapping = aes(
        x = WAIT_ID,
        colour = CONTROL_ID,
        group = CONTROL_ID
      ),
      linewidth = 1
    ) +
    geom_point(
      mapping = aes(
        x = WAIT_ID,
        colour = CONTROL_ID,
        fill = CONTROL_ID,
        shape = CONTROL_ID
      ),
      size = 3
    ) +
    scale_x_discrete(
      "Time period between seroprevalence surveys",
      labels = gsub("\n", " ", gsub(
        "Survey every\n", "",
        wait_id_labels
      ))
    ) +
    scale_y_continuous(
      name = "Rank of the control measure",
      breaks = seq_along(unique(sim$CONTROL_ID)),
      labels = scales::label_ordinal(),
      trans = "reverse"
    ) +
    scale_colour_manual(
      name = "Control (strength)",
      values = setNames(controls$COLOUR, controls$CONTROL_ID),
      labels = setNames(controls$LABEL, controls$CONTROL_ID)
    ) +
    scale_fill_manual(
      name = "Control (strength)",
      values = setNames(controls$COLOUR, controls$CONTROL_ID),
      labels = setNames(controls$LABEL, controls$CONTROL_ID)
    ) +
    scale_shape_manual(
      name = "Control (strength)",
      values = setNames(controls$SHAPE, controls$CONTROL_ID),
      labels = setNames(controls$LABEL, controls$CONTROL_ID)
    ) +
    facet_wrap(
      ISLAND_ID ~ .,
      labeller = labeller(
        ISLAND_ID = island_labels
      ),
      nrow = 1
    ) +
    gg_theme +
    theme(
      panel.background = element_rect(colour = "black", fill = NA),
      axis.text.x = element_blank(),
      axis.title.x = element_blank()
    ) +
    guides(
      colour = guide_legend(
        title.position = "top",
        nrow = 3
      ),
      shape = guide_legend(
        title.position = "top",
        nrow = 3
      ),
      fill = guide_legend(
        title.position = "top",
        nrow = 3
      )
    )

  # Remove the strip labels unless it's the first plot.
  if (which(trajectory == trajectories) != 1) {
    gg_control[[(which(trajectory == trajectories) - 1) * 4 + 1]] <-
      gg_control[[(which(trajectory == trajectories) - 1) * 4 + 1]] +
      theme(
        strip.text = element_blank()
      )
  }

  # Add a small gap between the figures.
  gg_control[[(which(trajectory == trajectories) - 1) * 4 + 2]] <- NA

  # Visualise the percentage of times the control is optimal.
  gg_control[[(which(trajectory == trajectories) - 1) * 4 + 3]] <- optimal_df %>%
    filter(as.numeric(TRAJ_ID) == trajectory) %>%
    ggplot() +
    geom_col(
      mapping = aes(
        x = WAIT_ID,
        y = PROP_OPT,
        fill = CONTROL_ID
      ),
      position = "stack"
    ) +
    scale_x_discrete(
      "Time period between seroprevalence surveys",
      labels = gsub("\n", " ", gsub(
        "Survey every\n", "",
        wait_id_labels
      )),
      expand = c(0, 0)
    ) +
    scale_y_continuous(
      "Percentage of simulations\nwhere the control is optimal",
      labels = scales::percent,
      expand = c(0, 0)
    ) +
    scale_fill_manual(
      name = "Control (strength)",
      values = setNames(controls$COLOUR, controls$CONTROL_ID),
      labels = setNames(controls$LABEL, controls$CONTROL_ID)
    ) +
    facet_wrap(
      ISLAND_ID ~ .,
      labeller = labeller(
        ISLAND_ID = island_labels
      ),
      nrow = 1
    ) +
    gg_theme +
    theme(
      panel.background = element_rect(colour = "black", fill = NA),
      axis.text.x = element_text(angle = 45, hjust = 1),
      strip.text = element_blank()
    ) +
    guides(
      fill = guide_legend(
        title.position = "top",
        nrow = 3
      )
    )

  # Remove the x-axis labels unless it's the final figure.
  if (which(trajectory == trajectories) != length(trajectories)) {
    gg_control[[(which(trajectory == trajectories) - 1) * 4 + 3]] <-
      gg_control[[(which(trajectory == trajectories) - 1) * 4 + 3]] +
      theme(
        axis.title.x = element_blank(),
        axis.text.x = element_blank()
      )

    # Add a small gap between the figures (except the last).
    gg_control[[(which(trajectory == trajectories) - 1) * 4 + 4]] <- NA
  }
}

# Define the labels for the subfigures.
fig_labels <- rep(seq_len(length(trajectories) * 2) - 1, each = 2)
fig_labels[seq_along(fig_labels) %% 2 == 0] <- 0
fig_labels <- rep(c(1, 0), times = length(trajectories)) + fig_labels
fig_labels <- fig_labels[-length(fig_labels)]
fig_labels <- c("", letters)[fig_labels + 1]
fig_labels <- toupper(fig_labels)

# Define the size of each subplot.
fig_size <- rep(c(0.675, 0.05), 2 * length(trajectories))
fig_size <- fig_size[-length(fig_size)]
fig_size[length(fig_size)] <- 1.05

# Combine the rankings and times that the policy is best into a single figure.
gg_control_all <- ggpubr::ggarrange(
  plotlist = gg_control,
  ncol = 1,
  align = "v",
  common.legend = TRUE,
  heights = fig_size,
  labels = fig_labels,
  vjust = 0,
  hjust = 0,
  font.label = list(size = 20)
)

# Save the figure.
filename <- paste0("fig_dt_control_", paste0(sprintf("%.2d", trajectories), collapse = "_"))
ggsave(
  filename = paste0(filename, ".png"), plot = gg_control_all,
  path = "figures",
  width = 13, height = max(10, 8 * length(trajectories)), scale = 1.0, dpi = 300
)
ggsave(
  filename = paste0(filename, ".pdf"), plot = gg_control_all,
  path = "figures",
  width = 13, height = max(10, 8 * length(trajectories)), scale = 1.0, dpi = 300
)

# Summarise the control scenarios from predicted infections, average ranking and 
# the proportion of the time a contorl is the best / worst.
summary_df <- sim %>%
  group_by(SAMPLE_ID, TRAJ_ID, WAIT_ID, ISLAND_ID) %>%
  mutate(RANK = min_rank(TOTAL_INF)) %>%
  group_by(TRAJ_ID, WAIT_ID, ISLAND_ID, CONTROL_ID) %>%
  reframe(
    MEDIAN = round(median(TOTAL_INF)),
    LOWER_95 = round(quantile(TOTAL_INF, probs = 0.025)),
    UPPER_95 = round(quantile(TOTAL_INF, probs = 0.975)),
    AVG_RANK = mean(RANK),
    PROP_BEST = mean(RANK == min(RANK)),
    PROP_WORST = mean(RANK == max(RANK))
  ) %>%
  group_by(TRAJ_ID, WAIT_ID, ISLAND_ID) %>%
  mutate(
    PROP_BEST = PROP_BEST / sum(PROP_BEST),
    PROP_WORST = PROP_WORST / sum(PROP_WORST)
  )

# Relabel each column and its contents ready for data export.
summary_df <- summary_df %>%
  mutate(
    CONTROL_ID = setNames(controls$LABEL, controls$CONTROL_ID)[CONTROL_ID],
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
  file = "data/dt_control.csv",
  sep = ",",
  encoding = "UTF-8"
)
