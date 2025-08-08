# plot_dt_posterior_validate.R: plot the posterior distribution
# of the model fitted to synthetic data at different
# time intervals and compare with the parameters used
# to generate the synthetic data.

# Clear the workspace.
rm(list = ls())

# Load in data manipulation and visualisation libraries.
library(ggplot2)
library(dplyr)
library(tidyr)
library(data.table)
library(stringr)
library(egg)
library(truncnorm)
library(ggridges)

# Load in our favourite ggplot theme.
source("gg_theme.R")

# Define the outbreak scenarios and time periods between surveys
# in the synthetic data.
trajectories <- 0:4
waiting_times <- c(3, 4, 6, 12, 18, 24, 36, 72)

# Define a burn-in period for discarding parameters.
burn_in <- 75000

# Define the model fitting output folder.
cpp_folder <- "../cpp/model_fitting/out/data_2008/degrade_time/"

# Define a text progress bar to keep the user updated.
cat("\nReading in chains of models fitted to each outbreak scenario and surveillance frequency...")
pb <- txtProgressBar(style = 3, max = length(trajectories) * length(waiting_times))

# Create space to save all chains and values used to generate the scenario.
chains <- data.frame()
true_pars <- data.frame()

# For each outbreak scenario...
for (trajectory in trajectories) {
  # Change the trajectory index to have a leading zero.
  trajectory_id <- sprintf("%.2d", trajectory)

  # Load in the posterior values used to generate the outbreak scenario.
  # Store the outbreak scenario ID.
  true_par <- fread(
    paste0(
      gsub("out", "in", cpp_folder),
      "trajectory_", trajectory_id,
      "/true_posterior.csv"
    ),
    nThread = 1
  ) %>%
    mutate(TRAJECTORY_ID = trajectory_id)

  # Append to overall data frame.
  true_pars <- rbind(true_pars, true_par)

  # For each waiting time...
  for (waiting_time in waiting_times) {
    # Change the waiting time to have a leading zero.
    waiting_time_id <- sprintf("%.2d", waiting_time)

    # Get all the chain files in the folder.
    folder <- paste0(
      cpp_folder,
      "trajectory_", trajectory_id,
      "/waiting_time_", waiting_time_id,
      "/"
    )
    chain_files <- list.files(path = folder, pattern = "pmcmc_[0-9]", full.names = TRUE)

    # For each chain file...
    for (chain_file in chain_files){

      # Load in the MCMC chains.
      chain <- fread(chain_file, header = TRUE, data.table = FALSE, nThread = 1) %>%
        mutate(CHAIN_ID = as.numeric(gsub("[0-9A-z./ ()]*([0-9]{2}).csv", "\\1", chain_file)))

      # Discard the burn-in period of the chains, and record
      # the id of the trajectory and waiting time.
      chain <- chain %>%
        filter(MCMC_STEP >= burn_in, BLOCK_STEP == max(BLOCK_STEP)) %>%
        mutate(
          WAITING_ID = waiting_time_id,
          TRAJECTORY_ID = trajectory_id
        )

      # Store in overall data frame for chains.
      chains <- rbind(chains, chain)

      # Update the progress bar.
      setTxtProgressBar(
        pb,
        (which(trajectory == trajectories) - 1) * length(waiting_times) + which(waiting_time == waiting_times)
      )
    }
  }
}

# Define a mapping to efficiently split parameter names
# by the name of the parameter and the location in the model that they apply to.
split_par_names <- true_pars %>%
  select(PAR_NAME) %>%
  rename(OLD_PAR_NAME = PAR_NAME) %>%
  unique() %>%
  separate_wider_regex(
    cols = OLD_PAR_NAME,
    patterns = c(PAR_NAME = "[A-z_]+", ISLAND_ID = "(?:_anj)|(?:_gra)|(?:_moh)|(?:_may)"),
    too_few = "align_start",
    cols_remove = FALSE
  ) %>%
  mutate(
    ISLAND_ID = ifelse(is.na(ISLAND_ID), "arch", substring(ISLAND_ID, 2))
  ) %>%
  tibble::column_to_rownames(var = "OLD_PAR_NAME")

# Update the columns of the chain values and true parameters.
chains$ISLAND_ID <- split_par_names[chains$PAR_NAME, "ISLAND_ID"]
chains$PAR_NAME <- split_par_names[chains$PAR_NAME, "PAR_NAME"]
true_pars$ISLAND_ID <- split_par_names[true_pars$PAR_NAME, "ISLAND_ID"]
true_pars$PAR_NAME <- split_par_names[true_pars$PAR_NAME, "PAR_NAME"]

# The true parameters will be drawn as line segments on the posteriors.
# Construct the coordinates for the line segments.
true_pars <- true_pars %>%
  mutate(
    x0 = PAR_VALUE,
    xend = PAR_VALUE,
    y0 = as.numeric(TRAJECTORY_ID) * (length(waiting_times) + 2) + 1,
    yend = as.numeric(TRAJECTORY_ID) * (length(waiting_times) + 2) + length(waiting_times) + 2
  )

# Define a named-vector of the model parameters.
model_pars <- c(
  p_immune_start_gra = "Initial proportion immune\n(Grande Comore)",
  p_immune_start_moh = "Initial proportion immune\n(Mohéli)",
  p_immune_start_anj = "Initial proportion immune\n(Anjouan)",
  p_immune_start_may = "Initial proportion immune\n(Mayotte)",
  intro_rate_gra = "Infection introduction rate\n(Grande Comore)",
  intro_rate_moh = "Infection introduction rate\n(Mohéli)",
  intro_rate_anj = "Infection introduction rate\n(Anjouan)",
  intro_rate_may = "Infection introduction rate\n(Mayotte)",
  overdispersion_gra = "Overdispersion\n(Grande Comore)",
  overdispersion_moh = "Overdispersion\n(Mohéli)",
  overdispersion_anj = "Overdispersion\n(Anjouan)",
  overdispersion_may = "Overdispersion\n(Mayotte)",
  ndvi_rate_gra = "NDVI-dependent transmission scalar\n(Grande Comore)",
  ndvi_rate_moh = "NDVI-dependent transmission scalar\n(Mohéli)",
  ndvi_rate_anj = "NDVI-dependent transmission scalar\n(Anjouan)",
  ndvi_rate_may = "NDVI-dependent transmission scalar\n(Mayotte)",
  trans_scale_gra = "Transmission constant\n(Grande Comore)",
  trans_scale_moh = "Transmission constant\n(Mohéli)",
  trans_scale_anj = "Transmission constant\n(Anjouan)",
  trans_scale_may = "Transmission constant\n(Mayotte)",
  p_immune_start = "Initial proportion immune",
  intro_rate = "Infection introduction rate",
  overdispersion = "Overdispersion",
  trans_scale = "Transmission constant",
  ndvi_rate = "NDVI-dependent transmission scalar"
)

# Define a named vector for identifying islands.
island_labels <- c(
  gra = "Grande Comore",
  moh = "Mohéli",
  anj = "Anjouan",
  may = "Mayotte",
  arch = "Archipelago"
)

# Defiene labels for the waiting times.
wait_id_labels <- paste0(
  "Survey every\n",
  as.numeric(unique(chains$WAITING_ID)),
  " months"
)
wait_id_labels <- c(
  wait_id_labels,
  NA, NA  # Buff out for visualisation purposes.
)
names(wait_id_labels) <- c(unique(chains$WAITING_ID), 0, 1)

# A combined figure is too large for a page, so first only plot
# the parameters for Grande Comore, Mohéli and Anjouan.
# Then produce the same figures for parameters for Mayotte and shared parameters
# for the archipelago.
# Plot the posteriors for the parameters that are independent across islands.
gg_post_island <- chains %>%
  filter(ISLAND_ID != "arch", ISLAND_ID != "may") %>%
  group_by(PAR_NAME, ISLAND_ID) %>%
  slice_sample(n = 5000) %>%
  mutate(
    ISLAND_ID = factor(ISLAND_ID, levels = names(island_labels)),
    PAR_NAME = factor(PAR_NAME, levels = names(model_pars))
  ) %>%
  group_by(ISLAND_ID, PAR_NAME, TRAJECTORY_ID, WAITING_ID) %>%
  reframe(
    DENSITY = density(PAR_VALUE, adjust = 2, from = range(PAR_VALUE)[1], to = range(PAR_VALUE)[2])$y,
    PAR_VALUE = density(PAR_VALUE, adjust = 2, from = range(PAR_VALUE)[1], to = range(PAR_VALUE)[2])$x,
    NDENSITY = DENSITY / max(DENSITY)
  ) %>%
  ggplot() +
  geom_ridgeline(
    mapping = aes(
      x = PAR_VALUE,
      y = paste(TRAJECTORY_ID, WAITING_ID),
      fill = WAITING_ID,
      height = NDENSITY
    ),
    scale = 1.25,
    min_height = 0.025,
    colour = "grey75",
    alpha = 0.8
  ) +
  geom_segment(
    data = true_pars %>%
      filter(ISLAND_ID != "arch", ISLAND_ID != "may") %>%
      mutate(ISLAND_ID = factor(ISLAND_ID, levels = names(island_labels))),
    mapping = aes(
      x = x0, y = y0, xend = xend, yend = yend,
      linetype = "Value used to generate outbreak scenario"
    )
  ) +
  scale_x_continuous("Parameter value") +
  scale_y_discrete(
    "Outbreak scenario",
    breaks = paste(sprintf("%.2d", trajectories), names(wait_id_labels)[floor(length(wait_id_labels) / 2)]),
    labels = sprintf("%.2d", trajectories),
    limits = paste(rep(sprintf("%.2d", trajectories), each = length(wait_id_labels)), names(wait_id_labels))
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
  scale_linetype_manual("", values = "42") +
  facet_grid(
    ISLAND_ID ~ PAR_NAME,
    labeller = labeller(PAR_NAME = model_pars, ISLAND_ID = island_labels),
    scales = "free"
  ) +
  gg_theme +
  theme(
    panel.border = element_rect(colour = "black", fill = NA)
  ) +
  guides(
    fill = guide_legend(title.position = "top", order = 1),
    linetype = guide_legend(title.position = "top", order = 2)
  )

# Convert to gtable to modify one of the legends.
gg_post_island <- ggplot_gtable(ggplot_build(gg_post_island))
legend_id <- grep("guide-box-top", gg_post_island$layout$name)
gg_post_island$grobs[[legend_id]]$grobs[[2]]$grobs[[2]]$x0 <- unit(0.5, "npc")
gg_post_island$grobs[[legend_id]]$grobs[[2]]$grobs[[2]]$x1 <- unit(0.5, "npc")
gg_post_island$grobs[[legend_id]]$grobs[[2]]$grobs[[2]]$y0 <- unit(0.1, "npc")
gg_post_island$grobs[[legend_id]]$grobs[[2]]$grobs[[2]]$y1 <- unit(0.9, "npc")

# Save the figure.
filename <- "fig_dt_posterior_validate_00"
ggsave(filename = paste0(filename, ".png"), plot = gg_post_island, path = "figures",
       width = 11, height = 14, dpi = 300)
ggsave(filename = paste0(filename, ".pdf"), plot = gg_post_island, path = "figures",
       width = 11, height = 14, dpi = 300)

# Plot the posteriors just for Mayotte.
gg_post_mayotte <- chains %>%
  filter(ISLAND_ID == "may") %>%
  group_by(PAR_NAME, ISLAND_ID) %>%
  slice_sample(n = 5000) %>%
  mutate(
    ISLAND_ID = factor(ISLAND_ID, levels = names(island_labels)),
    PAR_NAME = factor(PAR_NAME, levels = names(model_pars))
  ) %>%
  group_by(ISLAND_ID, PAR_NAME, TRAJECTORY_ID, WAITING_ID) %>%
  reframe(
    DENSITY = density(PAR_VALUE, adjust = 2, from = range(PAR_VALUE)[1], to = range(PAR_VALUE)[2])$y,
    PAR_VALUE = density(PAR_VALUE, adjust = 2, from = range(PAR_VALUE)[1], to = range(PAR_VALUE)[2])$x,
    NDENSITY = DENSITY / max(DENSITY)
  ) %>%
  ggplot() +
  geom_ridgeline(
    mapping = aes(
      x = PAR_VALUE,
      y = paste(TRAJECTORY_ID, WAITING_ID),
      fill = WAITING_ID,
      height = NDENSITY
    ),
    scale = 1.25,
    min_height = 0.025,
    colour = "grey75",
    alpha = 0.8
  ) +
  geom_segment(
    data = true_pars %>%
      filter(ISLAND_ID == "may") %>%
      mutate(ISLAND_ID = factor(ISLAND_ID, levels = names(island_labels))),
    mapping = aes(
      x = x0, y = y0, xend = xend, yend = yend,
      linetype = "Value used to generate outbreak scenario"
    ),
    linewidth = 1
  ) +
  scale_x_continuous("Parameter value") +
  scale_y_discrete(
    "Outbreak scenario",
    breaks = paste(sprintf("%.2d", trajectories), names(wait_id_labels)[floor(length(wait_id_labels) / 2)]),
    labels = sprintf("%.2d", trajectories),
    limits = paste(rep(sprintf("%.2d", trajectories), each = length(wait_id_labels)), names(wait_id_labels))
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
  scale_linetype_manual("", values = "42") +
  facet_grid(
    ISLAND_ID ~ PAR_NAME,
    labeller = labeller(PAR_NAME = model_pars, ISLAND_ID = island_labels),
    scales = "free"
  ) +
  gg_theme +
  theme(
    panel.border = element_rect(colour = "black", fill = NA),
    axis.title.x = element_blank()
  ) +
  guides(
    fill = guide_legend(title.position = "top", order = 1),
    linetype = guide_legend(title.position = "top", order = 2, override.aes = list(x0 = 1, x1 = 1))
  )

# Plot the posteriors for the parameters that are shared across islands.
gg_post_shared <- chains %>%
  filter(ISLAND_ID == "arch") %>%
  group_by(PAR_NAME, ISLAND_ID) %>%
  slice_sample(n = 5000) %>%
  mutate(
    ISLAND_ID = factor(ISLAND_ID, levels = names(island_labels)),
    PAR_NAME = factor(PAR_NAME, levels = names(model_pars))
  ) %>%
  group_by(ISLAND_ID, PAR_NAME, TRAJECTORY_ID, WAITING_ID) %>%
  reframe(
    DENSITY = density(PAR_VALUE, adjust = 2, from = range(PAR_VALUE)[1], to = range(PAR_VALUE)[2])$y,
    PAR_VALUE = density(PAR_VALUE, adjust = 2, from = range(PAR_VALUE)[1], to = range(PAR_VALUE)[2])$x,
    NDENSITY = DENSITY / max(DENSITY)
  ) %>%
  ggplot() +
  geom_ridgeline(
    mapping = aes(
      x = PAR_VALUE,
      y = paste(TRAJECTORY_ID, WAITING_ID),
      fill = WAITING_ID,
      height = NDENSITY
    ),
    scale = 1.25,
    min_height = 0.025,
    colour = "grey75",
    alpha = 0.8
  ) +
  geom_segment(
    data = true_pars %>% filter(ISLAND_ID == "arch"),
    mapping = aes(
      x = x0, y = y0, xend = xend, yend = yend,
      linetype = "Value used to generate outbreak scenario"
    ),
    linewidth = 1
  ) +
  scale_x_continuous("Parameter value") +
  scale_y_discrete(
    "",
    breaks = paste(sprintf("%.2d", trajectories), names(wait_id_labels)[floor(length(wait_id_labels) / 2)]),
    labels = sprintf("%.2d", trajectories),
    limits = paste(rep(sprintf("%.2d", trajectories), each = length(wait_id_labels)), names(wait_id_labels))
  ) +
  scale_fill_brewer(
    "Time period between seroprevalence surveys",
    palette = "YlGnBu",
    labels = gsub("\n", " ", gsub(
      "Survey every\n", "",
      wait_id_labels
    )),
    direction = -1,
    guide = "none"
  ) +
  scale_linetype_manual("", values = "42", guide = "none") +
  facet_grid(
    ISLAND_ID ~ PAR_NAME,
    labeller = labeller(PAR_NAME = model_pars, ISLAND_ID = island_labels),
    scales = "free"
  ) +
  gg_theme +
  theme(
    panel.border = element_rect(colour = "black", fill = NA)
  )

# Join the figures together.
gg_post <- egg::ggarrange(
  gg_post_mayotte + theme(axis.title.y = element_text(hjust = -0.9)),
  gg_post_shared,
  heights = c(1, 1), draw = FALSE
)

# Convert to gtable to modify one of the legends.
gg_post$grobs[[4]]$grobs[[10]]$grobs[[2]]$grobs[[2]]$x0 <- unit(0.5, "npc")
gg_post$grobs[[4]]$grobs[[10]]$grobs[[2]]$grobs[[2]]$x1 <- unit(0.5, "npc")
gg_post$grobs[[4]]$grobs[[10]]$grobs[[2]]$grobs[[2]]$y0 <- unit(0.1, "npc")
gg_post$grobs[[4]]$grobs[[10]]$grobs[[2]]$grobs[[2]]$y1 <- unit(0.9, "npc")

# Save the figure.
filename <- "fig_dt_posterior_validate_01"
ggsave(filename = paste0(filename, ".png"), plot = gg_post, path = "figures",
       width = 11, height = 11, dpi = 300)
ggsave(filename = paste0(filename, ".pdf"), plot = gg_post, path = "figures",
       width = 11, height = 11, dpi = 300)

# Summarise and format the data.
summary_df <- chains %>%
  bind_rows(
    true_pars %>%
      mutate(
        WAITING_ID = "Outbreak scenario",
        SAMPLE_SIZE = 1
      )
  ) %>%
  group_by(TRAJECTORY_ID, WAITING_ID, PAR_NAME, ISLAND_ID) %>%
  reframe(
    MEDIAN = median(PAR_VALUE),
    LOWER_95 = quantile(PAR_VALUE, prob = 0.025),
    UPPER_95 = quantile(PAR_VALUE, prob = 0.975)
  ) %>%
  rename(
    OUTBREAK_SCENARIO_ID = TRAJECTORY_ID,
    SURVEY_FREQ = WAITING_ID
  )

# Define a look-up table for mathematical notation for model parameters.
math_labels <- c(
  p_immune_start = "nu",
  intro_rate = "iota",
  overdispersion = "phi",
  trans_scale = "eta",
  ndvi_rate = "alpha"
)

# Rename certain scenarios to align with paper.
summary_df <- summary_df %>%
  mutate(
    ISLAND_ID = island_labels[ISLAND_ID],
    PAR_NOTATION = math_labels[PAR_NAME],
    PAR_NAME = model_pars[PAR_NAME]
  ) %>%
  relocate(PAR_NOTATION, .before = ISLAND_ID)

# Write the summary data to file.
fwrite(
  summary_df,
  file = "data/dt_posterior_validate.csv",
  sep = ",",
  encoding = "UTF-8"
)

# It would also be good to add in some metrics on the reproduction number.
# Load in the NDVI data and calculate its minimum, maximum and mean.
ndvi <- fread(
  gsub("out", "in",
    paste0(
      cpp_folder,
      "trajectory_", trajectory_id,
      "/waiting_time_", waiting_time_id,
      "/ndvi.csv"
    )
  )
) %>%
  group_by(ISLAND_ID) %>%
  reframe(
    MIN_NDVI = min(NDVI),
    MAX_NDVI = max(NDVI),
    MEAN_NDVI = mean(NDVI)
  ) %>%
  mutate(
    ISLAND_ID = setNames(c("anj", "gra", "may", "moh"), c(0, 1, 2, 3))[as.character(ISLAND_ID)]
  )

# Join the true parameters into the chain data.
rnaught_df <- chains %>%
  bind_rows(
    true_pars %>%
      mutate(WAITING_ID = "Outbreak scenario")
  )

# Pivot the chains so that the required parameters are in separate columns.
rnaught_df <- right_join(
  rnaught_df %>%
    filter(PAR_NAME == "ndvi_rate") %>%
    select(-ISLAND_ID),
  rnaught_df %>%
    expand(PAR_NAME, ISLAND_ID) %>%
    filter(PAR_NAME == "ndvi_rate"),
  by = "PAR_NAME",
  relationship = "many-to-many"
) %>%
  filter(ISLAND_ID != "arch") %>%
  rbind(
    rnaught_df %>%
      filter(PAR_NAME == "trans_scale")
  ) %>%
  select(TRAJECTORY_ID, WAITING_ID, MCMC_STEP, ISLAND_ID, PAR_NAME, PAR_VALUE) %>%
  pivot_wider(
    names_from = PAR_NAME,
    values_from = PAR_VALUE
  )

# Join in the ndvi summary metrics and calculate the reproduction number
# under each of those conditions.
# Summarise the reproduction numbers across samples.
rnaught_df <- rnaught_df %>%
  left_join(ndvi, by = "ISLAND_ID", relationship = "many-to-one") %>%
  mutate(
    MIN_R0 = exp(trans_scale),
    MAX_R0 = exp(ndvi_rate * (MAX_NDVI - MIN_NDVI) + trans_scale),
    MEAN_R0 = exp(ndvi_rate * (MEAN_NDVI - MIN_NDVI) + trans_scale)
  ) %>%
  select(MCMC_STEP, TRAJECTORY_ID, WAITING_ID, ISLAND_ID, MIN_R0:MEAN_R0) %>%
  pivot_longer(
    cols = MIN_R0:MEAN_R0,
    names_to = "R0_NAME",
    names_transform = \(x) tolower(gsub("_R0", "", x)),
    values_to = "R0_VALUE"
  ) %>%
  group_by(TRAJECTORY_ID, WAITING_ID, ISLAND_ID, R0_NAME) %>%
  reframe(
    MEDIAN = median(R0_VALUE),
    LOWER_95 = quantile(R0_VALUE, prob = 0.025),
    UPPER_95 = quantile(R0_VALUE, prob = 0.975)
  )

# Rename certain scenarios to align with paper.
rnaught_df <- rnaught_df %>%
  mutate(
    ISLAND_ID = island_labels[ISLAND_ID]
  ) %>%
  rename(
    OUTBREAK_SCENARIO_ID = TRAJECTORY_ID,
    SURVEY_FREQ = WAITING_ID
  )

# Write the summary data to file.
fwrite(
  rnaught_df,
  file = "data/dt_posterior_r0.csv",
  sep = ",",
  encoding = "UTF-8"
)
