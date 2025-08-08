# plot_empirical_predictive.R: Plot the posterior predictive distribution
# for the model fitted to the empirical data.

# Clear the workspace.
rm(list = ls())

# Load data manipulation and visualisation libraries.
library(dplyr)
library(tidyr)
library(data.table)
library(ggplot2)
library(binom)
library(ggpubr)
library(gtable)
library(grid)

# Load our favourite ggplot theme.
source("gg_theme.R")

# Define a threshold for simulations to include.
# Only simulations with an ID greater than this
# threshold will be included.
burn_in <- 75000

# Define the number of samples to use in the final estimates.
n_samples <- 2500

# Define the output cpp folder.
cpp_folder <- "../cpp/model_fitting/out/data_2008/baseline_03/"

# Load in the chain information.
chains <- fread(file = paste0(cpp_folder, "pmcmc_00.csv"), header = TRUE)

# Load in the chain information file to get the maximum number of mcmc steps
# that were completed.
n_mcmc_steps <- chains %>% tail(n = 1) %>% .$MCMC_STEP + 1

# Used this to determine which step IDs to preserve in a sample.
keep_ids <- floor(seq(n_mcmc_steps - 1, burn_in, length.out = n_samples))

# Load in the simulation IDs only first.
sim_ids <- fread(
  file = paste0(cpp_folder, "simulation_00.csv"),
  header = TRUE,
  select = c("MCMC_STEP", "BLOCK_STEP"),
  nThread = 1
)

# Get the unique simulation IDs.
unique_sim_ids <- unique(sim_ids) %>%
  group_by(MCMC_STEP) %>%
  filter(BLOCK_STEP == max(BLOCK_STEP))

# Define a function which retrieves the highest value of y
# that is less than or equal to x.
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
  header = FALSE,
  skip = keep_sim_row_ids[1],
  nThread = 1
)

# Filter the simulation data by row numbers calculated before.
# Remember to offset them by keep_sim_row_ids[1] (+ 1).
sim <- sim[keep_sim_row_ids - keep_sim_row_ids[1] + 1, ]

# Add the header to the simulation file.
names(sim) <- names(
  fread(
    file = paste0(cpp_folder, "simulation_00.csv"),
    nrows = 0
  )
)

# Load in the serology and NDVI data.
sero <- fread("../cpp/model_fitting/in/data_2008/baseline_03/seroprev.csv", header = TRUE)
ndvi <- fread("../cpp/model_fitting/in/data_2008/ndvi.csv", header = TRUE)

# Calculate the epidemiological year and epidemiological month in
# the simulated data.
sim <- sim %>%
  mutate(MONTH = ((ndvi$MONTH[1] - 1 + (TIME %/% 4)) %% 12) + 1,
         YEAR = ndvi$YEAR[1] + ((ndvi$MONTH[1] - 1 + TIME %/% 4) %/% 12),
         EPI_YEAR_START = ifelse(MONTH < 7, YEAR - 1, YEAR),
         EPI_MONTH = (MONTH + 5) %% 12 + 1)

# Get all unique date and island combinations.
unique_date_island <- dplyr::select(
  sero, ISLAND_ID, EPI_YEAR_START, EPI_MONTH
) %>%
  unique()

# Duplicate rows for each month where data is summarised of a year.
duplicate_summaries <- filter(unique_date_island, EPI_MONTH == 13) %>%
  select(-EPI_MONTH)
duplicate_summaries <- data.frame(
  ISLAND_ID = rep(duplicate_summaries$ISLAND_ID, each = 12),
  EPI_YEAR_START = rep(duplicate_summaries$EPI_YEAR_START, each = 12),
  DUMMY_EPI_MONTH = rep(seq(1, 12), times = nrow(duplicate_summaries)),
  EPI_MONTH = 13
)

# Add these to all unique date and island combinations.
unique_date_island <- unique_date_island %>%
  filter(EPI_MONTH != 13) %>%
  mutate(DUMMY_EPI_MONTH = EPI_MONTH) %>%
  bind_rows(duplicate_summaries) %>%
  arrange(EPI_YEAR_START, EPI_MONTH, DUMMY_EPI_MONTH, ISLAND_ID)

# Filter out all relevant simulation data.
relevant_sim <- inner_join(
  unique_date_island,
  sim,
  by = c("ISLAND_ID", "EPI_YEAR_START", "DUMMY_EPI_MONTH" = "EPI_MONTH")
)

# Calculate summaries for each age, across all ages, as well as adults.
each_age_sum <- group_by(
  relevant_sim, MCMC_STEP, ISLAND_ID, EPI_YEAR_START, EPI_MONTH, AGE
) %>%
  reframe(SERO_PREV = sum(R) / sum(S + E + I + R))
all_age_sum <- group_by(
  relevant_sim, MCMC_STEP, ISLAND_ID, EPI_YEAR_START, EPI_MONTH
) %>%
  reframe(SERO_PREV = sum(R) / sum(S + E + I + R)) %>%
  mutate(AGE = -1)
adult_sum <- filter(relevant_sim, AGE != 0) %>%
  group_by(MCMC_STEP, ISLAND_ID, EPI_YEAR_START, EPI_MONTH) %>%
  reframe(SERO_PREV = sum(R) / sum(S + E + I + R)) %>%
  mutate(AGE = -2)
young_sum <- filter(each_age_sum, AGE == 0) %>%
  mutate(AGE = -3)

# Union all simulation summaries.
sim_sero <- bind_rows(each_age_sum, all_age_sum) %>%
  bind_rows(adult_sum) %>%
  bind_rows(young_sum)

# Label the ID of each data entry and calculate seroprevalence.
sero <- sero %>%
  mutate(
    SERO_PREV = N_POSITIVE / N_TESTED,
    LOWER_CI = binom.confint(N_POSITIVE, N_TESTED, method = "exact")$lower,
    UPPER_CI = binom.confint(N_POSITIVE, N_TESTED, method = "exact")$upper
  )

# Calculate the year and month of empirical and simulated data.
sero <- sero %>%
  mutate(MONTH = ifelse(EPI_MONTH != 13, (EPI_MONTH - 7) %% 12 + 1, 13),
         YEAR = ifelse(MONTH >= 7, EPI_YEAR_START, EPI_YEAR_START + 1))
sim_sero <- sim_sero %>%
  mutate(MONTH = ifelse(EPI_MONTH != 13, (EPI_MONTH - 7) %% 12 + 1, 13),
         YEAR = ifelse(MONTH >= 7, EPI_YEAR_START, EPI_YEAR_START + 1))

# Rename AGE category of simulated serological data.
sim_sero <- sim_sero %>%
  rename(AGE_GROUP = AGE)

# Define the age labels.
age_labels <- paste(seq(0, 9), seq(1, 10), sep = "–")
age_labels[10] <- "9+"

# Define the labels for each facet.
# Linking ISLAND_IDs to island names.
island_name <- c("1" = "Grande Comore",
                 "3" = "Mohéli",
                 "0" = "Anjouan",
                 "2" = "Mayotte")

# Strings for calendar years and months.
year_name <- as.character(seq(2004, 2020))
names(year_name) <- year_name
month_name <- c(month.abb[seq(1, 12)], "All")
names(month_name) <- as.character(seq(1, 13))

# Create all combinations of months, year and island.
facet_df <- expand.grid(MONTH = names(month_name),
                        YEAR = as.integer(names(year_name)),
                        ISLAND_ID = names(island_name))

# Create the labels associated with each combintion.
facet_df <- facet_df %>%
  mutate(ISLAND_NAME = island_name[ISLAND_ID],
         YEAR_NAME = year_name[as.character(YEAR)],
         MONTH_NAME = month_name[MONTH]) %>%
  mutate(LABEL = paste(ISLAND_ID, YEAR, MONTH, sep = "-"),
         LABEL_NAME = paste0(MONTH_NAME, " ", YEAR)) %>%
  mutate(
    LABEL_NAME = ifelse(MONTH == 13, paste0(YEAR, "—", YEAR + 1), LABEL_NAME)
  )

# Extract all label information.
facet_label <- facet_df$LABEL_NAME
names(facet_label) <- facet_df$LABEL

# Change the group ID.
sero <- sero %>%
  mutate(
    GROUP_ID = as.numeric(factor(paste(AGE_GROUP, ISLAND_ID, YEAR, MONTH))),
    LABEL = factor(
      paste(ISLAND_ID, YEAR, MONTH, sep = "-"), levels = names(facet_label)
    )
  ) %>%
  mutate(LABEL = factor(LABEL, levels = unique(LABEL)))
sim_sero <- sim_sero %>%
  mutate(
    GROUP_ID = as.numeric(factor(paste(AGE_GROUP, ISLAND_ID, YEAR, MONTH))),
    LABEL = factor(
      paste(ISLAND_ID, YEAR, MONTH, sep = "-"), levels = names(facet_label)
    )
  ) %>%
  mutate(LABEL = factor(LABEL, levels = unique(LABEL)))

# Re-order age groups.
sero <- sero %>%
  mutate(AGE_GROUP = ifelse(AGE_GROUP == -1, -4, AGE_GROUP)) %>%
  mutate(
    AGE_GROUP = ifelse(
      (AGE_GROUP == -2) | (AGE_GROUP == -3),
      AGE_GROUP + 1,
      AGE_GROUP
    )
  )
sim_sero <- sim_sero %>%
  mutate(AGE_GROUP = ifelse(AGE_GROUP == -1, -4, AGE_GROUP)) %>%
  mutate(
    AGE_GROUP = ifelse(
      (AGE_GROUP == -2) | (AGE_GROUP == -3),
      AGE_GROUP + 1,
      AGE_GROUP
    )
  ) %>%
  mutate(AGE_GROUP = ifelse(AGE_GROUP >= 0, AGE_GROUP + 1, AGE_GROUP))

# Convert the island IDs to factors.
island_levels <- c("1", "3", "0", "2")
sim_sero <- sim_sero %>%
  mutate(ISLAND_ID = factor(ISLAND_ID, levels = island_levels))
sero <- sero %>%
  mutate(ISLAND_ID = factor(ISLAND_ID, levels = island_levels))

# Visualise the predictive posterior distributions.
gg_pred <- list()
for (island_id in island_levels) {

  # Filter the serological data for the island.
  island_sim_sero <- filter(sim_sero, ISLAND_ID == island_id)
  island_sero <- filter(sero, ISLAND_ID == island_id)

  # If Anjouan, add one row above,
  if (island_id == "0") {
    island_sim_sero$LABEL <- factor(
      island_sim_sero$LABEL,
      levels = c(as.character(unique(island_sim_sero$LABEL)), "4", "5", "6")
    )
    island_sero$LABEL <- factor(
      island_sero$LABEL,
      levels = c(as.character(unique(island_sero$LABEL)), "4", "5", "6")
    )
  } else if (island_id == "3") {  # If Mohéli, add two rows above.
    island_sim_sero$LABEL <- factor(
      island_sim_sero$LABEL,
      levels = c(as.character(unique(island_sim_sero$LABEL)))
    )
    island_sero$LABEL <- factor(
      island_sero$LABEL,
      levels = c(as.character(unique(island_sero$LABEL)))
    )
  } else if (island_id == "2") {  # For Mayotte, add two rows below.
    island_sim_sero$LABEL <- factor(
      island_sim_sero$LABEL,
      levels = c(as.character(unique(island_sim_sero$LABEL)))
    )
    island_sero$LABEL <- factor(
      island_sero$LABEL,
      levels = c(as.character(unique(island_sero$LABEL)))
    )
  } else {   # For Grande Comore, don't add any more facets!
    island_sim_sero$LABEL <- factor(
      island_sim_sero$LABEL,
      levels = c(as.character(unique(island_sim_sero$LABEL)))
    )
    island_sero$LABEL <- factor(
      island_sero$LABEL,
      levels = c(as.character(unique(island_sero$LABEL)))
    )
  }

  # Define the colour of the strip in the facets.
  strip_fill <- RColorBrewer::brewer.pal(4, "Pastel1")
  strip_fill <- strip_fill[which(levels(island_sero$ISLAND_ID) == island_id)]

  # Make the plot!
  gg_pred[[island_id]] <- ggplot(
    island_sim_sero,
    aes(x = AGE_GROUP, y = SERO_PREV, group = GROUP_ID)
  ) +
    geom_errorbar(
      data = island_sero,
      aes(ymin = LOWER_CI, ymax = UPPER_CI, alpha = "DATA"),
      width = 1, colour = "grey75"
    ) +
    geom_point(
      data = island_sero,
      aes(alpha = "DATA"),
      colour = "grey60"
    ) +
    geom_violin(
      scale = "width",
      aes(fill = ISLAND_ID, colour = ISLAND_ID),
      alpha = 0.75,
      show.legend = TRUE
    ) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
    geom_vline(xintercept = -3, linetype = "dashed", colour = "grey50") +
    scale_x_continuous(breaks = c(-4, -2, -1, seq(1, 10)),
                       labels = c("Unknown", "Young", "Adult", age_labels)) +
    scale_y_continuous(breaks = c(0, 0.5, 1.0)) +
    scale_colour_brewer("Simulated data", palette = "Set1",
                        limits = names(island_name), drop = FALSE,
                        labels = island_name) +
    scale_fill_brewer("Simulated data", palette = "Pastel1",
                      labels = island_name, drop = FALSE,
                      limits = names(island_name)) +
    scale_alpha_manual("Empirical evidence", breaks = "DATA", values = 1,
                       label = "Mean with 95%\nconfidence interval") +
    xlab("Age group") +
    ylab("Proportion of livestock RVFV-specific IgG seropositive") +
    facet_wrap(
      . ~ LABEL,
      labeller = labeller(LABEL = facet_label),
      ncol = 3,
      drop = FALSE
    ) +
    gg_theme +
    theme(
      panel.border = element_rect(colour = "black", fill = NA),
      axis.text.x = element_text(angle = 90, size = 10, hjust = 1, vjust = 0.5),
      legend.position = "right",
      strip.text = element_text(size = 12),
      strip.background = element_rect(fill = strip_fill)
    ) +
    ggtitle(as.character(island_name[as.character(island_id)])) +
    guides(
      colour = guide_legend(title.hjust = 0, title.position = "top", order = 0),
      fill = guide_legend(order = 0),
      alpha = guide_legend(order = 1, title.position = "top")
    )

  # Only add the x-axis label if in the bottom panel (i.e Moheli or Mayotte).
  if (island_id %in% c("1", "0")) {
    gg_pred[[island_id]] <- gg_pred[[island_id]] +
      theme(axis.title.x = element_blank())
  }
}

# Extract the legend from one of the figures.
legend_grob <- get_legend(gg_pred[["0"]], position = "top")

# Now organise the first legend key into a mini vertical error bar.
# First rotate the existing line segment by 90 degrees.
# Get the location of the line segment in the first sub_grob.
line_seg_id <- grep("segments", legend_grob$grobs[[1]]$grobs)
y0 <- legend_grob$grobs[[1]]$grobs[[line_seg_id]]$x0
replacement_y0 <- legend_grob$grobs[[1]]$grobs[[line_seg_id]]$y0
legend_grob$grobs[[1]]$grobs[[line_seg_id]]$x0 <- replacement_y0
legend_grob$grobs[[1]]$grobs[[line_seg_id]]$y0 <- y0
y1 <- legend_grob$grobs[[1]]$grobs[[line_seg_id]]$x1
replacement_y1 <- legend_grob$grobs[[1]]$grobs[[line_seg_id]]$y1
legend_grob$grobs[[1]]$grobs[[line_seg_id]]$x1 <- replacement_y1
legend_grob$grobs[[1]]$grobs[[line_seg_id]]$y1 <- y1

# Now add a small horiztonal line to y0 and y1.
# Create both top and bottom segments of the error bars with the same
# graphics parameters as the existing line.
top_segment <- segmentsGrob(x0 = unit(0.25, "npc"), x1 = unit(0.75, "npc"), y0 = y1, y1 = y1,
                            gp = legend_grob$grobs[[1]]$grobs[[line_seg_id]]$gp)
bottom_segment <- segmentsGrob(x0 = unit(0.25, "npc"), x1 = unit(0.75, "npc"), y0 = y0, y1 = y0,
                               gp = legend_grob$grobs[[1]]$grobs[[line_seg_id]]$gp)

# Now add to the existing gtable in the same position of the first line segment.
legend_grob$grobs[[1]] <- gtable_add_grob(x = legend_grob$grobs[[1]],
                                          grobs = list(top_segment, bottom_segment),
                                          t = legend_grob$grobs[[1]]$layout$t[line_seg_id],
                                          l = legend_grob$grobs[[1]]$layout$l[line_seg_id],
                                          name = c("top_seg", "bottom_seg"))

# Remove the box around the empirical data key.
legend_grob$grobs[[1]]$grobs[[4]] <- nullGrob()

# Extract the figure for Anjouan and convert to gtable.
anj_grob <- gg_pred[["0"]] + theme(legend.position = "none")
anj_grob <- ggplotGrob(anj_grob)

# We want to remove the row of NA plots at the bottom of the facets.
# First remove the facet strip labels.
# The bottom facets have the highest 't' value in the 'strip' arguments.
strip_ids <- grep("strip", anj_grob$layout$name)
bottom_strip_ids <- strip_ids[which(anj_grob$layout$t[strip_ids] == max(anj_grob$layout$t[strip_ids]))]
for (id in bottom_strip_ids){
  anj_grob$grobs[[id]] <- nullGrob()
}

# Next remove the bottom 'panel's.
panel_ids <- grep("panel", anj_grob$layout$name)
bottom_panel_ids <- panel_ids[which(anj_grob$layout$t[panel_ids] == max(anj_grob$layout$t[panel_ids]))]
for (id in bottom_panel_ids){
  anj_grob$grobs[[id]] <- nullGrob()
}

# Shift down all the other panels and strips.
other_strip_ids <- setdiff(strip_ids, bottom_strip_ids)
other_panel_ids <- setdiff(panel_ids, bottom_panel_ids)
other_grob_ids <- union(other_strip_ids, other_panel_ids)
shift_y <- max(diff(anj_grob$layout$t[other_grob_ids]))
anj_grob$layout$t[other_grob_ids] <- anj_grob$layout$t[other_grob_ids] + shift_y
anj_grob$layout$b[other_grob_ids] <- anj_grob$layout$b[other_grob_ids] + shift_y

# Delete the highest y-axis.
axis_l_ids <- grep("axis-l", anj_grob$layout$name)
axis_l_ids <- axis_l_ids[which(anj_grob$layout$t[axis_l_ids] == min(anj_grob$layout$t[axis_l_ids]))]
for (id in axis_l_ids){
  anj_grob$grobs[[id]] <- nullGrob()
}

# Set the extent of the y-axis label to the new highest panel.
ylab_l_id <- grep("ylab-l", anj_grob$layout$name)
max_panel_height <- min(anj_grob$layout$t[grep("panel", anj_grob$layout$name)])
anj_grob$layout$t[ylab_l_id] <- max_panel_height

# We want to swap the location of cells from the title to the old highest strip,
# with the old highest strip to the old highest x axis.
# Get the range of title to the old highest strip.
first_layout_range <- c(
  anj_grob$layout$t[grep("^title", anj_grob$layout$name)],
  anj_grob$layout$b[grep("axis-t-1-1", anj_grob$layout$name)]
)
second_layout_range <- c(
  anj_grob$layout$b[grep("axis-t-1-1", anj_grob$layout$name)] + 1,
  anj_grob$layout$b[grep("axis-b-1-1", anj_grob$layout$name)]
)
anj_grob$heights <- anj_grob$heights[c(
  1:(first_layout_range[1] - 1),
  second_layout_range[1]:second_layout_range[2],
  first_layout_range[1]:first_layout_range[2],
  (second_layout_range[2] + 1):length(anj_grob$heights)
)]
anj_grob$layout$t[grep("^title", anj_grob$layout$name)] <- second_layout_range[1]
anj_grob$layout$b[grep("^title", anj_grob$layout$name)] <- second_layout_range[1]

# Add in the legend to be on top of Anjouan.
anj_grob_final <- gtable_add_grob(
  x = anj_grob,
  grobs = legend_grob,
  t = first_layout_range[1],
  b = first_layout_range[2],
  l = 6, r = 15
)

# Arrange all in a grid.
p1 <- ggpubr::ggarrange(plotlist = list(gg_pred[["1"]] + theme(legend.position = "none"),
                                        gg_pred[["3"]] + theme(legend.position = "none")),
                        ncol = 1, nrow = 2, heights = c(4.65, 3.45))
p2 <- ggpubr::ggarrange(plotlist = list(anj_grob_final,
                                        gg_pred[["2"]] + theme(legend.position = "none")),
                        ncol = 1, nrow = 2, heights = c(4.65, 3.45))
p3 <- ggpubr::ggarrange(plotlist = list(p1, p2), ncol = 2)

# Save the figure and crop.
file_name <- "fig_empirical_predictive"
ggsave(filename = paste0(file_name, ".png"), plot = p3, width = 16, height = 16, dpi = 300,
       scale = 1.05, path = "figures", bg = "white")
ggsave(filename = paste0(file_name, ".pdf"), plot = p3, width = 16, height = 16, dpi = 300,
       scale = 1.05, path = "figures", bg = "white")
