# plot_empirical_chains.R: plot the MCMC chains of
# the model fitted to the empirical data.

# Clear the workspace.
rm(list = ls())

# Load in data manipulation and visualisation libraries.
library(ggplot2)
library(dplyr)
library(tidyr)
library(data.table)
library(stringr)
library(egg)

# Load in our favourite ggplot theme.
source("gg_theme.R")

# Define a burn-in period for discarding parameters.
burn_in <- 75000

# Define the simulation output folder.
cpp_folder <- "../cpp/model_fitting/out/data_2008/baseline_03/"

# Get all the chain files in the folder.
chain_files <- list.files(path = cpp_folder, pattern = "pmcmc_[0-9]", full.names = TRUE)

# Create space to save all chains.
chains <- data.frame()

# For each chain file...
for (chain_file in chain_files){

  # Load in the MCMC chains.
  chain <- fread(chain_file, header = TRUE, data.table = FALSE) %>%
    mutate(CHAIN_ID = as.numeric(gsub("[0-9A-z./ ()]*([0-9]{2}).csv", "\\1", chain_file)))

  # Store in overall data frame for chains.
  chains <- bind_rows(chains, chain)
}

# Calculate the limits of the parameters after the burn-in period.
par_lims <- chains %>%
  filter(MCMC_STEP >= burn_in) %>%
  group_by(PAR_NAME) %>%
  reframe(PAR_VALUE_MIN = min(PAR_VALUE),
          PAR_VALUE_MAX  = max(PAR_VALUE))

# Make sure there are no NaNs in the log-likelihood. This can cause issues.
nan_check <- chains %>%
  pivot_wider(names_from = PAR_NAME, values_from = PAR_VALUE) %>%
  filter(is.nan(LOG_LIKELIHOOD) | is.nan(lead(LOG_LIKELIHOOD, 1)))

# If there are NaNs, format the parameters ready for testing in C.
if (nrow(nan_check) > 0) {
  c_parameter_test <- nan_check %>%
    filter(is.nan(LOG_LIKELIHOOD)) %>%
    sample_n(size = 1) %>%
    select(-MCMC_STEP, -LOG_LIKELIHOOD)
  cat(paste0("chains[", seq(0, ncol(c_parameter_test) - 1),
             "][0] = ", as.numeric(c_parameter_test), ";", collapse = "\n"))
}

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
model_pars_wrapped <- str_wrap(model_pars, width = 20)
names(model_pars_wrapped) <- names(model_pars)

# Define a named vector for identifying islands.
island_labels <- c(
  gra = "Grande Comore",
  moh = "Mohéli",
  anj = "Anjouan",
  may = "Mayotte"
)

# Plot the parameter chains that are independent across islands.
gg_chains_island <- chains %>%
  filter(BLOCK_STEP == max(BLOCK_STEP), PAR_NAME != "ndvi_rate") %>%
  group_by(CHAIN_ID, PAR_NAME) %>%
  filter(PAR_VALUE != lag(PAR_VALUE) | MCMC_STEP == 0 | MCMC_STEP == max(MCMC_STEP)) %>%
  separate_wider_delim(
    cols = PAR_NAME,
    delim = "_",
    names_sep = "_",
    too_few = "align_end"
  ) %>%
  unite(
    col = "PAR_NAME",
    PAR_NAME_1:PAR_NAME_3,
    na.rm = TRUE
  ) %>%
  rename(ISLAND_ID = PAR_NAME_4) %>%
  mutate(
    ISLAND_ID = factor(ISLAND_ID , levels = names(island_labels)),
    PAR_NAME = factor(PAR_NAME, levels = names(model_pars)),
    GROUP_ID = factor(paste(CHAIN_ID, PAR_NAME, ISLAND_ID)),
    GROUP_ID = as.numeric(GROUP_ID),
    CHAIN_ID = factor(CHAIN_ID)
  ) %>%
  ggplot() +
  geom_step(mapping = aes(x = MCMC_STEP, y = PAR_VALUE, colour = CHAIN_ID, group = GROUP_ID), alpha = 0.25) +
  geom_vline(
    data = data.frame(BURN = burn_in),
    mapping = aes(xintercept = BURN, linetype = "BURN"),
    colour = "black", alpha = 0.75
  ) +
  scale_x_continuous("Step in Markov chain") +
  scale_y_continuous("Parameter value in the Markov chain", labels = scales::number) +
  scale_colour_discrete("Markov chain identification number") +
  scale_linetype_manual(
    "Burn-in threshold",
    labels = "Steps lower than this value are discarded in the posterior",
    values = "dashed"
  ) +
  facet_grid(
    PAR_NAME ~ ISLAND_ID,
    labeller = labeller(PAR_NAME = model_pars_wrapped, ISLAND_ID = island_labels),
    scales = "free_y"
  ) +
  gg_theme +
  theme(
    panel.border = element_rect(colour = "black", fill = NA),
    axis.title.x = element_blank()
  ) +
  guides(
    colour = guide_legend(title.position = "top", override.aes = list(alpha = 1), order = 1),
    linetype = guide_legend(title.position = "top", order = 2)
  )

# Plot the parameter chains that are shared across islands.
gg_chains_shared <- chains %>%
  filter(BLOCK_STEP == max(BLOCK_STEP), PAR_NAME == "ndvi_rate") %>%
  group_by(CHAIN_ID, PAR_NAME) %>%
  filter(PAR_VALUE != lag(PAR_VALUE) | MCMC_STEP == 0 | MCMC_STEP == max(MCMC_STEP)) %>%
  mutate(
    PAR_NAME = factor(PAR_NAME, levels = names(model_pars)),
    GROUP_ID = factor(paste(CHAIN_ID, PAR_NAME)),
    GROUP_ID = as.numeric(GROUP_ID),
    CHAIN_ID = factor(CHAIN_ID)
  ) %>%
  ggplot() +
  geom_step(
    mapping = aes(x = MCMC_STEP, y = PAR_VALUE, colour = CHAIN_ID, group = GROUP_ID),
    alpha = 0.25, linewidth = 1
  ) +
  geom_vline(
    data = data.frame(BURN = burn_in),
    mapping = aes(xintercept = BURN, linetype = "BURN"),
    colour = "black", alpha = 0.75
  ) +
  scale_x_continuous("Step in the Markov chain") +
  scale_y_continuous("Parameter value in the Markov chain", labels = scales::number) +
  scale_colour_discrete("Markov chain identification number") +
  scale_linetype_manual(
    "Burn-in threshold",
    labels = "Steps lower than this value are discarded in the posterior",
    values = "dashed"
  ) +
  facet_wrap(
    . ~ PAR_NAME,
    scales = "free_y",
    labeller = labeller(PAR_NAME = model_pars_wrapped),
    strip.position = "right"
  ) +
  gg_theme +
  theme(
    panel.border = element_rect(colour = "black", fill = NA),
    legend.position = "none",
    axis.title.y = element_blank()
  ) +
  guides(
    colour = guide_legend(title.position = "top", override.aes = list(alpha = 1), order = 1),
    linetype = guide_legend(title.position = "top", order = 2)
  )

# Join the figures together.
gg_chains <- egg::ggarrange(
  gg_chains_island + theme(axis.title.y = element_text(hjust = 0.2)),
  gg_chains_shared,
  heights = c(4.25, 1), draw = FALSE
)

# Save the figure.
filename <- "fig_empirical_chains"
ggsave(filename = paste0(filename, ".png"), plot = gg_chains, path = "figures",
       width = 12, height = 12, dpi = 300)
ggsave(filename = paste0(filename, ".pdf"), plot = gg_chains, path = "figures",
       device = "pdf", width = 12, height = 12, dpi = 300)
