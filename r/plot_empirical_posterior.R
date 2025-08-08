# plot_empirical_posteriors.R: plot the posterior distribution of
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
library(truncnorm)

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
  separate_wider_regex(
    cols = PAR_NAME,
    patterns = c(PAR_NAME = "[A-z_]+", ISLAND_ID = "(?:_anj)|(?:_gra)|(?:_moh)|(?:_may)"),
    too_few = "align_start"
  ) %>%
  group_by(PAR_NAME) %>%
  reframe(PAR_VALUE_MIN = min(PAR_VALUE),
          PAR_VALUE_MAX  = max(PAR_VALUE))

# Now let's construct the prior information.
# Use the first cpp folder to get the prior info.
prior <- fread(file = paste0(cpp_folder, "pmcmc_priors.csv"), header = TRUE)

# Split names of shared parameters.
prior <- prior %>%
  separate_wider_regex(
    cols = PAR_NAME,
    patterns = c(PAR_NAME = "[A-z_]+", ISLAND_ID = "(?:_anj)|(?:_gra)|(?:_moh)|(?:_may)"),
    too_few = "align_start"
  ) %>%
  mutate(
    ISLAND_ID = ifelse(is.na(ISLAND_ID), "arch", substring(ISLAND_ID, 2))
  )

# Separate out the prior parameters. There can be at most four.
prior <- prior %>%
  mutate(PRIOR_PARS = gsub("-(?-)", replacement = ",", PRIOR_PARS),
         PRIOR_PARS = gsub("^,", replacement = "-", PRIOR_PARS)) %>%
  separate_wider_delim(cols = PRIOR_PARS, too_few = "align_start", delim = ",",
                       names = paste0("PRIOR_PAR", 1:4)) %>%
  mutate_at(.vars = paste0("PRIOR_PAR", 1:4), as.numeric)

# Calculate the limits of the priors.
prior <- prior %>%
  left_join(par_lims, by = "PAR_NAME")

# Define a map from prior distribution names to R probability density functions.
prior_to_r <- c(beta = (\(x, shape1, shape2, ...) dbeta(x = x, shape1 = shape1, shape2 = shape2)),
                exponential = (\(x, mean, ...) dexp(x = x, rate = 1 / mean)),
                norm = (\(x, mu, sd, ...) dnorm(x = x, mean = mu, sd = sd)),
                rtnorm = (\(x, mu, sd, b, ...) dtruncnorm(x = x, mean = mu, sd = sd, b = b)),
                ltnorm = (\(x, mu, sd, a, ...) dtruncnorm(x = x, mean = mu, sd = sd, a = a)))

# Expand the limits of the priors in order to draw the priors.
prior <- prior %>%
  rowwise() %>%
  mutate(PAR_VALUE = list(seq(from = PAR_VALUE_MIN, to = PAR_VALUE_MAX, length.out = 1000))) %>%
  unnest(PAR_VALUE)

# Evaluate the priors at the specified parameter values.
prior <- prior %>%
  rowwise() %>%
  mutate(PRIOR_VALUE = prior_to_r[PRIOR_DIST][[1]](PAR_VALUE, PRIOR_PAR1, PRIOR_PAR2, PRIOR_PAR3, PRIOR_PAR4))

# Scale the prior values for visualisation.
prior <- prior %>%
  group_by(PAR_NAME, ISLAND_ID) %>%
  mutate(PRIOR_VALUE = PRIOR_VALUE / max(PRIOR_VALUE))

# Set the scenario name for the prior.
prior <- prior %>%
  mutate(DISTRIBUTION = "Prior")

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

# Discard burn in and prepare for visualisation.
post <- chains %>%
  filter(MCMC_STEP >= burn_in, BLOCK_STEP == max(BLOCK_STEP)) %>%
  separate_wider_regex(
    cols = PAR_NAME,
    patterns = c(PAR_NAME = "[A-z_]+", ISLAND_ID = "(?:_anj)|(?:_gra)|(?:_moh)|(?:_may)"),
    too_few = "align_start"
  ) %>%
  mutate(
    ISLAND_ID = ifelse(is.na(ISLAND_ID), "arch", substring(ISLAND_ID, 2))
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
model_pars_wrapped <- str_wrap(model_pars, width = 20)
names(model_pars_wrapped) <- names(model_pars)

# Define a named vector for identifying islands.
island_labels <- c(
  gra = "Grande Comore",
  moh = "Mohéli",
  anj = "Anjouan",
  may = "Mayotte",
  arch = "Archipelago"
)

# Plot the posteriors for the parameters that are independent across islands.
gg_post_island <- post %>%
  filter(ISLAND_ID != "arch") %>%
  mutate(
    ISLAND_ID = factor(ISLAND_ID, levels = names(island_labels)),
    PAR_NAME = factor(PAR_NAME, levels = names(model_pars)),
    GROUP_ID = factor(paste(PAR_NAME, ISLAND_ID)),
    GROUP_ID = as.numeric(GROUP_ID)
  ) %>%
  ggplot() +
  geom_histogram(
    mapping = aes(x = PAR_VALUE, y = after_stat(ndensity), fill = ISLAND_ID, group = GROUP_ID, linetype = "Posterior"),
    bins = 30,
    alpha = 0.75,
    colour = "white"
  ) +
  geom_line(
    data = prior %>%
      filter(ISLAND_ID != "arch") %>%
      mutate(ISLAND_ID = factor(ISLAND_ID, levels = names(island_labels))),
    mapping = aes(
      x = PAR_VALUE,
      y = PRIOR_VALUE,
      linetype = DISTRIBUTION
    )
  ) +
  scale_x_continuous("Parameter value in the Markov chain") +
  scale_y_continuous("Normalised density", labels = scales::number) +
  scale_fill_brewer("Location", palette = "Set1", labels = island_labels, drop = FALSE, guide = "none") +
  scale_linetype_manual("Distribution", limits = c("Prior", "Posterior"), values = c("dashed", "solid")) +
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
    linetype = guide_legend(title.position = "top", order = 1)
  )

# Plot the posteriors for the parameters that are shared across islands.
gg_post_shared <- post %>%
  filter(ISLAND_ID == "arch") %>%
  mutate(
    ISLAND_ID = factor(ISLAND_ID, levels = names(island_labels)),
    PAR_NAME = factor(PAR_NAME, levels = names(model_pars)),
    GROUP_ID = factor(paste(PAR_NAME, ISLAND_ID)),
    GROUP_ID = as.numeric(GROUP_ID)
  ) %>%
  ggplot() +
  geom_histogram(
    mapping = aes(x = PAR_VALUE, y = after_stat(ndensity), fill = ISLAND_ID, group = GROUP_ID, linetype = "Posterior"),
    bins = 30,
    alpha = 0.75,
    colour = "white"
  ) +
  geom_line(
    data = prior %>%
      filter(ISLAND_ID == "arch") %>%
      mutate(ISLAND_ID = factor(ISLAND_ID, levels = names(island_labels))),
    mapping = aes(
      x = PAR_VALUE,
      y = PRIOR_VALUE,
      linetype = DISTRIBUTION
    )
  ) +
  scale_x_continuous("Parameter value") +
  scale_y_continuous("Normalised density", labels = scales::number) +
  scale_fill_brewer("Island", palette = "Set1", labels = island_labels, drop = FALSE, guide = "none") +
  facet_grid(
    ISLAND_ID ~ PAR_NAME,
    labeller = labeller(PAR_NAME = model_pars, ISLAND_ID = island_labels),
    scales = "free"
  ) +
  gg_theme +
  theme(
    panel.border = element_rect(colour = "black", fill = NA),
    legend.position = "none",
    axis.title.y = element_blank()
  )

# Join the figures together.
gg_post <- egg::ggarrange(
  gg_post_island + theme(axis.title.y = element_text(hjust = 0.32)),
  gg_post_shared,
  heights = c(4.25, 1), draw = FALSE
)

# Save the figure.
filename <- "fig_empirical_posterior"
ggsave(filename = paste0(filename, ".png"), plot = gg_post, path = "figures",
       width = 12, height = 12, dpi = 300)
ggsave(filename = paste0(filename, ".pdf"), plot = gg_post, path = "figures",
       device = "pdf", width = 12, height = 12, dpi = 300)

# Define a look-up table for mathematical notation for model parameters.
math_labels <- c(
  p_immune_start = "nu",
  intro_rate = "iota",
  overdispersion = "phi",
  trans_scale = "eta",
  ndvi_rate = "alpha"
)

# Summarise and format the data.
summary_df <- post %>%
  filter(CHAIN_ID == 0) %>%
  filter(MCMC_STEP %in% sample(unique(MCMC_STEP), size = 5000)) %>%
  group_by(MCMC_STEP) %>%
  mutate(SAMPLE_ID = cur_group_id() - 1) %>%
  ungroup() %>%
  select(CHAIN_ID, SAMPLE_ID, PAR_NAME, ISLAND_ID, PAR_VALUE) %>%
  mutate(
    ISLAND_ID = island_labels[ISLAND_ID],
    PAR_NOTATION = math_labels[PAR_NAME],
    PAR_NAME = model_pars[PAR_NAME]
  ) %>%
  relocate(PAR_NOTATION, .before = ISLAND_ID)

# Write the summary data to file.
fwrite(
  summary_df,
  file = "data/empirical_posterior.csv",
  sep = ",",
  encoding = "UTF-8"
)
