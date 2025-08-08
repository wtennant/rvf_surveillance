// particle.cpp: Definition of constructor, deconstructor and member functions
// of the Particle class. The Particle class is used to run a Bootstrap particle
// filter of the simulation given empirical data.
#include <chrono>             // Time for RNG seeding.
#include <format>             // Formatting output strings Python-style.
#include <iostream>           // Input output stream.
#include <omp.h>              // OpenMP parallelism.
#include "math.h"             // Maximum, logarithm, exponential.
#include "string.h"           // Memory setting.
#include "gsl/gsl_randist.h"  // Resampling particles.
#include "gsl/gsl_permute.h"  // Applying permutations of a vector.
#include "gsl/gsl_sf_gamma.h" // Evaluating log-likelihood.
#include "gsl/gsl_sort_int.h" // Sorting of ints.
#include "config.h"           // Configuration of the particle filter.
#include "particle.h"         // Particle class definition.

// Constructor of the Particle class.
Particle::Particle(Data *data, Parameters *pars, int in_n_particles, int id, bool explore) : max_resamples(data->sero->n_obs),
                                                                                             n_particles(in_n_particles), n_steps(pars->n_steps),
                                                                                             n_age(pars->n_age), n_island(pars->n_island),
                                                                                             n_inf_states(pars->n_inf_states)
{
    // Set up the random number generator.
    rng = gsl_rng_alloc(gsl_rng_mt19937);
    gsl_rng_set(rng, std::chrono::system_clock::now().time_since_epoch().count() + id);

    // Delcare space for the weights of each particle.
    particle_weights = new double[n_particles];
    log_particle_weights = new double[n_particles];
    cumulative_particle_weights = new double[n_particles];

    // Declare space for the times at which filtering occurs.
    resampling_times = new int[max_resamples];

    // Allocate space for the particle IDs that are resampled at each filtering time.
    sampled_particle_ids = new int[n_particles * max_resamples];

    // Allocate space to store the permutation of sorting sampled particle IDs.
    temp_sampled_particle_ids = new int[n_particles];
    temp_sim = new unsigned int[n_particles];

    // Allocate space to store the effective sample size at each filtering time.
    eff_sample_size = new double[max_resamples];

    // Allocate space fo the marginal log-likelihood at each filtering time.
    marginal_log_likelihood = new double[max_resamples];

    // Observation ID at each filtering time.
    obs_id_at_filter_times = new int[max_resamples];

    // Allocate space for simulation compartment indices for each particle and time point.
    sim_comp_idx = new int[n_particles * (n_steps + 1)];

    // Convert the file ID to have a leading zero if necessary.
    char id_string[5];
    sprintf(id_string, "%.2d", id);

    // Attempt to open the file.
    if (RVF_APPEND == 0)
    {
        file_ess.open(static_cast<std::string>(RVF_ODIR) + static_cast<std::string>(RVF_DIRSUFFIX) + "ess_" + (explore ? "explore_" : "") + id_string + ".csv", std::fstream::out);
    }
    else
    {
        file_ess.open(static_cast<std::string>(RVF_ODIR) + static_cast<std::string>(RVF_DIRSUFFIX) + "ess_" + (explore ? "explore_" : "") + id_string + ".csv", std::fstream::out | std::fstream::app);
    }

    // Check that the file is ready for writing.
    if (!file_ess.is_open())
    {
        std::cout << "Error: there was a problem opening the file for writing";
        std::cout << " effective sample size (ESS) output." << std::endl;
        exit(2);
    }
    else
    {
        // Write headers to file if not appending.
        if (RVF_APPEND == 0)
        {
            file_ess << "RUN_ID,FILTER_ID,FILTER_TIME,DATA_OBS_ID,ESS,MARGINAL_LL";
            file_ess.flush();
        }
    }
}

// Default deconstructor of the Particle class.
Particle::~Particle()
{
    // Free up the random number generator.
    gsl_rng_free(rng);

    // Release dynamically allocated memory.
    delete[] particle_weights;
    delete[] log_particle_weights;
    delete[] cumulative_particle_weights;
    delete[] sampled_particle_ids;
    delete[] resampling_times;
    delete[] temp_sampled_particle_ids;
    delete[] temp_sim;
    delete[] eff_sample_size;
    delete[] marginal_log_likelihood;
    delete[] obs_id_at_filter_times;
    delete[] sim_comp_idx;

    // Close the effective sample size file.
    file_ess.close();
}

// Bootstrap particle filter that evaluates the marginal log-likelihood
// of the data given the model parameters.
double Particle::ParticleFilter(Data *data, Parameters *pars, Simulation *sim)
{
    // Initialise the marginal log-likelihood.
    marginal_log_likelihood[0] = 0.0;

    // Reset the resampling ID which keeps track of how many
    // resampling time points have been reached in the data
    // Note that this may be different to the number of observations in the
    // data as multiple data observations may occur at the same time.
    resample_id = 0;

    // Set the weight of each particle to zero.
    memset(log_particle_weights, 0, n_particles * sizeof(double));

// Create a parallel region with the requested number of threads.
#pragma omp parallel num_threads(RVF_NTHREAD_PARTICLES) shared(data, pars, sim)
    {
        // Initialise the important data observation times to keep track of.
        int prev_t_end = 0;          // The final time point of the previous data.
        int curr_t_end = prev_t_end; // The final time point in the current data.

        // Initialise the index for data observations.
        int obs_idx = 0;

        // Until we run out of data...
        while (obs_idx < data->sero->n_obs)
        {
            // Update the time where resampling will next occur.
            curr_t_end = data->sero->sim_t_end[obs_idx];

// For every particle, simulate and update the log-likelihood.
// We can parallelise this loop and do not need to synchronise the threads.
// Scheduling the threads dynamically might be better here.
#pragma omp for schedule(dynamic, RVF_OMP_CHUNK)
            for (int p = 0; p < n_particles; ++p)
            {
                // Get the working ID of the thread.
                int thread_id = omp_get_thread_num();
                int p_obs_idx = obs_idx;

                // Run the simulation on all particles between the desired time points.
                sim->Simulate(data, pars, prev_t_end, curr_t_end, p, thread_id);

                // Until we run out of data, or the next data point (for the particle) requires
                // further model simulations (is beyond curr_t_end), then...
                // note: the data is time ordered.
                while ((p_obs_idx < data->sero->n_obs) && (curr_t_end == data->sero->sim_t_end[p_obs_idx]))
                {
                    // Update the weight of each particle based on the log-likelihood
                    // of the currently observed data given the simulation output.
                    CalculateWeights(data, pars, sim, p_obs_idx, p);

                    // Move onto the next data point.
                    ++p_obs_idx;
                }
            }
            // There is an implicit barrier here, which is essential before resampling.

            // Now move the data index to the first observation at the next time point.
            while ((obs_idx < data->sero->n_obs) && (curr_t_end == data->sero->sim_t_end[obs_idx]))
            {
                ++obs_idx;
            }

// Now on a single thread, resample the particles based on their weights.
#pragma omp single
            {
                // Increment the log-likelihood using the weights.
                marginal_log_likelihood[resample_id] = resample_id > 0 ? marginal_log_likelihood[resample_id - 1] : 0.0;
                marginal_log_likelihood[resample_id] += MeanLogWeights();

                // Normalise the particle weights.
                NormaliseWeights();

                // Calcualte the effective sample size given the stored normalised weights.
                CalculateESS();

                // Resample the particles based on their weight up to time curr_t_end.
                Resample(sim, curr_t_end, obs_idx - 1);

                // Set the weight of each particle back to zero.
                memset(log_particle_weights, 0, n_particles * sizeof(double));
            }
            // There is an implicit barrier here, which is essential before simulating again.

            // Update to the latest simulation time.
            prev_t_end = curr_t_end;
        }

        // Should the remainder of the time steps be run?
        if (RVF_RUN_EXTRA == 1)
        {
            // Then, set the final simulation time to the end time point.
            curr_t_end = n_steps;

// and for every particle...
#pragma omp for schedule(dynamic, RVF_OMP_CHUNK) nowait
            for (int p = 0; p < n_particles; ++p)
            {
                // Get the working ID of the thread.
                int thread_id = omp_get_thread_num();

                // Run the remainder of the simulation.
                sim->Simulate(data, pars, prev_t_end, curr_t_end, p, thread_id);
            }
            // Thread synchronisation is not necessary here.
        }
    }

    // Return the log-likelihood.
    return marginal_log_likelihood[resample_id - 1];
}

// Resample particles based on their weight (marginal log-likelihood).
void Particle::Resample(Simulation *sim, int sampling_t, int obs_id)
{
    // Sample the new particle IDs given the particle weights.
    // Here we will use systematic resampling.
    // Generate a uniform random number u.
    double u = gsl_ran_flat(rng, 0.0, 1.0 / static_cast<double>(n_particles));
    int resampled_p_id = 0;
    int p_id = resample_id;
    int p = 0;

    // For each particle index...
    // Since u <= 1, and cumulative_weights <= 1, then
    // this loop is guaranteed to end.
    while (p < n_particles)
    {
        // Use the particle weights to determine the
        // particle ID corresponding to u.
        if (u <= cumulative_particle_weights[resampled_p_id])
        {
            // If u falls within the cumulative particle weights
            // up to that particle ID, then, this is the corresponding particle ID.
            sampled_particle_ids[p_id] = resampled_p_id;

            // Note the corresponding compartment index for all time points in the
            // since the last resampling time.
            for (int t = (resample_id > 0 ? resampling_times[resample_id - 1] : 0); t < sampling_t; ++t)
            {
                sim_comp_idx[p * (n_steps + 1) + t] = resampled_p_id * (n_steps + 1) * n_island * n_age * n_inf_states +
                                                      t * n_island * n_age * n_inf_states;
            }

            // Calculate the next strata limit.
            u += 1.0 / static_cast<double>(n_particles);

            // Particle IDs are separated by the maximum number of filters
            // in sampled_particle_ids. This is to maintain consistency with
            // (particle, time) ordering.
            p_id += max_resamples;
            ++p;
        }
        else
        {
            // Otherwise, try the next cumulative particle weight.
            ++resampled_p_id;
        }
    }

    // What remains is to replace the *chain* of resampled particle IDs at each resampling time.
    // Note that we cannot use permutation algorithms since we may have duplicate IDs.
    for (int i = 0; i < resample_id; ++i)
    {
        for (int p = 0; p < n_particles; ++p)
        {
            int sampled_p = sampled_particle_ids[p * max_resamples + resample_id];
            temp_sampled_particle_ids[p] = sampled_particle_ids[sampled_p * max_resamples + i];
        }
        for (int p = 0; p < n_particles; ++p)
        {
            sampled_particle_ids[p * max_resamples + i] = temp_sampled_particle_ids[p];
            for (int t = (i > 0 ? resampling_times[i - 1] : 0); t < resampling_times[i]; ++t)
            {
                sim_comp_idx[p * (n_steps + 1) + t] = sampled_particle_ids[p * max_resamples + i] * (n_steps + 1) * n_island * n_age * n_inf_states +
                                                      t * n_island * n_age * n_inf_states;
            }
        }
    }

    // Copy across the information at the final time step for all islands and age groups.
    for (int i_a_s = 0; i_a_s < n_island * n_age * n_inf_states; ++i_a_s)
    {

        // Initialise the index for temporary storage.
        int tmp_idx = 0;

        // For every possible particle, copy the simulation outputs at the current resampling time
        // into temporary storage space given the resampled particle IDs.
        for (int p = 0; p < n_particles; ++p)
        {

            // Initialise the index which corresponds to the compartment information for the sampled particle.
            int from_comp_idx = sampled_particle_ids[p * max_resamples + resample_id] * (n_steps + 1) * n_island * n_age * n_inf_states +
                                sampling_t * n_island * n_age * n_inf_states + i_a_s;

            // Copy across each infection state into temporary storage.
            temp_sim[tmp_idx] = sim->comps[from_comp_idx];

            // Move onto the next set of temporary storage.
            ++tmp_idx;
        }

        // Reset the temporary storage index.
        tmp_idx = 0;

        // Initialise the index which corresponds to the compartment information for particle 0.
        int to_comp_idx = sampling_t * n_island * n_age * n_inf_states + i_a_s;

        // For every possible particle, copy the simulation outputs at the current resampling time
        // into temporary storage space given the resampled particle IDs.
        for (int p = 0; p < n_particles; ++p)
        {

            // Copy across each infection state into temporary storage.
            sim->comps[to_comp_idx] = temp_sim[tmp_idx];

            // Move onto the next set of temporary storage.
            ++tmp_idx;
            to_comp_idx += (n_steps + 1) * n_island * n_age * n_inf_states;
        }
    }

    // Record the corresponding data observation at the resampling time.
    obs_id_at_filter_times[resample_id] = obs_id;

    // Record the resampling time and increment the resampling time ID.
    resampling_times[resample_id] = sampling_t;
    ++resample_id;
}

// Get the compartment index corresponding to particle p and time t.
int Particle::GetCompIdx(int p, int t)
{
    // If the requested time exceeds the most recent resampling time, then
    // we just use standard compartment indexing.
    if (t >= (resample_id > 0 ? resampling_times[resample_id - 1] : 0))
    {
        return p * (n_steps + 1) * n_island * n_age * n_inf_states + t * n_island * n_age * n_inf_states;
    }
    else
    {
        return sim_comp_idx[p * (n_steps + 1) + t];
    }
}

// Evaluate the log-likelihood of the current data entry given simulation output.
void Particle::CalculateWeights(Data *data, Parameters *pars, Simulation *sim, int obs_id, int p)
{
    // Calculate the time points in the simulation to aggregate over.
    int start_sim_time = data->sero->sim_t_start[obs_id];
    int end_sim_time = data->sero->sim_t_end[obs_id];

    // Add in a safe guard to ensure the simulation is not run past the
    // available NDVI data.
    // Recall one more piece of information is generated than steps in the simulation.
    end_sim_time = (end_sim_time > n_steps) ? n_steps : end_sim_time;

    // Get the corresponding island for the data.
    int island_id = data->sero->island_id[obs_id];
    double overdispersion = pars->overdispersion[island_id];

    // Extract the age information.
    int sim_age_min = data->sero->sim_age_min[obs_id];
    int sim_age_max = data->sero->sim_age_max[obs_id];

    // Extract the information from the empirical data, and
    // pre-calculate a value required to calculate the likelihood.
    unsigned int n = static_cast<unsigned int>(data->sero->n_tested[obs_id]);
    unsigned int k = static_cast<unsigned int>(data->sero->n_positive[obs_id]);
    double binom_fixed = gsl_sf_lnchoose(n, k);

    // For the particle, calculate the log-likelihood.
    // Count up the number of recovered and total number of individuals in
    // the requested age bracket and simulation time.
    unsigned int recovered = 0;
    unsigned int total_pop = 0;
    for (int t = start_sim_time; t <= end_sim_time; ++t)
    {
        // Calculate the compartment index at (p=p, t=t, i=0, age=0, state=S).
        int comp_idx = GetCompIdx(p, t);

        // Initialise the index for simulation compartments to point towards the correct island
        // (p=p, t=start_sim_time, i=island_id, age=0, state=S).
        comp_idx += island_id * n_age * n_inf_states;

        // Iterate through the appropriate age groups.
        for (int age = sim_age_min; age <= sim_age_max; ++age)
        {
            recovered += sim->comps[comp_idx + age * n_inf_states + R];
            total_pop += sim->comps[comp_idx + age * n_inf_states + S] + sim->comps[comp_idx + age * n_inf_states + E] + sim->comps[comp_idx + age * n_inf_states + I];
        }
    }

    // Add in the recovered to the total population.
    total_pop += recovered;

    // Calculate the proportion over the entire time period and age
    // group that are seropositive.
    double prob_sero_pos = static_cast<double>(recovered) / static_cast<double>(total_pop);

    // Calculate the log-likelihood of the observation given the seroprevalence
    // in the simulated population.
    if ((recovered == total_pop) || (recovered == 0))
    {
        // If we are in the boundary case, where all simulated individuals are
        // either all seropositive, or all seronegative, then adjust the log-likelihood
        // appropriately.
        if ((recovered == total_pop) && (n == k))
        {
            log_particle_weights[p] += 0.0; // Certainty.
        }
        else if ((recovered == 0) && (k == 0))
        {
            log_particle_weights[p] += 0.0; // Certainty.
        }
        else
        {
            log_particle_weights[p] -= 1e10; // Impossible.
        }
    }
    else if (recovered > total_pop)
    {
        // If seroprevalence is greater than one, something has gone wrong!
        std::cout << "Weights could not be calculated due to an overflow issue." << std::endl;
        exit(5);
    }
    else
    {
        // Calculate the log-likelihood using a beta-binomial distribution.
        double a = prob_sero_pos / overdispersion;
        double b = (1.0 - prob_sero_pos) / overdispersion;
        log_particle_weights[p] += binom_fixed;
        log_particle_weights[p] += gsl_sf_lngamma(k + a) + gsl_sf_lngamma(n - k + b) - gsl_sf_lngamma(a + n + b);
        log_particle_weights[p] += gsl_sf_lngamma(a + b) - gsl_sf_lngamma(a) - gsl_sf_lngamma(b);
    }
}

// Compute the log of the mean of all (logged) particle weights.
double Particle::MeanLogWeights()
{
    // Define the initial suggested maximum logLikelihood;
    double max_val = log_particle_weights[0];

    // Find the maximum logLikelihood over all tested particles.
    for (int p = 1; p < n_particles; ++p)
    {
        max_val = (max_val < log_particle_weights[p]) ? log_particle_weights[p] : max_val;
    }

    // Define the initial sum of exponentials.
    double sum_exponentials = 0.0;

    // For each particle, calculate the difference between the log-Likelihoods with the max
    // log-likelihood and exponentiate, then sum up.
    for (int p = 0; p < n_particles; ++p)
    {
        sum_exponentials += exp(log_particle_weights[p] - max_val);
    }

    // Return the result of the log of a sum of exponentials, factoring in the total number of particles.
    double result = max_val + log(sum_exponentials) - log(n_particles);

    // Return the average log-likelihood.
    return result;
}

// Normalise logged particle weights (on the un-logged scale)
void Particle::NormaliseWeights()
{
    // Define the initial suggested maximum logLikelihood;
    double max_val = log_particle_weights[0];

    // Find the maximum logLikelihood over all tested particles.
    for (int p = 1; p < n_particles; ++p)
    {
        max_val = (max_val < log_particle_weights[p]) ? log_particle_weights[p] : max_val;
    }

    // Define the initial sum of exponentials.
    double sum_exponentials = 0.0;

    // For each particle, calculate the difference between the log-Likelihoods with the max
    // log-likelihood and exponentiate, then sum up.
    for (int p = 0; p < n_particles; ++p)
    {
        particle_weights[p] = exp(log_particle_weights[p] - max_val);
        sum_exponentials += particle_weights[p];
    }

    // Normalise the weights and calculate the cumulative particle weights.
    for (int p = 0; p < n_particles; ++p)
    {
        particle_weights[p] /= sum_exponentials;
        cumulative_particle_weights[p] = (p > 0 ? cumulative_particle_weights[p - 1] : 0) + particle_weights[p];
    }
}

// Function to calculate the effective sample size of the particles at the current resampling time.
void Particle::CalculateESS()
{
    // First calculate the sum of the normalised weights squared.
    // Initialise the sum of squared weights.
    double sum_sq_w = 0;

    // Add up by looping through all particle weights.
    for (int p_id = 0; p_id < n_particles; ++p_id)
    {
        sum_sq_w += particle_weights[p_id] * particle_weights[p_id];
    }

    // Invert and store the sum of squared weights at the current resampling time.
    eff_sample_size[resample_id] = 1.0 / sum_sq_w;
}

// Function to write the effective sample size at each filtering time to file.
void Particle::WriteESS(int run_id)
{
    // For every filtering time...
    for (int ft_id = 0; ft_id < resample_id; ++ft_id)
    {
        // Record the run ID, filtering time, and ESS.
        file_ess << "\n"
                 << run_id << "," << ft_id << "," << resampling_times[ft_id] << ",";
        file_ess << obs_id_at_filter_times[ft_id] << "," << eff_sample_size[ft_id] << ",";
        file_ess << marginal_log_likelihood[ft_id];
    }

    // Flush the contents of the buffer to file.
    file_ess << std::flush;
}