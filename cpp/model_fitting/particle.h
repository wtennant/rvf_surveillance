// particle.h: Defines the class Particle used to run a Bootstrap particle
// filter on the simulated data given the empirical data.
#include "gsl/gsl_rng.h" // Random number generator.
#include "data.h"        // Definition of data classes.
#include "simulation.h"  // Definition of simulation class.

#ifndef PARTICLE_H
#define PARTICLE_H

class Particle
{
public:
    Particle(Data *data, Parameters *pars, int in_n_particles, int id, bool explore = false); // Constructor.
    ~Particle();                                                                              // Default deconstructor.

    // Run a Bootstrap particle filter.
    double ParticleFilter(Data *data, Parameters *pars, Simulation *sim);

    // Return the number of particles in the particle filter.
    int GetParticleNum() { return n_particles; }

    // Return the compartment index corresponding to particle p at time t.
    int GetCompIdx(int p, int t);

    // Function to write the effective sample size at each filtering time to file.
    void WriteESS(int run_id);

private:
    // Counter to keep track of how many resamples have occurred in the particle filter.
    int resample_id;
    int max_resamples; // Maximum number of resampling times.

    // Define the number of particles in the particle filter.
    int n_particles;

    // Copies of the number of islands, age groups and infectious states.
    int n_steps;
    int n_age;
    int n_island;
    int n_inf_states;

    // Space to calculate cumulative weights.
    double *cumulative_particle_weights;

    // Space to store all times where resampling of particles occurs.
    int *resampling_times;

    // Space to store the data observation ID at each filtering time.
    int *obs_id_at_filter_times;

    // Space to store the resampled particle IDs for each resampling time.
    // E.g. [p*max_resamples + 0] represents resampled particle ID for particle p at times 0:(rt[0]-1),
    // and [p*max_resamples + 1] represents resampled particle ID for particle p at times (rt[0]):(rt[1] - 1).
    int *sampled_particle_ids;

    // Space to store the compartment indices corresponding to each simulation particle and time point.
    int *sim_comp_idx;

    // Space to apply swapping of sampled particle IDs and simulation compartments.
    int *temp_sampled_particle_ids;
    unsigned int *temp_sim;

    // Space to the store the effective sample size at each resampling time.
    double *eff_sample_size;

    // Space to store the marginal log likelihood at each filtering time.
    double *marginal_log_likelihood;

    // Storing the weights of each particle.
    double *particle_weights;
    double *log_particle_weights;

    // Random number generator.
    gsl_rng *rng;

    // Output file for writing effective sample size.
    std::fstream file_ess;

    // Calculate the mean log-likelihood across particles.
    double MeanLogWeights();

    // Calculate the log-likelihood of a given data entry.
    void CalculateWeights(Data *data, Parameters *pars, Simulation *sim, int entry, int p);

    // Normalise a set of log-likelihoods in linear space.
    void NormaliseWeights();

    // Resample simulated data based on normalised particle weights.
    void Resample(Simulation *sim, int sampling_t, int obs_id);

    // Function to calculate the effective sample size at each resampling time.
    void CalculateESS();
};

#endif