// posterior.h: Defines the class Posterior used to contain the values of the
// (i) posterior distribution of model parameters,
// (ii) posterior distribution of model states at the final data time point, which
//      acts as the first time point of the forecasting simulation.
#include <fstream>              // Reading and writing files.
#include "gsl/gsl_randist.h"    // Random number generation.
#include "parameters.h"         // Setting model parameters.
#include "simulation.h"         // Setting initial model states.

#ifndef POSTERIOR_H
#define POSTERIOR_H

class Posterior
{
public:
    Posterior(Parameters *pars, std::string in_dir, std::string out_dir);   // Constructor
    ~Posterior();                                                           // Deconstructor.

    // Take a single sample from the posterior distribution and
    // set the initial model states and simulation parameters.
    void SamplePosterior(Parameters *pars, Simulation *sim, int sample_id);

    // Output the ID of the input posterior samples to file.
    void WriteSampleIds();

private:
    // Number of islands, age groups and infection states in the simulation
    int n_island, n_age, n_inf_states;

    // Maximum number of unique parameter names that may appear in the posterior.
    static const int n_all_par_names = 29;

    // Names of all known parameters that may be inferred.
    std::string all_par_names[n_all_par_names];

    // Number of parameters in the posterior.
    int n_post_pars;

    // Number of samples in the posterior.
    int n_post_samples;

    // Names of parameters read from the data.
    std::string* posterior_par_names;

    // All posterior samples of each parameter and simulation state.
    double **posterior_pars;
    unsigned int **posterior_states;

    // Corresponding ID of the sample set.
    unsigned int *sampled_post_ids;

    // Delcare a random number generator.
    gsl_rng *rng;

    // Declare the output file stream for sampled parameter outputs.
    std::fstream file_sampled;

    // Functions to carry out the MCMC.
    void ReadPosteriorStates(std::string file_states_path);                     // Read in the existing MCMC data for appending.
    void CopyPosteriorStates(std::fstream &file, int n_cols, char sep);         //
    void ReadPosteriorPars(std::string file_pars_path);                         // Read in the existing MCMC data for appending.
    void CheckPosteriorParNames(std::fstream &file, int n_cols, char sep);      // Checks that the chain file information matches the requested prior names and block design.
    void CopyPosteriorPars(std::fstream &file, int n_cols, char sep);           // Function to copy across chain information from a filestream
                                                                                // containing the chain information in the first column of a delimited file.
    void SetSimPars(int post_id, Parameters *pars);                                // Set the parameters of the simulation.
    void SetSimStates(int post_id, Parameters* pars, Simulation *sim);             //
};

#endif