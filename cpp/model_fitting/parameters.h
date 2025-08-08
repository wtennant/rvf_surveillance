// parameters.h: Defines the class named Parameters which
// are used with in the model.
#include <string> // Using strings.

#ifndef PARAMETERS_H
#define PARAMETERS_H

class Parameters
{
public:
    int n_inf_states;       // Number of infectious disease states (S, E, I, R).
    int n_age;              // Number of livestock age-groups (grouped by year).
    int n_age_move;         // Maximum age group which can be moved.
    int n_island;           // Nimber of islands.
    int n_steps;            // Number of time steps to simulate (epi-weeks).
    double *ndvi_rate;      // Scalar for how NDVI changes force of infection for every island.
    double *intro_rate;     // The introduction rate of the disease into each island per week.
    double *n_pop;          // Population size of each island.
    double *p_immune_start; // Proportion of animals that are immune at time zero on each island.
    double *trans_scale;    // Scalar for transmission rate on each island.
    double *pop_structure;  // Population structure (proportion of population in
                            // each age group).
    double *mortality;      // Age-specific mortality rates (proportion per epi-week).
    double **p_move;        // Probability per week of moving between each island.
    double *overdispersion; // Heterogeneity in observation samples. Does not affect simulation output.

    // Constructor and destructor.
    Parameters(int id);
    ~Parameters();

private:
    void WriteDefaultPars(int id); // Write default parameters to file.
};

#endif