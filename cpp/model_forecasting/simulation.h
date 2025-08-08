// simulation.h: Function delcaration for simulating the RVF model.
#include <fstream>       // File stream for recording data.
#include "gsl/gsl_rng.h" // Random number generation.
#include "data.h"        // Definition of Data class.
#include "parameters.h"  // Definition of Parameters class.

#ifndef SIMULATION_H
#define SIMULATION_H

class Particle;

enum inf_state
{
    S,
    E,
    I,
    R,
    inf_state_end
};

enum vac_state
{
    U,
    V1,
    V2,
    vac_state_end
};

class Simulation
{
public:
    // Declare compartments for the livestock population.
    // Indexing: particle, time, island, age group, vaccine status, infection status.
    unsigned int *comps;

    // Random number generators for stochastic simulation.
    gsl_rng **rng;

    // Declare a file stream for recording simulation output.
    std::fstream file;
    std::fstream file_summary;

    // Function to simulate the dynamics, including intiialisation,
    // between the desired time points.
    void Simulate(Data *data, Parameters *pars, int start_time, int end_time, int p, int thread_id);

    // Function to write the output of the simulation.
    void WriteAllTraj(int rep_id);
    void WriteSummaryTraj(int rep_id);

    // Constructor and destructor to allocate and de-allocate space for model
    // simulation.
    Simulation(Parameters *pars, int in_n_particles, int id, std::string out_dir, bool explore = false);
    ~Simulation();

private:
    int n_inf_states;  // Number of unique infection states.
    int n_vac_states;  // Number of unique vaccination states.
    int n_particles;   // Number of particles of the simulation to store.
    int n_age;         // Store copy of the number of age groups.
    int n_age_move;    // Store copy of the maximum age group that can be moved.
    int n_island;      // Store copy of the number of islands.
    int n_steps;       // Store copy of the number of time-steps.
    char *file_buffer; // Storage for writing data to file.
    char *p_buffer;    // Initial address of file storage.

    // Sparse matrix for the transition between compartments. The matrix is in column-major format.
    double *sparse_trans_val;      // The values in the matrix.
    int *sparse_trans_row_idx;     // The row indices of each element in the matrix.
    double **sparse_trans_col_ptr; // The pointer corresponding to columns in the transition matrix.
    int n_sparse_trans_nnz;        // Numer of non-zero values in the sparse matrix.
    int n_trans_cols;              // Number of columns in the transition matrix.
    unsigned int *sample_out;      // Space to store the sampled transitions at each time step.

    // Arrays to store the transition references which need to be updated at each time step.
    int n_trans_time_dep;            // The number of transitions that are time-dependent.
    int *trans_time_dep_idx;         // The index in the sparse matrix for a time-dependent transition.
    int *trans_time_dep_from_island; // The origin island for the time-dependent transition.
    int *trans_time_dep_from_age;    // The origin age group for the time-dependent transition.
    int *trans_time_dep_from_state;  // The origin infection state for the time-dependent transition.
    int *trans_time_dep_from_vac;    // The origin vaccinatio state for the time-dependent transition.
    int *trans_time_dep_to_island;   // The destination island for the time-dependent transition.
    int *trans_time_dep_to_age;      // The destination age group for the time-dependent transition.
    int *trans_time_dep_to_state;    // The destination infection state for the time-dependent transition.
    int *trans_time_dep_to_vac;      // The destination vaccinatio state for the time-dependent transition.
    unsigned int *total_infectious;  // Variable used for time-step transition updates.

    // Functions to determine if a given transition between compartments is possible.
    bool IsTransAllowed(int from_island, int to_island, int from_age, int to_age, int from_vac, int to_vac, int from_state, int to_state);
    bool IsMoveAllowed(int from_island, int to_island, int from_age);
    bool IsAgeAllowed(int from_age, int to_age);
    bool IsInfAllowed(int from_state, int to_state);
    bool IsVacAllowed(int from_vac, int to_vac);

    // Function for whether or not a given transition needs to be updated at each time step.
    bool IsTransTimeDependent(int from_state, int to_state);

    // Functions to calculate the probability of a given transition between compartments.
    double CalculateProbTrans(int from_island, int to_island, int from_age, int to_age, int from_vac, int to_vac, int from_state, int to_state, Parameters *pars, double p_inf);
    double CalculateProbMove(int from_island, int to_island, int from_age, Parameters *pars);
    double CalculateProbAge(int from_age, int to_age);
    double CalculateProbInf(int from_vac, int from_state, int to_state, Parameters *pars, double p_inf);
    double CalculateProbSurvive(int from_age, Parameters *pars);
    double CalculateProbVac(int from_island, int from_vac, int to_vac, Parameters *pars);

    // Function to construct the sprase transition matrix with zero infection probability.
    void InitialiseTransMatrix(int thread_id, Parameters *pars);

    // Function to update the time-dependent probabilities in in the transition matrix.
    void UpdateTransMatrix(int thread_id, int p, int t, Data *data, Parameters *pars);

    // Function to update the compartments at the next time step.
    void UpdateCompartments(int thread_id, int p, int t, Parameters *pars);

    // Function to write data to a file buffer. This allows more efficient writing to file.
    template <typename... Args>
    void write_buffer(std::fstream &my_file, int *buffer_left, const char *format, Args... args);
};

#endif