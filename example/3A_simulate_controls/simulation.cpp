// simulation.cpp: Definition of the function that simulates RVF.
#include <chrono>            // Seed for random number generation.
#include <fstream>           // Writing data to file.
#include <iostream>          // Input-output to console.
#include <math.h>            // Mathematical operations.
#include "gsl/gsl_randist.h" // Probability distributions.
#include "omp.h"             // Parallelism.
#include "config.h"          // Location to output file.
#include "simulation.h"      // Definition of the Simulation class.

// Constructor to allocate memory for each infection state, age and time step.
Simulation::Simulation(Parameters *pars, int in_n_particles, int id, std::string out_dir, bool explore) : n_particles(in_n_particles)
{
    // Store local copies of the number of age groups, islands and time steps.
    n_inf_states = pars->n_inf_states;
    n_vac_states = pars->n_vac_states;
    n_age = pars->n_age;
    n_age_move = pars->n_age_move;
    n_island = pars->n_island;
    n_steps = pars->n_steps;

    // Allocate space for each particle, time step, island and age group.
    comps = new unsigned int[n_particles * (n_steps + 1) * n_island * n_age * n_vac_states * n_inf_states];

    // Initialise all states to zero.
    for (int idx = 0; idx < n_particles * (n_steps + 1) * n_island * n_age * n_vac_states * n_inf_states; ++idx)
    {
        comps[idx] = 0;
    }

    // Initialsie the number of non-zero values in the transition matrix.
    n_sparse_trans_nnz = 0;

    // Initialsie the number of time-dependent transitions.
    n_trans_time_dep = 0;

    // For every origin and destination compartment, calculate whether the transition is possible.
    for (int from_island = 0; from_island < n_island; ++from_island)
    {
        for (int from_age = 0; from_age < n_age; ++from_age)
        {
            for (int from_vac = U; from_vac < vac_state_end; ++from_vac)
            {
                for (int from_state = S; from_state < inf_state_end; ++from_state)
                {                
                    for (int to_island = 0; to_island < n_island; ++to_island)
                    {
                        for (int to_age = 0; to_age < n_age; ++to_age)
                        {
                            for (int to_vac = U; to_vac < vac_state_end; ++to_vac)
                            {
                                for (int to_state = S; to_state < inf_state_end; ++to_state)
                                {
                                    // If the transition is valid...
                                    if (IsTransAllowed(from_island, to_island, from_age, to_age, vac_state(from_vac), vac_state(to_vac), inf_state(from_state), inf_state(to_state)))
                                    {
                                        // Increment the number of values in the transition matrix.
                                        ++n_sparse_trans_nnz;

                                        // Also check if the given transition probability will be time-dependent.
                                        if (IsTransTimeDependent(inf_state(from_state), inf_state(to_state)))
                                        {
                                            ++n_trans_time_dep;
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    // Allocate space for the non-zero (NNZ) entries for each possible particle that can be run in parallel.
    // Also allocate space indicating the row index for each NNZ in the matrix.
    sparse_trans_val = new double[RVF_NTHREAD_PARTICLES * n_sparse_trans_nnz];
    sparse_trans_row_idx = new int[RVF_NTHREAD_PARTICLES * n_sparse_trans_nnz];

    // Define the number of cols in the transition matrix.
    n_trans_cols = n_island * n_age * vac_state_end * inf_state_end;

    // We now allocate an array of pointers, which give the memory address corresponding to each column of the matrix.
    sparse_trans_col_ptr = new double *[RVF_NTHREAD_PARTICLES * (n_trans_cols + 1)];

    // Allocate space to store the sampled transition numbers at each time step.
    sample_out = new unsigned int[RVF_NTHREAD_PARTICLES * (n_trans_cols + 1)];

    // Initialise all arrays which store compartment references for all time-dependent transitions.
    trans_time_dep_idx = new int[RVF_NTHREAD_PARTICLES * n_trans_time_dep];
    trans_time_dep_from_island = new int[RVF_NTHREAD_PARTICLES * n_trans_time_dep];
    trans_time_dep_from_age = new int[RVF_NTHREAD_PARTICLES * n_trans_time_dep];
    trans_time_dep_from_vac = new int[RVF_NTHREAD_PARTICLES * n_trans_time_dep];
    trans_time_dep_from_state = new int[RVF_NTHREAD_PARTICLES * n_trans_time_dep];
    trans_time_dep_to_island = new int[RVF_NTHREAD_PARTICLES * n_trans_time_dep];
    trans_time_dep_to_age = new int[RVF_NTHREAD_PARTICLES * n_trans_time_dep];
    trans_time_dep_to_vac = new int[RVF_NTHREAD_PARTICLES * n_trans_time_dep];
    trans_time_dep_to_state = new int[RVF_NTHREAD_PARTICLES * n_trans_time_dep];

    // Initialise a vector to monitor the the number of total infectious individuals at every time step per island.
    total_infectious = new unsigned int[RVF_NTHREAD_PARTICLES * n_island];

    // For every origin and destination compartment...
    int nnz = 0; // Initialise an index for non-zero transitions.
    int idx = 0; // Initialise an index for time-dependent transitions.
    for (int thread_id = 0; thread_id < RVF_NTHREAD_PARTICLES; ++thread_id)
    {
        for (int from_island = 0; from_island < n_island; ++from_island)
        {
            for (int from_age = 0; from_age < n_age; ++from_age)
            {
                for (int from_vac = U; from_vac < vac_state_end; ++from_vac)
                {
                    for (int from_state = S; from_state < inf_state_end; ++from_state)
                    {
                        for (int to_island = 0; to_island < n_island; ++to_island)
                        {
                            for (int to_age = 0; to_age < n_age; ++to_age)
                            {
                                for (int to_vac = U; to_vac < vac_state_end; ++to_vac)
                                {
                                    for (int to_state = S; to_state < inf_state_end; ++to_state)
                                    {
                                        // If the transition is valid...
                                        if (IsTransAllowed(from_island, to_island, from_age, to_age, vac_state(from_vac), vac_state(to_vac), inf_state(from_state), inf_state(to_state)))
                                        {
                                            // Check if the given transition probability will be time-dependent.
                                            if (IsTransTimeDependent(inf_state(from_state), inf_state(to_state)))
                                            {

                                                // Store all origin and destination information, and the index in the sparse
                                                // transition matrix corresponding to the time-dependent transition.
                                                trans_time_dep_idx[idx] = nnz;
                                                trans_time_dep_from_island[idx] = from_island;
                                                trans_time_dep_from_age[idx] = from_age;
                                                trans_time_dep_from_vac[idx] = from_vac;
                                                trans_time_dep_from_state[idx] = from_state;
                                                trans_time_dep_to_island[idx] = to_island;
                                                trans_time_dep_to_age[idx] = to_age;
                                                trans_time_dep_to_vac[idx] = to_vac;
                                                trans_time_dep_to_state[idx] = to_state;

                                                // Move onto the next time-dependent index.
                                                ++idx;
                                            }

                                            // Increment the number of values in the transition matrix.
                                            ++nnz;
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }

        // Initialise the transition matrix for the given thread.
        InitialiseTransMatrix(thread_id, pars);
    }

    // For each unique thread, set up a random number generator.
    rng = new gsl_rng *[RVF_NTHREAD_PARTICLES];
    for (int thread_id = 0; thread_id < RVF_NTHREAD_PARTICLES; ++thread_id)
    {
        rng[thread_id] = gsl_rng_alloc(gsl_rng_taus2);
        gsl_rng_set(rng[thread_id], std::chrono::system_clock::now().time_since_epoch().count() + thread_id + RVF_NTHREAD_PARTICLES * id);
    }

    // Convert the file ID to have a leading zero if necessary.
    char id_string[5];
    sprintf(id_string, "%.2d", id);

    // Attempt to open the file.
    file.open(out_dir + "simulation_" + (explore ? "explore_" : "") + id_string + ".csv", std::fstream::out);

    // Check that the file is ready for writing.
    if (!file.is_open())
    {
        std::cout << "Error: there was a problem opening the file for writing";
        std::cout << " simulation output." << std::endl;
        exit(2);
    }
    else
    {
        // Write headers to file.
        file << "SAMPLE_ID,PARTICLE,TIME,ISLAND_ID,AGE,VAC,S,E,I,R";
        file.flush();
    }

    // Attempt to open the summary file.
    file_summary.open(out_dir + "simulation_summary_" + (explore ? "explore_" : "") + id_string + ".csv", std::fstream::out);

    // Check that the file is ready for writing.
    if (!file_summary.is_open())
    {
        std::cout << "Error: there was a problem opening the file for writing";
        std::cout << " simulation output." << std::endl;
        exit(2);
    }
    else
    {
        // Write headers to file.
        file_summary << "SAMPLE_ID,PARTICLE,TIME,ISLAND_ID,SU,EU,IU,RU,SV1,EV1,IV1,RV1,SV2,EV2,IV2,RV2";
        file_summary.flush();
    }

    // Define space for a buffer used to write to file.
    file_buffer = new char[RVF_MAX_BUFFER];

    // Store the initial address of the buffer.
    p_buffer = file_buffer;
}

// Destructor to de-allocate memory for each infection state, age and time step.
Simulation::~Simulation()
{
    // Free-up memory allocated to random number generation.
    for (int p = 0; p < RVF_NTHREAD_PARTICLES; ++p)
    {
        gsl_rng_free(rng[p]);
    }
    delete[] rng;

    // Free-up the memory that was allocated for model compartments.
    delete[] comps;

    // Close the file used to record simulation output.
    file.close();
    file_summary.close();

    // Free-up file buffer memory.
    delete[] file_buffer;
}

// Function to simulate the RVF given model parameters and NDVI data.
void Simulation::Simulate(Data *data, Parameters *pars, int start_time, int end_time, int p, int thread_id)
{
    // Initialisation is done here by sampling from the posterior.

    // Run the model for the desired number of time steps.
    // Note that each iteration gives the result at time t + 1, so on the final
    // iteration, the result will be at (end_time - 1) + 1 = end_time.
    for (int t = start_time; t < end_time; ++t)
    {
        // Update the time-dependent probabilities in the transition matrix.
        UpdateTransMatrix(thread_id, p, t, data, pars);

        // Calculate the number of individuals in each compartment at the next time step.
        UpdateCompartments(thread_id, p, t, pars);
    }
}

// Function to update the compartments at the next time step.
void Simulation::UpdateCompartments(int thread_id, int p, int t, Parameters *pars)
{

    // Calculate the compartment index for (p=p, t=t, i=0, age=0, state=0).
    int comp_pt_idx = p * (n_steps + 1) * n_island * n_age * n_inf_states + t * n_island * n_age * n_vac_states * n_inf_states;
    int comp_pt_next_idx = comp_pt_idx + n_island * n_age * n_vac_states * n_inf_states;

    // Set the compartments at the next time step to zero.
    for (int comp_idx = 0; comp_idx < n_island * n_age * n_vac_states * n_inf_states; ++comp_idx)
    {
        comps[comp_pt_next_idx + comp_idx] = 0;
    }

    // Keep track of how many transitions have been completed.
    int nnz_idx = thread_id * n_sparse_trans_nnz;

    // For each column of the transition matrix...
    for (int col_idx = 0; col_idx < n_trans_cols; ++col_idx)
    {
        // Position of parallel matrix columns in memory.
        int mem_idx = thread_id * (n_trans_cols + 1) + col_idx;

        // Get the number of possible transitions for the column.
        int n_trans = sparse_trans_col_ptr[mem_idx + 1] - sparse_trans_col_ptr[mem_idx];

        // Get the corresponding number of individuals in the compartment at time t.
        unsigned int N = comps[comp_pt_idx + col_idx];

        // Initialise cumulative sums for probabilities and sampled objects.
        double sum_p = 0.0;
        unsigned int sum_n = 0;
        unsigned int comp_add = 0;

        // For each possible transition...
        // This is equivalent to multinomial sampling.
        for (int k = 0; k < n_trans; k++)
        {
            // Use the binomial to determine how many objects are in that category or not (then in later category).
            if (sparse_trans_col_ptr[mem_idx][k] > 0.0)
            {
                comp_add = gsl_ran_binomial(rng[thread_id], sparse_trans_col_ptr[mem_idx][k] / (1.0 - sum_p), N - sum_n);
                comps[comp_pt_next_idx + sparse_trans_row_idx[nnz_idx]] += comp_add;
            }
            else
            {
                comp_add = 0;
            }

            // Increment the cumulative probability and number of objects already sampled.
            sum_p += sparse_trans_col_ptr[mem_idx][k];
            sum_n += comp_add;

            // Move onto the next transition.
            ++nnz_idx;
        }
    }

    // Add new individuals to the susceptible compartment of each island to
    // keep the population size constant.
    // For each island...
    for (int i = 0; i < n_island; ++i)
    {
        // Calculate the first compartment index for the island.
        int comp_pti_idx = comp_pt_next_idx + i * n_age * n_vac_states * n_inf_states;

        // Count the number of individuals on the island.
        unsigned int n_pop = 0;
        for (int age_vac_state = 0; age_vac_state < n_age * n_vac_states * n_inf_states; ++age_vac_state)
        {
            n_pop += comps[comp_pti_idx + age_vac_state];
        }

        // Calculate how many individuals short we are on the island.
        unsigned int remainder = static_cast<unsigned int>(pars->n_pop[i]) - n_pop;

        // Add individuals to the susceptible class age group zero for the island.
        comps[comp_pti_idx] += remainder;
    }
}

// Function to calculate the initial transition matrix.
void Simulation::InitialiseTransMatrix(int thread_id, Parameters *pars)
{

    // Initialise an index for the elements in the sparse matrix.
    // Note that there are as many square matrices as there are CPU threads.
    int nnz_idx = thread_id * n_sparse_trans_nnz;

    // Initialise an index for the column of the matrix.
    int col_idx = thread_id * (n_trans_cols + 1);

    // Declare a variable for the row of the matrix.
    int row_idx;

    // For every origin compartment...
    for (int from_island = 0; from_island < n_island; ++from_island)
    {
        for (int from_age = 0; from_age < n_age; ++from_age)
        {
            for (int from_vac = U; from_vac < vac_state_end; ++from_vac)
            {
                for (int from_state = S; from_state < inf_state_end; ++from_state)
                {
                    // Store the address of the first element of the column.
                    sparse_trans_col_ptr[col_idx] = sparse_trans_val + nnz_idx;

                    // For every desinition compartment...
                    for (int to_island = 0; to_island < n_island; ++to_island)
                    {
                        for (int to_age = 0; to_age < n_age; ++to_age)
                        {
                            for (int to_vac = U; to_vac < vac_state_end; ++to_vac)
                            {
                                for (int to_state = S; to_state < inf_state_end; ++to_state)
                                {
                                
                                    // If the transition is valid, then increment the number of values in the transition matrix.
                                    if (IsTransAllowed(from_island, to_island, from_age, to_age, vac_state(from_vac), vac_state(to_vac), inf_state(from_state), inf_state(to_state)))
                                    {

                                        // Set the probability of the transition.
                                        sparse_trans_val[nnz_idx] = CalculateProbTrans(from_island, to_island, from_age, to_age, vac_state(from_vac), vac_state(to_vac), inf_state(from_state), inf_state(to_state), pars, 0.0);

                                        // Calculate and store the corresponding row index of the transition matrix.
                                        row_idx = to_island * n_age * vac_state_end * inf_state_end + to_age * vac_state_end * inf_state_end;
                                        row_idx += to_vac * inf_state_end + to_state;
                                        sparse_trans_row_idx[nnz_idx] = row_idx;

                                        // Move onto the next non-zero entry in the transition matrix.
                                        ++nnz_idx;
                                    }
                                }
                            }
                        }
                    }

                    // Move onto the next column of the matrix.
                    ++col_idx;
                }
            }
        }
    }

    // Store the final pointer of the matrix. This should be one entry beyond the end of the sparse matrix.
    sparse_trans_col_ptr[col_idx] = sparse_trans_val + nnz_idx;
}

// Function to update the time-dependent transition probabilities in the transition matrix.
void Simulation::UpdateTransMatrix(int thread_id, int p, int t, Data *data, Parameters *pars)
{
    // Calculate the compartment index for (p=p, t=t, i=0, age=0).
    int comp_pt_idx = p * (n_steps + 1) * n_island * n_age * n_vac_states * n_inf_states + t * n_island * n_age * n_vac_states * n_inf_states;

    // Calculate the total number of infectious individuals on the island.
    for (int i = 0; i < n_island; ++i)
    {
        // Set the initial sum to zero. Remember this is thread-sensitive.
        total_infectious[thread_id * n_island + i] = 0;

        // Calculate the compartment index for (p=p, t=t, i=i, age=0, vac=U, state=I).
        int comp_pti_idx = comp_pt_idx + i * n_age * n_vac_states * n_inf_states + U * n_inf_states + I;

        // Sum up inidividuals in the I compartment across all age groups and vaccination statuses.
        for (int age = 0; age < n_age; ++age)
        {
            for (int vac = U; vac < vac_state_end; ++vac)
            {
                total_infectious[thread_id * n_island + i] += comps[comp_pti_idx + age * n_vac_states * n_inf_states + vac * n_inf_states];
            }            
        }
    }

    // Loop through all possible time-dependent transitions.
    for (int t_dep_idx = thread_id * n_trans_time_dep; t_dep_idx < (thread_id + 1) * n_trans_time_dep; ++t_dep_idx)
    {
        // Extract the index of the sparse matrix containing the probability of the transition.
        int nnz_idx = trans_time_dep_idx[t_dep_idx];

        // Extract the origin island index.
        int i = trans_time_dep_from_island[t_dep_idx];

        // First calculate the influence of ndvi on the transmission rate.
        double prob_inf = exp(pars->ndvi_rate[i] * (data->ndvi->ndvi[i][t] - data->ndvi->min_ndvi[i]) + pars->trans_scale[i]);

        // Is there any within-island control of disease transmission?
        prob_inf *= (1.0 - pars->control_trans[i]);

        // Then calculate the probability of becoming infected.
        // Note that this assumes that the total population size on each island is constant over time.
        prob_inf = 1.0 - exp(-prob_inf * ((static_cast<double>(total_infectious[thread_id * n_island + i]) + pars->intro_rate[i]) / pars->n_pop[i]));

        // Update the transmission probability.
        sparse_trans_val[nnz_idx] = CalculateProbTrans(i, trans_time_dep_to_island[t_dep_idx],
                                                       trans_time_dep_from_age[t_dep_idx],
                                                       trans_time_dep_to_age[t_dep_idx],
                                                       trans_time_dep_from_vac[t_dep_idx],
                                                       trans_time_dep_to_vac[t_dep_idx],
                                                       trans_time_dep_from_state[t_dep_idx],
                                                       trans_time_dep_to_state[t_dep_idx],
                                                       pars, prob_inf);
    }
}

// Function to calculate the probability of a given transition.
double Simulation::CalculateProbTrans(int from_island, int to_island,
                                      int from_age, int to_age,
                                      int from_vac, int to_vac,
                                      int from_state, int to_state,
                                      Parameters *pars, double prob_inf)
{

    // Given that births are accounted for elsewhere, other valid transitions are a composition of ageing, movement and infection transitions.
    return CalculateProbMove(from_island, to_island, from_age, pars) *
           CalculateProbAge(from_age, to_age) * CalculateProbInf(from_vac, from_state, to_state, pars, prob_inf) *
           CalculateProbSurvive(from_age, pars) * CalculateProbVac(from_island, from_vac, to_vac, pars);
}

// Function to calculate the probability of moving from one island to another.
double Simulation::CalculateProbMove(int from_island, int to_island, int from_age, Parameters *pars)
{
    if ((from_age >= n_age_move) && (from_island == to_island))
    {
        return 1.0;
    }
    else if (from_age >= n_age_move)
    {
        return 0.0;
    }
    else
    {
        return pars->p_move[from_island][to_island];
    }
}

// Function to calculate age transitions.
double Simulation::CalculateProbAge(int from_age, int to_age)
{
    if ((from_age == to_age) && (from_age == n_age - 1))
    { // Final age group.
        return 1.0;
    }
    else if (from_age == to_age)
    { // Remaining in the same age group, but not final group.
        return 1.0 - (1.0 / 48.0);
    }
    else if (from_age + 1 == to_age)
    { // Ageing by one year.
        return 1.0 / 48.0;
    }
    else
    {
        return 0.0;
    }
}

// Function to calculate infection state transitions.
double Simulation::CalculateProbInf(int from_vac, int from_state, int to_state, Parameters* pars, double p_inf)
{
    if ((from_state == S) && (to_state == S) && (from_vac == U))
    { // Remaining susceptible (for the unvaccinated).
        return 1.0 - p_inf;
    }
    else if ((from_state == S) && (to_state == S) && (from_vac != U))
    { // Remaining susceptible (for vaccinated).
        return 1.0 - ((1.0 - pars->control_vac_eff) * p_inf);
    }
    else if ((from_state == S) && (to_state == E) && (from_vac == U))
    { // Becoming infected (for the unvaccinated).
        return p_inf;
    }
    else if ((from_state == S) && (to_state == E) && (from_vac != U))
    { // Becoming infected (for the vaccinated).
        return p_inf * (1.0 - pars->control_vac_eff);
    }
    else if ((from_state == E) && (to_state == I))
    { // Becoming infectious.
        return 1.0;
    }
    else if ((from_state == I) && (to_state == R))
    { // Recovering from infection.
        return 1.0;
    }
    else if ((from_state == R) && (to_state == R))
    { // Life-long immunity.
        return 1.0;
    }
    else
    {
        return 0.0;
    }
}

// Function to calculate whether a group survives between timesteps.
double Simulation::CalculateProbSurvive(int from_age, Parameters *pars)
{
    return (1.0 - pars->mortality[from_age]);
}


// Function to calculate vaccine state transitions.
double Simulation::CalculateProbVac(int from_island, int from_vac, int to_vac, Parameters* pars)
{
    if ((from_vac == U) && (to_vac == U))
    { // Remaining unvaccinated.
        return 1.0 - pars->control_vac_rate[from_island];
    }
    else if ((from_vac == U) && (to_vac == V1))
    { // Becoming vaccinated.
        return pars->control_vac_rate[from_island];
    }
    else if ((from_vac == V1) && (to_vac == V1))
    { // Remaining vaccinated (stage 1).
        return exp(-2.0 / pars->control_vac_dur);
    }
    else if ((from_vac == V1) && (to_vac == V2))
    { // Becoming vaccinated (stage 2).
        return 1.0 - exp(-2.0 / pars->control_vac_dur);
    }
    else if ((from_vac == V2) && (to_vac == V2))
    { // Remaining vaccinated (stage 2).
        return exp(-2.0 / pars->control_vac_dur);
    }
    else if ((from_vac == V2) && (to_vac == U))
    { // Vaccine protection ending.
        return 1.0 - exp(-2.0 / pars->control_vac_dur);
    }
    else
    {
        return 0.0;
    }
}

// Function to determine whether a transition between compartments is possible.
bool Simulation::IsTransAllowed(int from_island, int to_island,
                                int from_age, int to_age,
                                int from_vac, int to_vac,
                                int from_state, int to_state)
{

    // Given that births are accounted for elsewhere, other valid transitions are a composition of ageing,
    // movement and infection transitions.
    return IsMoveAllowed(from_island, to_island, from_age) &&
           IsAgeAllowed(from_age, to_age) && IsInfAllowed(from_state, to_state) &&
           IsVacAllowed(from_vac, to_vac);
}

// Function to determine if an island move is possible.
// This essentially defines an unweighted network.
bool Simulation::IsMoveAllowed(int from_island, int to_island, int from_age)
{
    if (from_island == to_island)
    { // Any age can stay where they are.
        return true;
    }
    else if (from_age >= n_age_move)
    { // Given origin != destination, animals must be young enough.
        return false;
    }
    else if ((from_island == 0) && (to_island == 1))
    { // Anjouan to Grande Comore.
        return true;
    }
    else if ((from_island == 0) && (to_island == 2))
    { // Anjouan to Mayotte.
        return true;
    }
    else if ((from_island == 0) && (to_island == 3))
    { // Anjouan to Mohéli.
        return true;
    }
    else if ((from_island == 1) && (to_island == 0))
    { // Grande Comore to Anjouan.
        return true;
    }
    else if ((from_island == 1) && (to_island == 3))
    { // Grande Comore to Mohéli.
        return true;
    }
    else if ((from_island == 3) && (to_island == 0))
    { // Mohéli to Anjouan.
        return true;
    }
    else if ((from_island == 3) && (to_island == 1))
    { // Mohéli to Grande Comore.
        return true;
    }
    else
    {
        return false;
    }
}

// Function to determine if age group transition is allowed.
bool Simulation::IsAgeAllowed(int from_age, int to_age)
{
    if (from_age == to_age)
    { // Remaining in the same age group.
        return true;
    }
    else if (from_age + 1 == to_age)
    { // Ageing by one year.
        return true;
    }
    else
    {
        return false;
    }
}

// Function to determine if an infection state transition is allowed.
bool Simulation::IsInfAllowed(int from_state, int to_state)
{
    if ((from_state == S) && (to_state == S))
    { // Remaining susceptible.
        return true;
    }
    else if ((from_state == S) && (to_state == E))
    { // Becoming infected.
        return true;
    }
    else if ((from_state == E) && (to_state == I))
    { // Becoming infectious.
        return true;
    }
    else if ((from_state == I) && (to_state == R))
    { // Recovering from infection.
        return true;
    }
    else if ((from_state == R) && (to_state == R))
    { // Remaining immune.
        return true;
    }
    else
    {
        return false;
    }
}

// Function to determine if an vaccine state transition is allowed.
bool Simulation::IsVacAllowed(int from_vac, int to_vac)
{
    if ((from_vac == U) && (to_vac == U))
    { // Remaining unvaccinated.
        return true;
    }
    else if ((from_vac == U) && (to_vac == V1))
    { // Becoming vaccinated.
        return true;
    }
    else if ((from_vac == V1) && (to_vac == V1))
    { // Remaining vaccinated (stage 1).
        return true;
    }
    else if ((from_vac == V1) && (to_vac == V2))
    { // Becoming vaccinated (stage 2).
        return true;
    }
    else if ((from_vac == V2) && (to_vac == V2))
    { // Remaining vaccinated (stage 2).
        return true;
    }
    else if ((from_vac == V2) && (to_vac == U))
    { // Vaccine protection ending.
        return true;
    }
    else
    {
        return false;
    }
}

// Function to determine if a transition is time-dependent.
bool Simulation::IsTransTimeDependent(int from_state, int to_state)
{
    if ((from_state == S) && (to_state == S))
    {
        return true;
    }
    else if ((from_state == S) && (to_state == E))
    {
        return true;
    }
    else
    {
        return false;
    }
}

// Function which formats values and places them in the buffer. The buffer is flushed to the file and reset
// if the buffer would be overloaded by an update.
template <typename... Args>
void Simulation::write_buffer(std::fstream &my_file, int *buffer_left, const char *format, Args... args)
{
    // Define variables to keep track of whether the data has been written to the buffer,
    // and the space needed in the buffer to write the data.
    int next_buffer_size;
    bool is_written_in_buffer = false;

    // Until the contents of the file are written fully in the buffer...
    while (!is_written_in_buffer)
    {
        // Write the number of individuals in each infection compartment
        // to the file.
        next_buffer_size = snprintf(p_buffer, *buffer_left, format, args...);

        // Check that all characters (including the terminating character) were written to the buffer.
        if (next_buffer_size + 1 <= *buffer_left)
        {
            // If there was enough room to write to the buffer, then:
            // (1) update how much of the buffer is left for writing, excluding the terminating character.
            *buffer_left -= next_buffer_size;

            // (2) move the pointer to the buffer along the number of characters just written
            //     excluding the terminating character.
            p_buffer += next_buffer_size;

            // (3) mark that the file has been written - yay!
            is_written_in_buffer = true;
        }
        else
        {
            // If there was not enough space in the buffer, then:
            // (1) write the contents of the buffer to the file.
            my_file.write(file_buffer, p_buffer - file_buffer);
            my_file.flush();

            // (2) reset the pointer to the start of the file buffer.
            p_buffer = file_buffer;

            // Reset the size of the buffer remaining.
            *buffer_left = RVF_MAX_BUFFER;
        }
    }
}

// Function to write simulation output to file given a particle filter has been run.
void Simulation::WriteAllTraj(int rep_id)
{
    // Counter for how much of the buffer has been used so far.
    int buffer_left = RVF_MAX_BUFFER;

    // Initialise the index for the compartment information.
    int comp_idx = 0;

    // For every particle...
    for (int p = 0; p < RVF_NPARTICLES; ++p)
    {
        // For every time step...
        for (int t = 0; t <= n_steps; ++t)
        {
            // For every island...
            for (int i = 0; i < n_island; ++i)
            {
                // ...for every age group...
                for (int age = 0; age < n_age; ++age)
                {
                    // ...for every vaccine compartment...
                    for (int vac = U; vac < vac_state_end; ++vac)
                    {
                        // Write the custom iteration number, particle id, time step, island id, age of the
                        // population to a buffer, and all compartment totals. Flush to a file if the buffer would be overloaded.
                        write_buffer(file, &buffer_left, "\n%d,%d,%d,%d,%d,%d", rep_id, p, t, i, age, vac);
                        write_buffer(file, &buffer_left, ",%d,%d", comps[comp_idx + S], comps[comp_idx + E]);
                        write_buffer(file, &buffer_left, ",%d,%d", comps[comp_idx + I], comps[comp_idx + R]);

                        // Increment the compartment array index.
                        comp_idx += n_inf_states;
                    }
                }
            }
        }
    }

    // Send the remaining contents to the file.
    file.write(file_buffer, p_buffer - file_buffer);
    file.flush();

    // Reset the pointer to the start of the buffer.
    p_buffer = file_buffer;
}

// Function to write a summary of the simulation output to file given a particle filter has been run.
void Simulation::WriteSummaryTraj(int rep_id)
{
    // Counter for how much of the buffer has been used so far.
    int buffer_left = RVF_MAX_BUFFER;

    // Initialise the index for the compartment information.
    int comp_idx = 0;

    // For every particle...
    for (int p = 0; p < RVF_NPARTICLES; ++p)
    {
        // For every time step...
        for (int t = 0; t <= n_steps; ++t)
        {
            // For every island...
            for (int i = 0; i < n_island; ++i)
            {
                // Write the iteration number, particle id, time step, island id to a buffer.
                write_buffer(file_summary, &buffer_left, "\n%d,%d,%d,%d", rep_id, p, t, i);

                // ...for every vaccine status...
                for (int vac = U; vac < vac_state_end; ++vac)
                {
                    // ... for every infection status...
                    for (int inf = S; inf < inf_state_end; ++inf)
                    {
                        // Initialise a counter for each infection state.
                        unsigned int sum = 0;

                        // ...for every age group...
                        for (int age = 0; age < n_age; ++age)
                        {
                            // Add up the number of S, E, I and R for each vaccine status.
                            sum += comps[comp_idx + age * n_vac_states * n_inf_states + vac * n_inf_states + inf];
                        }

                        // Write the total for that group. Flush to a file if the buffer would be overloaded.
                        write_buffer(file_summary, &buffer_left, ",%d", sum);
                    }
                }

                // Increment the compartment array index.
                comp_idx += n_age * n_vac_states * n_inf_states;
            }
        }
    }

    // Send the remaining contents to the file.
    file_summary.write(file_buffer, p_buffer - file_buffer);
    file_summary.flush();

    // Reset the pointer to the start of the buffer.
    p_buffer = file_buffer;
}