// posterior.cpp: defines the functions to read in, store and sample from the posterior.
#include <chrono>               // Time used as the random number generator seed.
#include <fstream>              // Writing to file.
#include <iostream>             // Outputting to console.
#include "gsl/gsl_randist.h"    // Distributions to evaluate likelihood.
#include "config.h"             // Configuration of file output.
#include "posterior.h"          // MCMC class definition.

// Constructor of the Posterior class.
Posterior::Posterior(Parameters *pars, std::string in_dir, std::string out_dir) : n_island(pars->n_island), n_age(pars->n_age), n_inf_states(pars->n_inf_states)
{
    // Define all possible parameter name strings.
    all_par_names[0] = "p_immune_start_anj";
    all_par_names[1] = "p_immune_start_gra";
    all_par_names[2] = "p_immune_start_may";
    all_par_names[3] = "p_immune_start_moh";
    all_par_names[4] = "trans_scale_anj";
    all_par_names[5] = "trans_scale_gra";
    all_par_names[6] = "trans_scale_may";
    all_par_names[7] = "trans_scale_moh";
    all_par_names[8] = "intro_rate_anj";
    all_par_names[9] = "intro_rate_gra";
    all_par_names[10] = "intro_rate_may";
    all_par_names[11] = "intro_rate_moh";
    all_par_names[12] = "move_anj_gra";
    all_par_names[13] = "move_anj_may";
    all_par_names[14] = "move_anj_moh";
    all_par_names[15] = "move_gra_anj";
    all_par_names[16] = "move_gra_moh";
    all_par_names[17] = "move_moh_anj";
    all_par_names[18] = "move_moh_gra";
    all_par_names[19] = "ndvi_rate";
    all_par_names[20] = "ndvi_rate_anj";
    all_par_names[21] = "ndvi_rate_gra";
    all_par_names[22] = "ndvi_rate_may";
    all_par_names[23] = "ndvi_rate_moh";
    all_par_names[24] = "overdispersion_anj";
    all_par_names[25] = "overdispersion_gra";
    all_par_names[26] = "overdispersion_may";
    all_par_names[27] = "overdispersion_moh";
    all_par_names[28] = "overdispersion";

    // Set the file path for the chain storage.
    std::string file_post_path(in_dir);
    file_post_path.append(std::string("posterior_pars.csv"));

    // Read in the posterior parameter data.
    ReadPosteriorPars(file_post_path);

    // Allocate space for the posterior state space.
    posterior_states = new unsigned int*[n_island * n_age * n_inf_states];
    for (int state_idx = 0; state_idx < n_island * n_age * n_inf_states; ++state_idx)
    {
        posterior_states[state_idx] = new unsigned int[n_post_samples];
    }

    // Set the file path for the chain storage.
    std::string file_states_path(in_dir);
    file_states_path.append(std::string("posterior_states.csv"));

    // Read in the posterior parameter data.
    ReadPosteriorStates(file_states_path);

    // Set up the random number generator.
    rng = gsl_rng_alloc(gsl_rng_mt19937);
    gsl_rng_set(rng, 0); // Fixed for forecasting to enable fair comparison between forecast scenarios.

    // Allocate space to store the index of the posterior sampled.
    sampled_post_ids = new unsigned int[RVF_NSAMPLES];

    // Set the file path for writing posterior sample IDs.
    std::string file_sampled_path(out_dir);
    file_sampled_path.append(std::string("posterior_ids.csv"));

    // Attempt to open the file.
    file_sampled.open(file_sampled_path, std::fstream::out);

    // Check that the file is ready for writing.
    if (!file_sampled.is_open())
    {
        std::cout << "Error: there was a problem opening the file for writing";
        std::cout << " posterior sample IDs." << std::endl;
        exit(2);
    }
    else
    {
        // Write headers to file if not appending.
        file_sampled << "SAMPLE_ID,POST_ID";
        file_sampled << std::flush;
    }
}

// Deconstructor of the Posterior class.
Posterior::~Posterior()
{
    // De-allocate the random number generator.
    gsl_rng_free(rng);

    // De-allocate the posterior state and parameter spaces.
    for (int state_id = 0; state_id < n_island * n_age * n_inf_states; ++state_id)
    {
        delete[] posterior_states[state_id];
    }
    delete[] posterior_states;
    for (int par_id = 0; par_id < n_post_pars; ++par_id)
    {
        delete[] posterior_pars[par_id];
    }
    delete[] posterior_pars;

    // De-allocate posterior parameter names.
    delete[] posterior_par_names;

    // De-allocate sample indexes.
    delete[] sampled_post_ids;

    // Close the files after writing has finished.
    file_sampled.close();
}

// Write the posterior IDs that were sampled.
void Posterior::WriteSampleIds()
{
    for (int sample_id = 0; sample_id < RVF_NSAMPLES; ++sample_id)
    {
        file_sampled << "\n" << sample_id << "," << sampled_post_ids[sample_id];
        file_sampled << std::flush;
    }
}

// Function for sampling from the posterior and setting simulation states and parameters.
void Posterior::SamplePosterior(Parameters *pars, Simulation *sim, int sample_id)
{
    // Randomly select an index from the posterior.
    unsigned int post_id = gsl_rng_uniform_int(rng, n_post_samples);

    // Store the index that was sampled.
    sampled_post_ids[sample_id] = post_id;

    // Set the model parameters.
    SetSimPars(post_id, pars);

    // Set the model states.
    SetSimStates(post_id, pars, sim);
}

// Read in existing posterior state data.
void Posterior::ReadPosteriorStates(std::string file_path)
{
    // Create an input file stream.
    std::fstream in_post_file;

    // Open the file to read in.
    in_post_file.open(file_path, std::fstream::in);

    // Check that the file opened.
    if (!in_post_file.is_open())
    {
        // Inform the user that reading failed and terminate.
        std::cout << "Error: there was a problem opening the posterior states file (";
        std::cout << file_path << ") for reading.";
        std::cout << std::endl;
        exit(1);
    }
    else
    {
        // Define the contents of a line.
        std::string line;

        // Throw away the first line of the data (the header).
        getline(in_post_file, line);

        // Safety check for if we are already at the end of the file.
        if (in_post_file.eof())
        {
            // If there are no other lines, then we are done and inform the user.
            std::cout << "Only the header was in the input posterior states file.";
            std::cout << "\nConsider revising posterior states data file." << std::endl;
            exit(3);
        }
        else
        {
            // Copy across all the chain values from the file to chains variables.
            CopyPosteriorStates(in_post_file, 9, ',');
        }

        // Close the file we opened.
        in_post_file.close();
    }
}

// Function to copy across posterior parameter information from a filestream.
void Posterior::CopyPosteriorStates(std::fstream &file, int n_cols, char sep)
{
    // Move the stream to the start of the file.
    file.clear();
    file.seekg(0, std::ios_base::beg);

    // Define the contents of a line.
    std::string line;

    // Throw away the first line of the data (the header).
    getline(file, line);

    // Declare variable to keep track of the posterior id, island and age group.
    int post_id = 0; int island_id = 0; int age_id = 0;

    // Begin in the first column of the data.
    int column_id = 0;

    // Copy across all the chain values from the file to chains variables.
    while (getline(file, line, sep))
    {
        // Calcualte the compartment index of where to store the data.
        int comp_idx = island_id * n_age * n_inf_states + age_id * n_inf_states;

        // Depending on which column we are in the data...
        if (column_id == 0) { post_id = std::stoi(line); }        // Sample number.
        else if (column_id == 2) { island_id = std::stoi(line); }   // Island ID.
        else if (column_id == 3) { age_id = std::stoi(line); }     // Age group
        else if (column_id == 4) { posterior_states[comp_idx + S][post_id] = std::stoul(line); }  // Susceptible
        else if (column_id == 5) { posterior_states[comp_idx + E][post_id] = std::stoul(line); }    // Exposed
        else if (column_id == 6) { posterior_states[comp_idx + I][post_id] = std::stoul(line); }    // Infected
        else if (column_id == 7) { posterior_states[comp_idx + R][post_id] = std::stoul(line); }    // Recovered

        // Move onto the next column
        column_id = (column_id + 1) % n_cols;

        // Change the line separator when moving to the final column.
        sep = (column_id == (n_cols - 1)) ? '\n' : ',';
    }
}

// Read in existing posterior parameter data.
void Posterior::ReadPosteriorPars(std::string file_path)
{
    // Create an input file stream.
    std::fstream in_post_file;

    // Open the file to read in.
    in_post_file.open(file_path, std::fstream::in);

    // Check that the file opened.
    if (!in_post_file.is_open())
    {
        // Inform the user that reading failed and terminate.
        std::cout << "Error: there was a problem opening the posterior parameter file (";
        std::cout << file_path << ") for reading.";
        std::cout << std::endl;
        exit(1);
    }
    else
    {
        // Define the contents of a line.
        std::string line;

        // Throw away the first line of the data (the header).
        getline(in_post_file, line);

        // Safety check for if we are already at the end of the file.
        if (in_post_file.eof())
        {
            // If there are no other lines, then we are done and inform the user.
            std::cout << "Only the header was in the input posterior parameter file.";
            std::cout << "\nConsider revising posterior data file." << std::endl;
            exit(3);
        }
        else
        {
            // Check that the parameter names in the data are valid.
            CheckPosteriorParNames(in_post_file, 4, ',');

            // Copy across all the chain values from the file to chains variables.
            CopyPosteriorPars(in_post_file, 4, ',');
        }

        // Close the file we opened.
        in_post_file.close();
    }
}

// Function to check if the parameters in the posterior data file are valid.
// Note: the file must contain more than the header.
void Posterior::CheckPosteriorParNames(std::fstream &file, int n_cols, char sep)
{
    // Move the stream to the start of the file.
    file.clear();
    file.seekg(0, std::ios_base::beg);

    // Define the contents of a line.
    std::string line;

    // Throw away the first line of the data (the header).
    getline(file, line);

    // Whether or not still on the first sample.
    bool is_first_sample = true;

    // Define a variable to keep track of which column we are in.
    int column_id = 0;

    // Initialise the number of posterior parameters.
    n_post_pars = 0;

    // Scan through the first sample of the data.
    while ((is_first_sample) && (getline(file, line, sep))) // This continues until the fail or badbit is set.
    {
        // Depending on which column we are in the data...
        if (column_id == 0)
        {
            // Check if we are still on iteration zero.
            is_first_sample = (std::stoi(line) == 0);
        }
        else if (column_id == 1)
        {
            // Check that there is a parameter name with the same name in the data.
            bool par_name_found = false;

            // Define a variable to keep track of the parameter names.
            int par_name_id = 0;

            // Loop through each possible parameter name until its found or we have run out of parameter names to check.
            while ((!par_name_found) && (par_name_id < n_all_par_names))
            {
                // Get the name of the current parameter.
                par_name_found = (line.compare(all_par_names[par_name_id]) == 0);

                // Move onto trying the next parameter.
                ++par_name_id;
            }

            // If the parameter name wasn't found, then terminate the programme.
            if (!par_name_found)
            {
                std::cout << "Error: parameter name in posterior file (" << line << ") does not match any of the possible posterior names.";
                std::cout << "\nConsider revising posterior data file, or list of possible parameter names." << std::endl;
                exit(3);
            }
            else
            {
                // If the parameter name is valid, increment the number of parameters in the file.
                ++n_post_pars;
            }
        }

        // Move onto the next column
        column_id = (column_id + 1) % n_cols;

        // Change the line separator when moving to the final column.
        sep = (column_id == (n_cols - 1)) ? '\n' : ',';
    }
}

// Function to copy across posterior parameter information from a filestream.
void Posterior::CopyPosteriorPars(std::fstream &file, int n_cols, char sep)
{
    // Move the stream to the start of the file.
    file.clear();
    file.seekg(0, std::ios_base::beg);

    // Define the contents of a line.
    std::string line;

    // Throw away the first line of the data (the header).
    getline(file, line);

    // Count the number of lines in the file.
    int n_lines = 0;
    while (getline(file, line))
    {
        ++n_lines;
    }

    // From the number of lines, calculate the number of samples in the file.
    n_post_samples = n_lines / n_post_pars;

    // Setup memory for the posterior parameter samples.
    posterior_pars = new double*[n_post_pars];
    for (int par_id = 0; par_id < n_post_pars; ++par_id)
    {
        posterior_pars[par_id] = new double[n_post_samples];
    }

    // Also set up space for recording the name of posterior parameters.
    posterior_par_names = new std::string[n_post_pars];

    // Move the stream to the start of the file.
    file.clear();
    file.seekg(0, std::ios_base::beg);

    // Throw away the first line of the data (the header).
    getline(file, line);

    // Declare variable to keep track of the sample number.
    int post_id = 0;

    // Begin in the first column of the data.
    int column_id = 0;

    // Keep track of the parameter being copied.
    int par_id = 0;

    // Copy across all the chain values from the file to chains variables.
    while (getline(file, line, sep))
    {
        // Depending on which column we are in the data...
        if (column_id == 0)
        {
            // Get the sample number.
            post_id = std::stoi(line);
        }
        else if (column_id == 1)
        {
            // If it's the first iteration, then record the parameter name.
            if (post_id == 0)
            {
                posterior_par_names[par_id] = line;
                ++par_id;
            }
            else
            {
                // Retrieve the ID of the parameter.
                par_id = 0;
                bool par_name_found = false;

                // Loop through each prior until its found or we have run out of parameters to check.
                while ((!par_name_found) && (par_id < n_post_pars))
                {
                    // Get the name of the current parameter.
                    par_name_found = (line.compare(posterior_par_names[par_id]) == 0);

                    // Move onto trying the next parameter.
                    ++par_id;
                }
            }
        }
        else if (column_id == 2)
        {
            // Record the value of the parameter in the posterior.
            posterior_pars[par_id - 1][post_id] = std::stod(line);
        }

        // Move onto the next column
        column_id = (column_id + 1) % n_cols;

        // Change the line separator when moving to the final column.
        sep = (column_id == (n_cols - 1)) ? '\n' : ',';
    }
}

// Function to set the simulation parameters.
// Note: when new parameters (to infer) are added or removed, this must be
// changed. Default parameters are set in parameters.cpp.
void Posterior::SetSimPars(int post_id, Parameters *pars)
{
    // Set the parameters in the simulation to be the proposed set of parameters in theta.
    for (int par_id = 0; par_id < n_post_pars; ++par_id)
    {
        // Currently the comparison of the parameter name and prior name is hard coded for each parameter name.
        // This could be removed if parameter names were coded into the definition of parameters.h.
        if (posterior_par_names[par_id].compare("p_immune_start_anj") == 0)
        {
            pars->p_immune_start[0] = posterior_pars[par_id][post_id];
        }
        else if (posterior_par_names[par_id].compare("p_immune_start_gra") == 0)
        {
            pars->p_immune_start[1] = posterior_pars[par_id][post_id];
        }
        else if (posterior_par_names[par_id].compare("p_immune_start_may") == 0)
        {
            pars->p_immune_start[2] = posterior_pars[par_id][post_id];
        }
        else if (posterior_par_names[par_id].compare("p_immune_start_moh") == 0)
        {
            pars->p_immune_start[3] = posterior_pars[par_id][post_id];
        }
        else if (posterior_par_names[par_id].compare("trans_scale_anj") == 0)
        {
            pars->trans_scale[0] = posterior_pars[par_id][post_id];
        }
        else if (posterior_par_names[par_id].compare("trans_scale_gra") == 0)
        {
            pars->trans_scale[1] = posterior_pars[par_id][post_id];
        }
        else if (posterior_par_names[par_id].compare("trans_scale_may") == 0)
        {
            pars->trans_scale[2] = posterior_pars[par_id][post_id];
        }
        else if (posterior_par_names[par_id].compare("trans_scale_moh") == 0)
        {
            pars->trans_scale[3] = posterior_pars[par_id][post_id];
        }
        else if (posterior_par_names[par_id].compare("intro_rate_anj") == 0)
        {
            pars->intro_rate[0] = posterior_pars[par_id][post_id];
        }
        else if (posterior_par_names[par_id].compare("intro_rate_gra") == 0)
        {
            pars->intro_rate[1] = posterior_pars[par_id][post_id];
        }
        else if (posterior_par_names[par_id].compare("intro_rate_may") == 0)
        {
            pars->intro_rate[2] = posterior_pars[par_id][post_id];
        }
        else if (posterior_par_names[par_id].compare("intro_rate_moh") == 0)
        {
            pars->intro_rate[3] = posterior_pars[par_id][post_id];
        }
        else if (posterior_par_names[par_id].compare("move_anj_gra") == 0)
        {
            pars->p_move[0][1] = posterior_pars[par_id][post_id];
        }
        else if (posterior_par_names[par_id].compare("move_anj_may") == 0)
        {
            pars->p_move[0][2] = posterior_pars[par_id][post_id];
        }
        else if (posterior_par_names[par_id].compare("move_anj_moh") == 0)
        {
            pars->p_move[0][3] = posterior_pars[par_id][post_id];
        }
        else if (posterior_par_names[par_id].compare("move_gra_anj") == 0)
        {
            pars->p_move[1][0] = posterior_pars[par_id][post_id];
        }
        else if (posterior_par_names[par_id].compare("move_gra_moh") == 0)
        {
            pars->p_move[1][3] = posterior_pars[par_id][post_id];
        }
        else if (posterior_par_names[par_id].compare("move_moh_anj") == 0)
        {
            pars->p_move[3][0] = posterior_pars[par_id][post_id];
        }
        else if (posterior_par_names[par_id].compare("move_moh_gra") == 0)
        {
            pars->p_move[3][1] = posterior_pars[par_id][post_id];
        }
        else if (posterior_par_names[par_id].compare("ndvi_rate") == 0)
        {
            for (int j = 0; j < pars->n_island; ++j)
            {
                pars->ndvi_rate[j] = posterior_pars[par_id][post_id];
            }
        }
        else if (posterior_par_names[par_id].compare("ndvi_rate_anj") == 0)
        {
            pars->ndvi_rate[0] = posterior_pars[par_id][post_id];
        }
        else if (posterior_par_names[par_id].compare("ndvi_rate_gra") == 0)
        {
            pars->ndvi_rate[1] = posterior_pars[par_id][post_id];
        }
        else if (posterior_par_names[par_id].compare("ndvi_rate_may") == 0)
        {
            pars->ndvi_rate[2] = posterior_pars[par_id][post_id];
        }
        else if (posterior_par_names[par_id].compare("ndvi_rate_moh") == 0)
        {
            pars->ndvi_rate[3] = posterior_pars[par_id][post_id];
        }
        else if (posterior_par_names[par_id].compare("overdispersion_anj") == 0)
        {
            pars->overdispersion[0] = posterior_pars[par_id][post_id];
        }
        else if (posterior_par_names[par_id].compare("overdispersion_gra") == 0)
        {
            pars->overdispersion[1] = posterior_pars[par_id][post_id];
        }
        else if (posterior_par_names[par_id].compare("overdispersion_may") == 0)
        {
            pars->overdispersion[2] = posterior_pars[par_id][post_id];
        }
        else if (posterior_par_names[par_id].compare("overdispersion_moh") == 0)
        {
            pars->overdispersion[3] = posterior_pars[par_id][post_id];
        }
        else if (posterior_par_names[par_id].compare("overdispersion") == 0)
        {
            for (int j = 0; j < pars->n_island; ++j)
            {
                pars->overdispersion[j] = posterior_pars[par_id][post_id];
            }
        }
        else
        {
            std::cout << "Cannot assign inference parameter '" << posterior_par_names[par_id] << "' to a simulation parameter." << std::endl;
        }
    }

    // Make sure the movement parameters are appropriately normalised.
    for (int i = 0; i < pars->n_island; ++i)
    {
        double p_sum = 0.0;
        for (int j = 0; j < pars->n_island; ++j)
        {
            if (i != j)
            {
                p_sum += pars->p_move[i][j];
            }
        }
        pars->p_move[i][i] = 1.0 - p_sum;
    }
}

// Function to set the initial states of the model.
void Posterior::SetSimStates(int post_id, Parameters *pars, Simulation *sim)
{
    // For every particle that is simulated...
    for (int p = 0; p < RVF_NPARTICLES; ++p)
    {
        // Calculate the initial index (time zero, island zero, age zero) for the particle.
        int particle_idx = p * (pars->n_steps + 1) * n_island * n_age * n_inf_states;

        // Initialise an offset for each island, age group and infection state,
        // in the posterior and simulation model.
        int sim_offset = 0;
        int post_offset = 0;

        // Loop through all islands, age groups and infection states, and set the initial states of the model.
        for (int i = 0; i < n_island; ++i)
        {
            for (int a = 0; a < n_age; ++a)
            {
                for (int s = S; s < inf_state_end; ++s)
                {
                    sim->comps[particle_idx + sim_offset] = posterior_states[post_offset][post_id];
                    ++post_offset;
                    ++sim_offset;
                }

                // No individuals are vaccinated, so we need to jump
                // the simulation offset forward.
                sim_offset += n_inf_states * (pars->n_vac_states - 1);
            }
        }
    }
}