// mcmc.cpp: Defines the function to run the Metropolis-Hastings MCMC algorithm.
#include <fstream>              // Writing to file.
#include <iostream>             // Output information to console.
#include <chrono>               // Time used as the random number generator seed.
#include "math.h"               // Mathematical functions including log and exp.
#include "gsl/gsl_linalg.h"     // Cholesky decomposition for the proposal distribution.
#include "gsl/gsl_randist.h"    // Distributions to evaluate likelihood.
#include "gsl/gsl_statistics.h" // Covariance calculation.
#include "config.h"             // Configuration of file output.
#include "mcmc.h"               // MCMC class definition.

// Constructor of the Mcmc class when used for full-fitting.
Mcmc::Mcmc(Distribution **in_priors,
           int *in_block_design,
           int in_n_pars,
           int in_max_iter,
           int in_id,
           bool explore,
           double in_prob_prior) : id(in_id), n_pars(in_n_pars), max_iter(in_max_iter), priors(in_priors), prob_prior(in_prob_prior)
{
    // Setup space for the internal block design matrix.
    block_design = new int[n_pars];

    // Setup space to store the index each parameter is on each block.
    block_idx = new int[n_pars];

    // Declare space for the block size vector.
    // There can be at most n_pars blocks.
    block_size = new int[n_pars];

    // Initialise the block design and block size matrices.
    for (int i = 0; i < n_pars; ++i)
    {
        // Copy over the block design matrix.
        block_design[i] = in_block_design[i];

        // Initialise block size to zero.
        block_size[i] = 0;
    }

    // Count how many blocks there are, and increment resepective block sizes.
    n_blocks = 0;
    for (int i = 0; i < n_pars; ++i)
    {
        // Check that the maximum block index does not exceed the number of parameters.
        if (block_design[i] < n_pars)
        {
            // Increment the size of the block corresponding to the i-th parameter.
            block_idx[i] = block_size[block_design[i]];
            ++block_size[block_design[i]];
        }
        else
        {
            // If there is an invalid block index, then inform the user and exit.
            std::cout << "The maximum block index exceeds the number of parameters. Please revise the block design matrix." << std::endl;
            exit(4);
        }

        // Increase the total number of blocks if the block size of the i-th parameter is now equal to one.
        if (block_size[block_design[i]] == 1)
        {
            ++n_blocks;
        }
    }

    // Create space for each parameter chain.
    chains = new double *[n_pars];
    proposal_chains = new double *[n_pars];

    // Declare each parameter chain to have max_iter*n_blocks + 1 entries.
    for (int i = 0; i < n_pars; ++i)
    {
        chains[i] = new double[max_iter * n_blocks + 1];
        proposal_chains[i] = new double[max_iter * n_blocks + 1];

        // Initialise the chain with a sample from the prior distribution.
        chains[i][0] = priors[i]->Sample();
        proposal_chains[i][0] = chains[i][0];
    }

    // Create space to store the log-likelihood at each iteration in the chain.
    proposal_log_likelihood = new double[max_iter * n_blocks + 1];
    log_likelihood = new double[max_iter * n_blocks + 1];

    // Create space for whether a given parameter set is accepted or not.
    accepted_chain = new bool[max_iter * n_blocks + 1];

    // Set the first set of parameters as accepted and initialise the number of acceptances.
    accepted_chain[0] = true;

    // For each block, initialise an adaptation matrix and proposal vector.
    zero_vec = new gsl_vector *[n_blocks];
    proposal = new gsl_vector *[n_blocks];
    covariance = new gsl_matrix *[n_blocks];
    proposal_covariance = new gsl_matrix *[n_blocks];
    rw_covariance = new gsl_matrix *[n_blocks];
    rolling_accepted = new int[n_blocks];
    mean = new double[n_pars];
    for (int b = 0; b < n_blocks; ++b)
    {
        // Initialise the number of acceptances on each block as 0.
        rolling_accepted[b] = 0;

        // Allocate the proposal vectors (to the length of each block).
        // Thsi does not need to be initialised.
        proposal[b] = gsl_vector_alloc(block_size[b]);
        zero_vec[b] = gsl_vector_alloc(block_size[b]);
        gsl_vector_set_zero(zero_vec[b]);

        // Initialise the adaptation matrix to the identity matrix.
        covariance[b] = gsl_matrix_alloc(block_size[b], block_size[b]);
        proposal_covariance[b] = gsl_matrix_alloc(block_size[b], block_size[b]);
        rw_covariance[b] = gsl_matrix_alloc(block_size[b], block_size[b]);
        gsl_matrix_set_identity(rw_covariance[b]);
        gsl_matrix_scale(rw_covariance[b], 0.1 * 0.1 / static_cast<double>(block_size[b]));
        gsl_linalg_cholesky_decomp1(rw_covariance[b]);
    }

    // Set up the random number generator.
    rng = gsl_rng_alloc(gsl_rng_mt19937);
    gsl_rng_set(rng, std::chrono::system_clock::now().time_since_epoch().count() + id);

    // Write the priors to file.
    if (id == 0)
    {
        WritePriors();
    }

    // Convert the file ID to have a leading zero if necessary.
    char id_string[5];
    sprintf(id_string, "%.2d", id);

    // Set the initial iteration of the MCMC.
    init_iter = 0;

    // Set the file path for the proposal chain storage.
    std::string file_proposal_path(std::string(RVF_ODIR) + RVF_DIRSUFFIX);
    file_proposal_path.append(std::string("pmcmc_") + (explore ? "explore_" : "") + "proposal_" + id_string + ".csv");

    // Attempt to open the file.
    if (RVF_APPEND == 0)
    {
        file_proposal.open(file_proposal_path, std::fstream::out);
    }
    else
    {
        file_proposal.open(file_proposal_path, std::fstream::out | std::fstream::app);
    }

    // Check that the file is ready for writing.
    if (!file_proposal.is_open())
    {
        std::cout << "Error: there was a problem opening the file for writing";
        std::cout << " proposal MCMC chains." << std::endl;
        exit(2);
    }
    else
    {
        // Write headers to file if not appending.
        if (RVF_APPEND == 0)
        {
            file_proposal << "MCMC_STEP,BLOCK_STEP,PAR_NAME,PAR_BLOCK_ID,PAR_VALUE,LOG_LIKELIHOOD,IS_ACCEPTED";
            file_proposal << std::flush;
        }
    }

    // Set the file path for the chain storage.
    std::string file_chains_path(std::string(RVF_ODIR) + RVF_DIRSUFFIX);
    file_chains_path.append(std::string("pmcmc_") + (explore ? "explore_" : "") + id_string + ".csv");

    // Attempt to open the file.
    if (RVF_APPEND == 0)
    {
        file_chains.open(file_chains_path, std::fstream::out);
    }
    else
    {
        // Read in the existing MCMC data, and append to files.
        ReadDataMCMC(file_chains_path);

        // Then append to the existing file.
        file_chains.open(file_chains_path, std::fstream::out | std::fstream::app);
    }

    // Check that the file is ready for writing.
    if (!file_chains.is_open())
    {
        std::cout << "Error: there was a problem opening the file for writing";
        std::cout << " MCMC chains." << std::endl;
        exit(2);
    }
    else
    {
        // Write headers to file if not appending.
        if (RVF_APPEND == 0)
        {
            file_chains << "MCMC_STEP,BLOCK_STEP,PAR_NAME,PAR_BLOCK_ID,PAR_VALUE,LOG_LIKELIHOOD";
            file_chains << std::flush;
        }
    }
}

// Deconstructor of the Mcmc class.
Mcmc::~Mcmc()
{
    // Close the files after writing has finished.
    file_chains.close();
    file_proposal.close();

    // De-allocate each adaptation matrix and proposal vector.
    for (int b = 0; b < n_blocks; ++b)
    {
        gsl_vector_free(zero_vec[b]);
        gsl_vector_free(proposal[b]);
        gsl_matrix_free(covariance[b]);
        gsl_matrix_free(rw_covariance[b]);
        gsl_matrix_free(proposal_covariance[b]);
    }
    delete[] zero_vec;
    delete[] proposal;
    delete[] covariance;
    delete[] rw_covariance;
    delete[] proposal_covariance;

    // Deallocate space for calculating the mean
    // of parameter chains and rolling acceptance rate.
    delete[] accepted_chain;
    delete[] rolling_accepted;
    delete[] mean;

    // De-allocate the random number generator.
    gsl_rng_free(rng);

    // Free up the parameter space.
    for (int i = 0; i < n_pars; ++i)
    {
        delete[] proposal_chains[i];
        delete[] chains[i];
    }
    delete[] proposal_chains;
    delete[] chains;

    // Free up the log-likelihood space.
    delete[] proposal_log_likelihood;
    delete[] log_likelihood;

    // Deallocate and block-design arrays.
    delete[] block_design;
    delete[] block_idx;
    delete[] block_size;
}

// Set the initial values in the chain.
void Mcmc::SetInitialChain(double *sample)
{
    for (int i = 0; i < n_pars; ++i)
    {
        chains[i][init_iter * n_blocks] = sample[i];
        proposal_chains[i][init_iter * n_blocks] = sample[i];
    }
}

// Record and return (by reference) the final iteration value in the chain.
void Mcmc::GetFinalChain(double *sample)
{
    for (int i = 0; i < n_pars; ++i)
    {
        sample[i] = chains[i][max_iter * n_blocks];
    }
}

// Function to check if the parameters in the data file match the name
// and block index of the priors in the MCMC class.
// Note: the file must contain more than the header.
void Mcmc::CheckDataPriorNameBlock(std::fstream &file, int n_cols, char sep)
{
    // Move the stream to the start of the file.
    file.seekg(0, std::ios_base::beg);

    // Define the contents of a line.
    std::string line;

    // Throw away the first line of the data (the header).
    getline(file, line);

    // Whether or not the MCMC_STEP (first column) number has switched from zero.
    bool is_mcmc_same = true;

    // Define a variable to keep track of which column we are in.
    int column_id = 0;

    // Define a variable to record the ID that the most recent parameter lies on.
    int block_id = 0;

    // Define a variable to keep track of the prior that the parameter is associated with.
    int prior_id = 0;

    // Scan through the first few lines of the data to make sure that:
    // a. the parameter names in existing data match prior names, and
    // b. the block design of the data matches the current design.
    while ((is_mcmc_same) && (getline(file, line, sep))) // This continues until the fail or badbit is set.
    {
        // Depending on which column we are in the data...
        if (column_id == 0)
        {
            // Check if we are still on iteration zero.
            is_mcmc_same = (std::stoi(line) == 0);
        }
        else if (column_id == 2)
        {
            // Check that there is a variable in the prior with the same name.
            // Initialise variables for if the corresponding prior has been found and the prior ID counter.
            bool prior_found = false;

            // Loop through each prior until its found or we have run out of priors to check.
            while ((!prior_found) && (prior_id < n_pars))
            {
                // Get the name of the current prior.
                prior_found = (line.compare(priors[prior_id]->par_name) == 0);

                // Move onto trying the next prior.
                ++prior_id;
            }

            // If a prior wasn't found, then terminate the programme.
            if (!prior_found)
            {
                std::cout << "Error: parameter in previous chain information (" << line << ") does not match any names given in the prior.";
                std::cout << "\nConsider revising prior names or start model fitting from scratch." << std::endl;
                exit(3);
            }
        }
        else if (column_id == 3)
        {
            // Set the block that the parameter was on.
            block_id = std::stoi(line);

            // Check that the requested block design matches the block ID in the input data.
            if (block_id != block_design[prior_id - 1])
            {
                std::cout << "Error: requested block design does not match existing chain information.";
                std::cout << "\nConsider revising block design to match previous data, or start model fitting from scratch." << std::endl;
                exit(3);
            }
        }

        // Move onto the next column
        column_id = (column_id + 1) % n_cols;

        // Change the line separator when moving to the final column.
        sep = (column_id == (n_cols - 1)) ? '\n' : ',';
    }
}

// Function to set the initial step number of the MCMC based on
// previous data given in a filestream.
void Mcmc::SetDataInitialStep(std::fstream &file)
{
    // Skip to the final character in the data.
    file.seekg(-1, std::ios_base::end);

    // Scan backwards until a new-line character is reached.
    char current_char;
    bool keep_scanning = true;
    while (keep_scanning)
    {
        // Retrieve the current byte of data.
        // Note this steps us forward by one.
        file.get(current_char);

        // If the character matches the new-line character, then we are done.
        if (current_char == '\n')
        {
            keep_scanning = false;
        }
        else
        {
            // Otherwise, take two steps back.
            file.seekg(-2, std::ios_base::cur);
        }
    }

    // String to store the filestream information.
    std::string line;

    // Retrieve where to continue MCMC steps from (if any).
    getline(file, line, ',');
    init_iter = std::stoi(line) + 1;
}

// Function to copy across the final log-likelihood given in a filestream
// containing the chain information.
void Mcmc::SetDataInitialLogLikelihood(std::fstream &file)
{
    // Skip to the final character in the data.
    file.seekg(-1, std::ios_base::end);

    // Space to store the characters in the data file.
    std::string line;

    // Scan back until we reach the last ','.
    char current_char;
    bool keep_scanning = true;
    while (keep_scanning)
    {
        // Retrieve the current byte of data.
        // Note this steps us forward by one.
        file.get(current_char);

        // If the character matches the new-line character, then we are done.
        if (current_char == ',')
        {
            keep_scanning = false;
        }
        else
        {
            // Otherwise, take two steps back.
            file.seekg(-2, std::ios_base::cur);
        }
    }

    // Read in the last entry in the data.
    // This should be the last log-likelihood value.
    getline(file, line, '\n');

    // Copy across the final log_likelihood data (it's all we need!).
    log_likelihood[init_iter * n_blocks] = std::stod(line);
}

// Function to copy across chain information from a filestream
// containing the chain information.
void Mcmc::CopyDataChains(std::fstream &file, int n_cols, char sep)
{
    // Move the stream to the start of the file.
    file.seekg(0, std::ios_base::beg);

    // Define the contents of a line.
    std::string line;

    // Throw away the first line of the data (the header).
    getline(file, line);

    // Declare variable to keep track of the iteration and block number.
    int block_id = 0;
    int iter = 0;

    // Begin in the first column of the data.
    int column_id = 0;

    // Keep track of the associated parameter ID for the corresponding data.
    int prior_id = 0;

    // Copy across all the chain values from the file to chains variables.
    while (getline(file, line, sep))
    {
        // Depending on which column we are in the data...
        if (column_id == 0)
        {
            // Record the iteration number of the data.
            iter = std::stoi(line);
        }
        else if (column_id == 1)
        {
            // Record the block step of the MCMC.
            block_id = std::stoi(line);
        }
        else if (column_id == 2)
        {
            // Retrieve the ID of the parameter in the prior.
            // Initialise variables for if the corresponding prior has been found and the prior ID counter.
            prior_id = 0;
            bool prior_found = false;

            // Loop through each prior until its found or we have run out of priors to check.
            while ((!prior_found) && (prior_id < n_pars))
            {
                // Get the name of the current prior.
                prior_found = (line.compare(priors[prior_id]->par_name) == 0);

                // Move onto trying the next prior.
                ++prior_id;
            }
        }
        else if (column_id == 4)
        {
            // Record the value into the chain variable.
            chains[prior_id - 1][iter * n_blocks + block_id + 1] = std::stod(line);
        }

        // Move onto the next column
        column_id = (column_id + 1) % n_cols;

        // Change the line separator when moving to the final column.
        sep = (column_id == (n_cols - 1)) ? '\n' : ',';
    }
}

// Function to copy across acceptance information from a filestream
// containing the proposal chain information. Note that the filestream
// is not open in this version.
void Mcmc::CopyDataAccepted(std::string proposal_file_path, int n_cols, char sep)
{
    // Attempt to open the proposal file.
    std::fstream file(proposal_file_path, std::fstream::in);

    // Check if the file is open or not.
    if (!file.is_open())
    {
        std::cout << "Error: there was a problem opening the proposal chain file (";
        std::cout << proposal_file_path << ") for reading. Terminating programme..." << std::endl;
        exit(1);
    }
    else
    {
        // Move the stream to the start of the file.
        file.seekg(0, std::ios_base::beg);

        // Define the contents of a line.
        std::string line;

        // Throw away the first line of the data (the header).
        getline(file, line);

        // Declare variable to keep track of the iteration and block number.
        int block_id = 0;
        int iter = 0;

        // Begin in the first column of the data.
        int column_id = 0;

        // Copy across all the accepted values from the file to chains variables.
        while (getline(file, line, sep))
        {
            // Depending on which column we are in the data...
            if (column_id == 0)
            {
                // Record the iteration number of the data.
                iter = std::stoi(line);
            }
            else if (column_id == 1)
            {
                // Record the block step of the MCMC.
                block_id = std::stoi(line);
            }
            else if (column_id == 6)
            {
                // Record the value into the chain variable.
                accepted_chain[iter * n_blocks + block_id + 1] = (std::stoi(line) == 1);
            }

            // Move onto the next column
            column_id = (column_id + 1) % n_cols;

            // Change the line separator when moving to the final column.
            sep = (column_id == (n_cols - 1)) ? '\n' : ',';
        }

        // Close the file.
        file.close();
    }
}

// Calculate, from scratch, the rolling acceptance rates given n MCMC steps completed.
void Mcmc::CalculateRollingAccepted(int n_mcmc_steps)
{
    // We will use an update formula for a rolling mean and calculate the covariance from scratch each time using the means.
    // First determine if we use a rolling update formula, or a simple update formula for the mean.
    bool is_rolling_update = n_mcmc_steps > RVF_NROLLING;

    // Calculate the first ID to start at when calculating the mean and covariance.
    int first_iter = is_rolling_update ? (n_mcmc_steps - RVF_NROLLING) : 0;

    // Update the mean of each parameter.
    for (int block_id = 0; block_id < n_blocks; ++block_id)
    {
        // Initialise the number of acceptances to zero.
        rolling_accepted[block_id] = 0;

        // Count up how many acceptances there were in the most recent set of proposals on the block.
        for (int iter = first_iter; iter < n_mcmc_steps; ++iter)
        {
            rolling_accepted[block_id] += static_cast<int>(accepted_chain[iter * n_blocks + block_id + 1]);
        }
    }

    // Print information for debugging if necessary.
    if (RVF_DEBUG_COV == 1)
    {
        // Declare an output string.
        char out_str[20];

        // Now output the mean of the chain so far.
        std::cout << "\nRolling acceptance count (n_mcmc_steps=" << n_mcmc_steps << "):\n";
        for (int block_id = 0; block_id < n_blocks; ++block_id)
        {
            sprintf(out_str, "%10d", rolling_accepted[block_id]);
            std::cout << out_str << ((block_id + 1 == n_blocks) ? "" : ", ");
        }
        std::cout << "\n";
    }
}

// Calculate, from scratch, the rolling mean and covariance given n MCMC steps completed.
void Mcmc::CalculateRollingMeanCov(int n_mcmc_steps)
{
    // We will use an update formula for a rolling mean and calculate the covariance from scratch each time using the means.
    // First determine if we use a rolling update formula, or a simple update formula for the mean.
    bool is_rolling_update = n_mcmc_steps > RVF_NROLLING;

    // First calculate how many samples are needed in the rolling mean and covariance.
    int n_samples = is_rolling_update ? RVF_NROLLING : n_mcmc_steps;

    // Calculate the first ID to start at when calculating the mean and covariance.
    int first_chain_id = (n_mcmc_steps - RVF_NROLLING + 1) <= 1 ? n_blocks : (n_mcmc_steps - RVF_NROLLING + 1) * n_blocks;

    // Update the mean of each parameter.
    for (int i = 0; i < n_pars; ++i)
    {
        mean[i] = gsl_stats_mean(chains[i] + first_chain_id, n_blocks, n_samples);
    }

    // We can only update the covariance matrix if we have 3 or more samples.
    if (n_samples >= 3)
    {
        // For each parameter in the model...
        for (int i = 0; i < n_pars; ++i)
        {
            // Determine which block the parameter is on.
            int block_id = block_design[i];

            // Extract the ID of parameter i on the block.
            int b_i = block_idx[i];

            // The covariance matrix is symmetric, so we only need to check from i up to n_pars - 1.
            for (int j = i; j < n_pars; ++j)
            {
                // If parameter j is on the same block as parameter i, then it is worth updating the covariance matrix!
                if (block_design[j] == block_id)
                {
                    // Extract the ID of parameter j on the block.
                    int b_j = block_idx[j];

                    // Declare a variable for creating the covariance betwene parameter i and parameter j.
                    double cov = gsl_stats_covariance_m(chains[i] + first_chain_id, n_blocks, chains[j] + first_chain_id, n_blocks, n_samples, mean[i], mean[j]);

                    // Store the saved value of the sample covariance into the appropriate blocked covariance matrix.
                    gsl_matrix_set(covariance[block_id], b_i, b_j, cov);
                    gsl_matrix_set(covariance[block_id], b_j, b_i, cov);
                }
            }
        }
    }

    // Print information for debugging if necessary.
    if (RVF_DEBUG_COV == 1)
    {
        // Declare an output string.
        char out_str[20];

        // First output the chain values at the current position.
        std::cout << "\nChain (n_mcmc_steps=" << n_mcmc_steps << "):\n";
        for (int i = 0; i < n_pars; ++i)
        {
            sprintf(out_str, "%+.10E", chains[i][n_mcmc_steps * n_blocks]);
            std::cout << out_str << ((i + 1 == n_pars) ? "" : ", ");
        }

        // Now output the mean of the chain so far.
        std::cout << "\nMean (n_mcmc_steps=" << n_mcmc_steps << "):\n";
        for (int i = 0; i < n_pars; ++i)
        {
            sprintf(out_str, "%+.10E", mean[i]);
            std::cout << out_str << ((i + 1 == n_pars) ? "" : ", ");
        }

        // Finally display the empirical covariance matrix of the chain so far.
        std::cout << "\n";
        for (int block_id = 0; block_id < n_blocks; ++block_id)
        {
            std::cout << "\nCovariance (n_mcmc_steps=" << n_mcmc_steps << ", block=" << block_id << "):\n";
            for (int i = 0; i < block_size[block_id]; ++i)
            {
                for (int j = 0; j < block_size[block_id]; ++j)
                {
                    sprintf(out_str, "%+.10E", gsl_matrix_get(covariance[block_id], i, j));
                    std::cout << out_str << ((j + 1 == n_pars) ? "" : ", ");
                }
                std::cout << "\n";
            }
        }
        std::cout << "\n";
    }
}

// Read in existing MCMC data if requested.
void Mcmc::ReadDataMCMC(std::string file_chains_path)
{
    // Create an input file stream.
    std::fstream in_chain_file;

    // Open the file to read in.
    in_chain_file.open(file_chains_path, std::fstream::in);

    // Check that the file opened.
    if (!in_chain_file.is_open())
    {
        // Inform the user that reading failed and terminate.
        std::cout << "Error: there was a problem opening the MCMC chain file (";
        std::cout << file_chains_path << ") for reading.";
        std::cout << std::endl;
        exit(1);
    }
    else
    {
        // Define the contents of a line.
        std::string line;

        // Throw away the first line of the data (the header).
        getline(in_chain_file, line);

        // Safety check for if we are already at the end of the file.
        if (in_chain_file.eof())
        {
            // If there are no other lines, then we are done and inform the user.
            std::cout << "Only the header was in the input pre-existing MCMC file. Starting a chain from scratch..." << std::endl;
        }
        else
        {
            // Check that: a. the parameter names in existing data match prior names, and
            // b. the block design of the data matches the current design.
            CheckDataPriorNameBlock(in_chain_file, 6, ',');

            // Set the number of MCMC steps already completed in the data.
            SetDataInitialStep(in_chain_file);

            // If the number of steps completed already is greater than or equal to
            // the number of steps already completed, then there is nothing to do!
            if (init_iter >= max_iter)
            {
                std::cout << "Warning: existing MCMC chain (" << init_iter;
                std::cout << " steps) is not shorter than the requested length (" << max_iter << " steps).";
                std::cout << " Skipping chain " << id << "..." << std::endl;
            }
            else
            {
                // Copy across the last log-likelihood information.
                SetDataInitialLogLikelihood(in_chain_file);

                // Copy across all the chain values from the file to chains variables.
                CopyDataChains(in_chain_file, 6, ',');

                // Setup and attempt to open the file containing the proposal information.
                size_t start_pos = file_chains_path.find(std::string("/pmcmc_"));
                file_chains_path.replace(start_pos, std::string("/pmcmc_").length(), std::string("/pmcmc_proposal_"));

                // Copy across the accepted chain (from the proposal file).
                CopyDataAccepted(file_chains_path, 7, ',');

                // Setup the rolling accepted counter for each block.
                CalculateRollingAccepted(init_iter);

                // Setup the mean and covariance matrix for each block.
                CalculateRollingMeanCov(init_iter);
            }
        }

        // Close the file we opened.
        in_chain_file.close();
    }
}

// Function to repeatedly evaluate the marginal log-likelihood of the default parameter set.
void Mcmc::AssessLogLikelihood(Data *data, Parameters *pars, Particle *particle, Simulation *sim)
{
    // For a compile-time selected number of repeats.
    for (int iter = 0; iter < max_iter; ++iter)
    {
        // Copy the default parameter sets to the parameter Markov chains.
        // To align the chains with a full MCMC run, store the result in the
        // 'next' step of the parameter chains (hence the +1).
        CopyParsToChains(iter, 1, pars);

        // Run a particle filter.
        log_likelihood[iter * n_blocks + 1] = particle->ParticleFilter(data, pars, sim);

        // Write simulation output and log-likelihood to file.
        sim->WriteSingleTraj(particle, iter, 0);
        WriteChains(iter, 0);
        particle->WriteESS(iter);

        // Output evaluation progress to console.
        if ((iter + 1) % RVF_UPDATE_FREQ == 0)
        {
            std::cout << "Repeats completed on chain " << id << " with " << particle->GetParticleNum() << " particles: " << iter + 1 << " / " << max_iter;
            std::cout << "\tLog-likelihood: " << log_likelihood[iter * n_blocks + 1] << std::endl;
        }
    }
}

// Metropolis-Hastings MCMC algorithm.
void Mcmc::Run(Data *data, Parameters *pars, Particle *particle, Simulation *sim, bool record_sim)
{
    // Only calculate the initial log-likelihood if there is no existing data.
    if (init_iter == 0)
    {
        // Set the simulation parameters on the parameter values sampled from the prior.
        SetSimPars(0, 0, pars);

        // Run a particle filter to get an established baseline for the initial parameters.
        proposal_log_likelihood[0] = particle->ParticleFilter(data, pars, sim);
        log_likelihood[0] = proposal_log_likelihood[0];
    }

    // For each iteration in the MCMC.
    for (int iter = init_iter; iter < max_iter; ++iter)
    {
        for (int block_id = 0; block_id < n_blocks; ++block_id)
        {
            // Propose a new parameter set based on the previously accepted values.
            // Proposed parameters are stored in block_id + 1.
            // Retrieve the log-ratio of the proposals q(theta | theta') / q(theta' | theta).
            double log_ratio_proposal = ProposeAMH(iter, block_id);

            // Set the simulation parameters to the parameters sampled from the
            // proposal distribution.
            SetSimPars(iter, block_id + 1, pars);

            // Run a particle filter if the proposed set of parameters are valid.
            if (IsProposalValid(iter, block_id + 1))
            {
                proposal_log_likelihood[iter * n_blocks + block_id + 1] = particle->ParticleFilter(data, pars, sim);

                // Calculate the log acceptance ratio of the proposed parameter set.
                // Note that as the proposal distribution is symmetric, there is no need
                // to include the term account for bias in the proposal distribution.
                double log_acceptance_ratio = proposal_log_likelihood[iter * n_blocks + block_id + 1] - log_likelihood[iter * n_blocks + block_id];
                log_acceptance_ratio += EvaluatePriorRatio(iter, block_id + 1); // Factor in the priors.
                log_acceptance_ratio += log_ratio_proposal;                     // Factor in the proposal.

                // Adapt the proposal distribution.
                double accept_rate = exp(log_acceptance_ratio);
                if (accept_rate > 1.0)
                {
                    accept_rate = 1.0;
                }

                // Generate a random number between zero and one, and compare with the
                // acceptance ratio. Reject if acceptance ratio is too small.
                accepted_chain[iter * n_blocks + block_id + 1] = (gsl_ran_flat(rng, 0, 1) > exp(log_acceptance_ratio)) ? false : true;
            }
            else
            {
                // Reject the parameter set if the proposal is invalid.
                proposal_log_likelihood[iter * n_blocks + block_id + 1] = -1e10;
                accepted_chain[iter * n_blocks + block_id + 1] = false;
            }

            // Update the chain depending on whether the proposed parameter set was
            // rejected or accepted.
            if (!accepted_chain[iter * n_blocks + block_id + 1])
            {
                // Reject the proposed parameter set.
                // For each parameter, set the current iteration to the previous.
                for (int i = 0; i < n_pars; ++i)
                {
                    chains[i][iter * n_blocks + block_id + 1] = chains[i][iter * n_blocks + block_id];
                }

                // Update the rolling number of acceptances if necessary.
                if ((iter + 1) > RVF_NROLLING)
                {
                    rolling_accepted[block_id] -= static_cast<int>(accepted_chain[(iter - RVF_NROLLING) * n_blocks + block_id + 1]);
                }

                // Do the same for the log-likelihood.
                log_likelihood[iter * n_blocks + block_id + 1] = log_likelihood[iter * n_blocks + block_id];
            }
            else
            {
                // Store the proposed log-likelihood.
                log_likelihood[iter * n_blocks + block_id + 1] = proposal_log_likelihood[iter * n_blocks + block_id + 1];

                // Update the rolling number of acceptances on the block.
                if ((iter + 1) > RVF_NROLLING)
                {
                    rolling_accepted[block_id] -= static_cast<int>(accepted_chain[(iter - RVF_NROLLING) * n_blocks + block_id + 1]);
                }
                ++rolling_accepted[block_id];

                // Output one trajectory of the simulation results.
                if (record_sim)
                {
                    sim->WriteSingleTraj(particle, iter, block_id);
                    particle->WriteESS(iter);
                }
            }
            // Write chains for the current block to file.
            WriteChains(iter, block_id);
            WriteProposal(iter, block_id);
        }

        // Update the empirical covariance matrix if necessary.
        UpdateMeanCov(iter + 1);

        // Print an update to console.
        PrintProgress(iter + 1);
    }
}

// Function to copy parameters to the markov chains.
// Note: when new parameters (to infer) are added or removed, this must be
// changed. Default parameters are set in parameters.cpp.
void Mcmc::CopyParsToChains(int iter, int block_id, Parameters *pars)
{
    // Set the parameters in the simulation to be the
    // proposed set of parameters in theta.
    for (int i = 0; i < n_pars; ++i)
    {
        // Currently the comparison of the parameter name and prior name is hard coded for each parameter name.
        // This could be removed if parameter names were coded into the definition of parameters.h.
        if (priors[i]->par_name.compare("p_immune_start_anj") == 0)
        {
            chains[i][iter * n_blocks + block_id] = pars->p_immune_start[0];
        }
        else if (priors[i]->par_name.compare("p_immune_start_gra") == 0)
        {
            chains[i][iter * n_blocks + block_id] = pars->p_immune_start[1];
        }
        else if (priors[i]->par_name.compare("p_immune_start_may") == 0)
        {
            chains[i][iter * n_blocks + block_id] = pars->p_immune_start[2];
        }
        else if (priors[i]->par_name.compare("p_immune_start_moh") == 0)
        {
            chains[i][iter * n_blocks + block_id] = pars->p_immune_start[3];
        }
        else if (priors[i]->par_name.compare("trans_scale_anj") == 0)
        {
            chains[i][iter * n_blocks + block_id] = pars->trans_scale[0];
        }
        else if (priors[i]->par_name.compare("trans_scale_gra") == 0)
        {
            chains[i][iter * n_blocks + block_id] = pars->trans_scale[1];
        }
        else if (priors[i]->par_name.compare("trans_scale_may") == 0)
        {
            chains[i][iter * n_blocks + block_id] = pars->trans_scale[2];
        }
        else if (priors[i]->par_name.compare("trans_scale_moh") == 0)
        {
            chains[i][iter * n_blocks + block_id] = pars->trans_scale[3];
        }
        else if (priors[i]->par_name.compare("intro_rate_anj") == 0)
        {
            chains[i][iter * n_blocks + block_id] = pars->intro_rate[0];
        }
        else if (priors[i]->par_name.compare("intro_rate_gra") == 0)
        {
            chains[i][iter * n_blocks + block_id] = pars->intro_rate[1];
        }
        else if (priors[i]->par_name.compare("intro_rate_may") == 0)
        {
            chains[i][iter * n_blocks + block_id] = pars->intro_rate[2];
        }
        else if (priors[i]->par_name.compare("intro_rate_moh") == 0)
        {
            chains[i][iter * n_blocks + block_id] = pars->intro_rate[3];
        }
        else if (priors[i]->par_name.compare("move_anj_gra") == 0)
        {
            chains[i][iter * n_blocks + block_id] = pars->p_move[0][1];
        }
        else if (priors[i]->par_name.compare("move_anj_may") == 0)
        {
            chains[i][iter * n_blocks + block_id] = pars->p_move[0][2];
        }
        else if (priors[i]->par_name.compare("move_anj_moh") == 0)
        {
            chains[i][iter * n_blocks + block_id] = pars->p_move[0][3];
        }
        else if (priors[i]->par_name.compare("move_gra_anj") == 0)
        {
            chains[i][iter * n_blocks + block_id] = pars->p_move[1][0];
        }
        else if (priors[i]->par_name.compare("move_gra_moh") == 0)
        {
            chains[i][iter * n_blocks + block_id] = pars->p_move[1][3];
        }
        else if (priors[i]->par_name.compare("move_moh_anj") == 0)
        {
            chains[i][iter * n_blocks + block_id] = pars->p_move[3][0];
        }
        else if (priors[i]->par_name.compare("move_moh_gra") == 0)
        {
            chains[i][iter * n_blocks + block_id] = pars->p_move[3][1];
        }
        else if (priors[i]->par_name.compare("ndvi_rate") == 0)
        {
            chains[i][iter * n_blocks + block_id] = pars->ndvi_rate[0];
        }
        else if (priors[i]->par_name.compare("ndvi_rate_anj") == 0)
        {
            chains[i][iter * n_blocks + block_id] = pars->ndvi_rate[0];
        }
        else if (priors[i]->par_name.compare("ndvi_rate_gra") == 0)
        {
            chains[i][iter * n_blocks + block_id] = pars->ndvi_rate[1];
        }
        else if (priors[i]->par_name.compare("ndvi_rate_may") == 0)
        {
            chains[i][iter * n_blocks + block_id] = pars->ndvi_rate[2];
        }
        else if (priors[i]->par_name.compare("ndvi_rate_moh") == 0)
        {
            chains[i][iter * n_blocks + block_id] = pars->ndvi_rate[3];
        }
        else if (priors[i]->par_name.compare("overdispersion") == 0)
        {
            chains[i][iter * n_blocks + block_id] = pars->overdispersion[0];
        }
        else if (priors[i]->par_name.compare("overdispersion_anj") == 0)
        {
            chains[i][iter * n_blocks + block_id] = pars->overdispersion[0];
        }
        else if (priors[i]->par_name.compare("overdispersion_gra") == 0)
        {
            chains[i][iter * n_blocks + block_id] = pars->overdispersion[1];
        }
        else if (priors[i]->par_name.compare("overdispersion_may") == 0)
        {
            chains[i][iter * n_blocks + block_id] = pars->overdispersion[2];
        }
        else if (priors[i]->par_name.compare("overdispersion_moh") == 0)
        {
            chains[i][iter * n_blocks + block_id] = pars->overdispersion[3];
        }
        else
        {
            std::cout << "Cannot assign inference parameter '" << priors[i]->par_name << "' to a simulation parameter." << std::endl;
        }
    }
}

// Function to set the simulation parameters.
// Note: when new parameters (to infer) are added or removed, this must be
// changed. Default parameters are set in parameters.cpp.
void Mcmc::SetSimPars(int iter, int block_id, Parameters *pars)
{
    // Set the parameters in the simulation to be the
    // proposed set of parameters in theta.
    for (int i = 0; i < n_pars; ++i)
    {
        // Currently the comparison of the parameter name and prior name is hard coded for each parameter name.
        // This could be removed if parameter names were coded into the definition of parameters.h.
        if (priors[i]->par_name.compare("p_immune_start_anj") == 0)
        {
            pars->p_immune_start[0] = chains[i][iter * n_blocks + block_id];
        }
        else if (priors[i]->par_name.compare("p_immune_start_gra") == 0)
        {
            pars->p_immune_start[1] = chains[i][iter * n_blocks + block_id];
        }
        else if (priors[i]->par_name.compare("p_immune_start_may") == 0)
        {
            pars->p_immune_start[2] = chains[i][iter * n_blocks + block_id];
        }
        else if (priors[i]->par_name.compare("p_immune_start_moh") == 0)
        {
            pars->p_immune_start[3] = chains[i][iter * n_blocks + block_id];
        }
        else if (priors[i]->par_name.compare("trans_scale_anj") == 0)
        {
            pars->trans_scale[0] = chains[i][iter * n_blocks + block_id];
        }
        else if (priors[i]->par_name.compare("trans_scale_gra") == 0)
        {
            pars->trans_scale[1] = chains[i][iter * n_blocks + block_id];
        }
        else if (priors[i]->par_name.compare("trans_scale_may") == 0)
        {
            pars->trans_scale[2] = chains[i][iter * n_blocks + block_id];
        }
        else if (priors[i]->par_name.compare("trans_scale_moh") == 0)
        {
            pars->trans_scale[3] = chains[i][iter * n_blocks + block_id];
        }
        else if (priors[i]->par_name.compare("intro_rate_anj") == 0)
        {
            pars->intro_rate[0] = chains[i][iter * n_blocks + block_id];
        }
        else if (priors[i]->par_name.compare("intro_rate_gra") == 0)
        {
            pars->intro_rate[1] = chains[i][iter * n_blocks + block_id];
        }
        else if (priors[i]->par_name.compare("intro_rate_may") == 0)
        {
            pars->intro_rate[2] = chains[i][iter * n_blocks + block_id];
        }
        else if (priors[i]->par_name.compare("intro_rate_moh") == 0)
        {
            pars->intro_rate[3] = chains[i][iter * n_blocks + block_id];
        }
        else if (priors[i]->par_name.compare("move_anj_gra") == 0)
        {
            pars->p_move[0][1] = chains[i][iter * n_blocks + block_id];
        }
        else if (priors[i]->par_name.compare("move_anj_may") == 0)
        {
            pars->p_move[0][2] = chains[i][iter * n_blocks + block_id];
        }
        else if (priors[i]->par_name.compare("move_anj_moh") == 0)
        {
            pars->p_move[0][3] = chains[i][iter * n_blocks + block_id];
        }
        else if (priors[i]->par_name.compare("move_gra_anj") == 0)
        {
            pars->p_move[1][0] = chains[i][iter * n_blocks + block_id];
        }
        else if (priors[i]->par_name.compare("move_gra_moh") == 0)
        {
            pars->p_move[1][3] = chains[i][iter * n_blocks + block_id];
        }
        else if (priors[i]->par_name.compare("move_moh_anj") == 0)
        {
            pars->p_move[3][0] = chains[i][iter * n_blocks + block_id];
        }
        else if (priors[i]->par_name.compare("move_moh_gra") == 0)
        {
            pars->p_move[3][1] = chains[i][iter * n_blocks + block_id];
        }
        else if (priors[i]->par_name.compare("ndvi_rate") == 0)
        {
            for (int j = 0; j < pars->n_island; ++j)
            {
                pars->ndvi_rate[j] = chains[i][iter * n_blocks + block_id];
            }
        }
        else if (priors[i]->par_name.compare("ndvi_rate_anj") == 0)
        {
            pars->ndvi_rate[0] = chains[i][iter * n_blocks + block_id];
        }
        else if (priors[i]->par_name.compare("ndvi_rate_gra") == 0)
        {
            pars->ndvi_rate[1] = chains[i][iter * n_blocks + block_id];
        }
        else if (priors[i]->par_name.compare("ndvi_rate_may") == 0)
        {
            pars->ndvi_rate[2] = chains[i][iter * n_blocks + block_id];
        }
        else if (priors[i]->par_name.compare("ndvi_rate_moh") == 0)
        {
            pars->ndvi_rate[3] = chains[i][iter * n_blocks + block_id];
        }
        else if (priors[i]->par_name.compare("overdispersion_anj") == 0)
        {
            pars->overdispersion[0] = chains[i][iter * n_blocks + block_id];
        }
        else if (priors[i]->par_name.compare("overdispersion_gra") == 0)
        {
            pars->overdispersion[1] = chains[i][iter * n_blocks + block_id];
        }
        else if (priors[i]->par_name.compare("overdispersion_may") == 0)
        {
            pars->overdispersion[2] = chains[i][iter * n_blocks + block_id];
        }
        else if (priors[i]->par_name.compare("overdispersion_moh") == 0)
        {
            pars->overdispersion[3] = chains[i][iter * n_blocks + block_id];
        }
        else if (priors[i]->par_name.compare("overdispersion") == 0)
        {
            for (int j = 0; j < pars->n_island; ++j)
            {
                pars->overdispersion[j] = chains[i][iter * n_blocks + block_id];
            }
        }
        else
        {
            std::cout << "Cannot assign inference parameter '" << priors[i]->par_name << "' to a simulation parameter." << std::endl;
        }
    }

    // Make sure the movement parameter is appropriately normalised.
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

// Function to update the mean and covariance matrix of parameters.
void Mcmc::UpdateMeanCov(int n_mcmc_steps)
{
    // We will use an update formula for a rolling mean and calculate the covariance from scratch each time using the means.
    // First determine if we use a rolling update formula, or a simple update formula for the mean.
    bool is_rolling_update = n_mcmc_steps > RVF_NROLLING;

    // First calculate how many samples are needed in the rolling mean and covariance.
    int n_samples = is_rolling_update ? RVF_NROLLING : n_mcmc_steps;

    // Create a double equivalent of the number of samples.
    double n_samples_double = static_cast<double>(n_samples);

    // Update the mean of each parameter.
    for (int i = 0; i < n_pars; ++i)
    {

        // The update formula depends on if we are at the rolling phase.
        if (is_rolling_update)
        {
            mean[i] = mean[i] + ((chains[i][n_mcmc_steps * n_blocks] - chains[i][(n_mcmc_steps - RVF_NROLLING) * n_blocks]) / n_samples_double);
        }
        else
        {
            mean[i] = mean[i] * ((n_samples_double - 1.0) / n_samples_double) + (chains[i][n_mcmc_steps * n_blocks] / n_samples_double);
        }
    }

    // We can only update the covariance matrix if we have 3 or more samples.
    if (n_samples >= 3)
    {

        // Calculate the first ID to start at when calculating the covariance.
        int first_chain_id = (n_mcmc_steps - RVF_NROLLING + 1) <= 1 ? n_blocks : (n_mcmc_steps - RVF_NROLLING + 1) * n_blocks;

        // For each parameter in the model...
        for (int i = 0; i < n_pars; ++i)
        {

            // Determine which block the parameter is on.
            int block_id = block_design[i];

            // Extract the ID of parameter i on the block.
            int b_i = block_idx[i];

            // The covariance matrix is symmetric, so we only need to check from i up to n_pars - 1.
            for (int j = i; j < n_pars; ++j)
            {

                // If parameter j is on the same block as parameter i, then it is worth updating the covariance matrix!
                if (block_design[j] == block_id)
                {

                    // Extract the ID of parameter j on the block.
                    int b_j = block_idx[j];

                    // Declare a variable for creating the covariance betwene parameter i and parameter j.
                    double cov = gsl_stats_covariance_m(chains[i] + first_chain_id, n_blocks, chains[j] + first_chain_id, n_blocks, n_samples, mean[i], mean[j]);

                    // Store the saved value of the sample covariance into the appropriate blocked covariance matrix.
                    gsl_matrix_set(covariance[block_id], b_i, b_j, cov);
                    gsl_matrix_set(covariance[block_id], b_j, b_i, cov);
                }
            }
        }
    }

    // Print information for debugging if necessary.
    if (RVF_DEBUG_COV == 1)
    {

        // Declare an output string.
        char out_str[20];

        // First output the chain values at the current position.
        std::cout << "\nChain (n_mcmc_steps=" << n_mcmc_steps << "):\n";
        for (int i = 0; i < n_pars; ++i)
        {
            sprintf(out_str, "%+.10E", chains[i][n_mcmc_steps * n_blocks]);
            std::cout << out_str << ", ";
        }

        // Now output the mean of the chain so far.
        std::cout << "\nMean (n_mcmc_steps=" << n_mcmc_steps << "):\n";
        for (int i = 0; i < n_pars; ++i)
        {
            sprintf(out_str, "%+.10E", mean[i]);
            std::cout << out_str << ", ";
        }

        // Finally display the empirical covariance matrix of the chain so far.
        std::cout << "\n";
        for (int block_id = 0; block_id < n_blocks; ++block_id)
        {
            std::cout << "\nCovariance (n_mcmc_steps=" << n_mcmc_steps << ", block=" << block_id << "):\n";
            for (int i = 0; i < block_size[block_id]; ++i)
            {
                for (int j = 0; j < block_size[block_id]; ++j)
                {
                    sprintf(out_str, "%+.10E", gsl_matrix_get(covariance[block_id], i, j));
                    std::cout << out_str << ", ";
                }
                std::cout << "\n";
            }
        }
        std::cout << "\n";
    }
}

// Function to propose a new parameter set based on an adaptive random-walk.
double Mcmc::ProposeAMH(int iter, int block_id)
{
    // Generate a random number to determine what type of proposal to use.
    double p_proposal = gsl_ran_flat(rng, 0.0, 1.0);

    // Set the probability for each proposal type. The options are:
    // (1) propose from the prior distribution defined in the constructor,
    // (2) propose from a mixture distribution of fixed independent random walk, and
    //     a multivariate gaussian with empirical covariance matrix.
    double p_rw = 0.05;

    // Initialise the log-ratio of proposals: that is the q(theta_{i-1} | theta') / q(theta' | theta_{i-1}).
    double log_ratio_proposal = 0.0;

    // For the pre-defined first few iterations, only explore the parameter space using the
    // priors of the parameters.
    if (p_proposal < prob_prior)
    {

        // Propose parameters on the block using the priors of each parameter.
        for (int i = 0; i < n_pars; ++i)
        {

            // If the corresponding parameter is on the block.
            if (block_id == block_design[i])
            {
                // Propose from the prior distribution.
                chains[i][iter * n_blocks + block_id + 1] = priors[i]->Sample();

                // Update the log-proposal ratio.
                log_ratio_proposal += priors[i]->Lpdf(chains[i][iter * n_blocks + block_id]);
                log_ratio_proposal -= priors[i]->Lpdf(chains[i][iter * n_blocks + block_id + 1]);
            }
            else
            {

                // If the corresponding parameter does not lie on the block, then just use the
                // previously accepted parameter value.
                chains[i][iter * n_blocks + block_id + 1] = chains[i][iter * n_blocks + block_id];
            }

            // Record the proposed set of parameters separately.
            proposal_chains[i][iter * n_blocks + block_id + 1] = chains[i][iter * n_blocks + block_id + 1];
        }
    }
    else
    {

        // Otherwise, we propose a random walk from the current location in parameter space.
        // The log ratio of proposals here is zero since we are using a random walk and multivariate
        // Gaussian, so we do not need to update it from 0.

        // First determine if the random walk should be adaptive or not.
        if ((rolling_accepted[block_id] < 2 * block_size[block_id]) || (p_proposal < (prob_prior + p_rw)))
        {

            // Copy across the already Cholesky decomposed random walk matrix.
            gsl_matrix_memcpy(proposal_covariance[block_id], rw_covariance[block_id]);
        }
        else
        {

            // Copy across the relevant covariance matrix.
            gsl_matrix_memcpy(proposal_covariance[block_id], covariance[block_id]);

            // Scale the covariance matrix according to Sherlock et al. (2015) (2.562) or the classic 2.38
            gsl_matrix_scale(proposal_covariance[block_id], 2.562 * 2.562 / static_cast<double>(block_size[block_id]));

            // Turn the error handler off for Cholesky-decomposition.
            gsl_error_handler_t *gsl_handle = gsl_set_error_handler_off();

            // Cholesky decomposition on the covariance matrix.
            int chol_code = gsl_linalg_cholesky_decomp1(proposal_covariance[block_id]);

            // If the matrix cannot be decomposed, then revert to using a small random-walk proposal.
            if (chol_code == GSL_EDOM)
            {

                // Inform the user that the matrix could not be decomposed.
                std::cout << "Empirical covariance matrix cannot be decomposed for iteration " << iter << " on block " << block_id << "." << std::endl;

                // Copy across the already Cholesky decomposed random walk matrix.
                gsl_matrix_memcpy(proposal_covariance[block_id], rw_covariance[block_id]);
            }

            // Restore default error-handling.
            gsl_set_error_handler(gsl_handle);
        }

        // Propose new parameter set.
        gsl_ran_multivariate_gaussian(rng, zero_vec[block_id], proposal_covariance[block_id], proposal[block_id]);

        // Store the result in the next position in the chain.
        for (int i = 0; i < n_pars; ++i)
        {

            // If the parameter is in the requested block, then store the proposal.
            if (block_design[i] == block_id)
            {

                // A random walk proposal.
                chains[i][iter * n_blocks + block_id + 1] = chains[i][iter * n_blocks + block_id] + gsl_vector_get(proposal[block_id], block_idx[i]);
            }
            else
            {
                // Not on the block, so use the previous value.
                chains[i][iter * n_blocks + block_id + 1] = chains[i][iter * n_blocks + block_id];
            }

            // Record the proposed set of parameters separately.
            proposal_chains[i][iter * n_blocks + block_id + 1] = chains[i][iter * n_blocks + block_id + 1];
        }
    }

    // Return the logged ratio of proposals.
    return log_ratio_proposal;
}

// Check the validity of proposed parameters.
bool Mcmc::IsProposalValid(int iter, int block_id)
{
    // Declare that all proposed parameters are initially valid.
    bool is_valid = true;

    // For each parameter, use member function to check it is valid.
    for (int i = 0; i < n_pars; ++i)
    {
        is_valid &= priors[i]->IsValid(chains[i][iter * n_blocks + block_id]);
    }

    // Return if all parameters are valid.
    return is_valid;
}

// Function to print the progress of the MCMC to console.
void Mcmc::PrintProgress(int n_mcmc_steps)
{
    if (n_mcmc_steps % RVF_UPDATE_FREQ == 0)
    {
        // Define a fixed-length output string.
        char out_str[1024];

        // First store the total number of MCMC steps completed and the current log-likelihood.
        sprintf(out_str, "\nSummary information of chain %.2d\n===============================", id);
        sprintf(out_str, "%s\nMCMC steps completed / maximum number of steps:\n %*d / %*d", out_str, (int)floor(log10(max_iter)) + 1, n_mcmc_steps, (int)floor(log10(max_iter)) + 1, max_iter);
        sprintf(out_str, "%s\nCurrent logged estimate of marginal likelihood:\n %+.3e", out_str, log_likelihood[n_mcmc_steps * n_blocks]);
        sprintf(out_str, "%s\nAcceptance rate per proposal block:\n ", out_str);

        // Add on the acceptance rate per block.
        for (int block_id = 0; block_id < n_blocks; ++block_id)
        {
            // Calculate how many MCMC steps are used in the rolling acceptance rate.
            int n_rolling_steps = (n_mcmc_steps > RVF_NROLLING) ? RVF_NROLLING : n_mcmc_steps;
            sprintf(out_str, "%s %6.2f%%", out_str, 100.0 * rolling_accepted[block_id] / static_cast<double>(n_rolling_steps));
        }
        sprintf(out_str, "%s\n", out_str);

        // Note how many iterations have been completed.
        std::cout << out_str << std::flush;
    }
}

// Function to evaluate the priors in the log-acceptance ratio.
double Mcmc::EvaluatePriorRatio(int iter, int block_id)
{
    // Initialise the log-prior ratio.
    double log_prior_ratio = 0.0;

    // For each parameter...
    for (int i = 0; i < n_pars; ++i)
    {
        // Evaluate the prior at the current iteration and previous.
        log_prior_ratio += priors[i]->Lpdf(chains[i][iter * n_blocks + block_id]) - priors[i]->Lpdf(chains[i][iter * n_blocks + block_id - 1]);
    }

    // Return the log-prior ratio.
    return log_prior_ratio;
}

// Function to write priors to file.
void Mcmc::WritePriors()
{
    // Delcare the file stream.
    std::fstream file;

    // Open the file for writing.
    file.open(static_cast<std::string>(RVF_ODIR) + static_cast<std::string>(RVF_DIRSUFFIX) + "pmcmc_priors.csv", std::fstream::out);

    // Check that the file opened.
    if (file.is_open())
    {
        // If the file could be opened, write the header.
        file << "PAR_NAME,PRIOR_DIST,PRIOR_PARS";

        // For each parameter that we are inferring, output its information.
        for (int i = 0; i < n_pars; ++i)
        {
            file << "\n"
                 << priors[i]->GetInfo();
        }

        // Close the file once completed.
        file.close();
    }
    else
    {
        std::cout << "Prior file could not be opened for writing." << std::endl;
        exit(2);
    }
}

// Function to write the chains of the inferred parameters to file.
void Mcmc::WriteChains(int iter, int block_id)
{
    // Output the chain information for the current MCMC step.
    for (int i = 0; i < n_pars; ++i)
    {
        file_chains << "\n";
        file_chains << iter << "," << block_id << "," << priors[i]->par_name;
        file_chains << "," << block_design[i];
        file_chains << "," << chains[i][iter * n_blocks + block_id + 1];
        file_chains << "," << log_likelihood[iter * n_blocks + block_id + 1];
    }

    // Make sure that the data is sent to the file at this point.
    file_chains << std::flush;
}

// Function to write the proposal chains of the inferred parameters to file.
void Mcmc::WriteProposal(int iter, int block_id)
{

    // Output the chain information for the current MCMC step.
    for (int i = 0; i < n_pars; ++i)
    {
        file_proposal << "\n";
        file_proposal << iter << "," << block_id << "," << priors[i]->par_name;
        file_proposal << "," << block_design[i];
        file_proposal << "," << proposal_chains[i][iter * n_blocks + block_id + 1];
        file_proposal << "," << proposal_log_likelihood[iter * n_blocks + block_id + 1];
        file_proposal << "," << accepted_chain[iter * n_blocks + block_id + 1];
    }

    // Make sure that the data is sent to the file at this point.
    file_proposal << std::flush;
}
