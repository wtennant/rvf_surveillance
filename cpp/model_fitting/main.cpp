// main.cpp: Describes the workflow of running and fitting the RVF model.
#include <chrono>         // For timing the application.
#include <filesystem>     // For creating new directories.
#include <iostream>       // Input-output to console.
#include "omp.h"          // OpenMP.
#include "config.h"       // Number of MCMC chains to run.
#include "data.h"         // Data class definition.
#include "distribution.h" // Parameter distributions.
#include "mcmc.h"         // MCMC class definition.
#include "parameters.h"   // Parameter class definition.
#include "particle.h"     // Particle filter class definition.
#include "simulation.h"   // Function to simulate RVF dynamics.

int main()
{
    // First check if the configuration is specified correctly.
    if (omp_get_max_threads() < RVF_NTHREAD_PARTICLES)
    {
        std::cout << "Warning: requested threads exceeds capacity of the system." << std::endl;
    }

    // Create directory for output files if necessary.
    // Check if the directory already exists first.
    std::filesystem::path outdir = static_cast<std::string>(RVF_ODIR) + static_cast<std::string>(RVF_DIRSUFFIX);
    if (!std::filesystem::exists(outdir))
    {
        // If not does not exist, then just create the directory.
        std::filesystem::create_directories(outdir);
        std::cout << "The output folder (" << outdir.string() << ") was created." << std::endl;
    }
    else if (RVF_APPEND == 0)
    {
        // If it exists, then warn the user that the directory is non-empty.
        std::cout << "The output folder (" << outdir.string() << ") already exists and appending was not requested." << std::endl;

        // Record the users preference.
        // Note that to proceed, the user must give a valid input.
        std::string input_string = "X";
        while ((input_string.compare("Y") != 0) && (input_string.compare("N") != 0))
        {
            std::cout << "Do you want to overwrite its contents? (Y/N) ";
            std::cin >> input_string;
        }

        // If the user does not want to overwrite, then terminate the program.
        if (input_string.compare("N") == 0)
        {
            std::cout << "Requested to preserve folder contents. Terminating programme...";
            return -1;
        }
    }
    else
    {
        // If not does not exist, then just create the directory.
        std::cout << "Instructed to append contents of output folder (" << outdir.string() << ")." << std::endl;
    }

    // Get the start time of the programme.
    auto start = std::chrono::high_resolution_clock::now();

    // Define whther or not to perofrm model fitting or evaluate the
    // log-likelihood for a fixed parameter set.
    if (RVF_ASSESS_LL == 1)
    {
        // For a range of number of particles...
        for (int i = RVF_NCHAINS - 1; i >= 0; --i)
        {
            // Set up parameters for the model.
            Parameters pars(i);

            // Set up the data for the model.
            Data data(&pars);

            // Define the number of particles to use.
            int n_particles = RVF_NPARTICLES;
            for (int j = 0; j < i; ++j)
            {
                n_particles *= 2;
            }

            // Set up space to run the simulation.
            Simulation sim(&pars, n_particles, i);

            // Set up a particle filter.
            Particle particle(&data, &pars, n_particles, i);

            // The number of repeats of the likelihood to make.
            int n_rep = RVF_ASSESS_LL_NPART;

            // Define the number of parmeters to infer.
            int n_pars = 17;

            // Declare space for all parameter prior distributions.
            Distribution **priors = new Distribution *[n_pars];

            // Set the prior distribution for all parameters of interest:
            // Proportion that are immune at time zero for each island.
            priors[0] = new Beta{"p_immune_start_anj", 5.0, 5.0};
            priors[1] = new Beta{"p_immune_start_gra", 5.0, 5.0};
            priors[2] = new Beta{"p_immune_start_may", 5.0, 5.0};
            priors[3] = new Beta{"p_immune_start_moh", 5.0, 5.0};

            // Maximum rate (per week) at which infections are introduced into each island.
            priors[4] = new LeftTruncNorm{"intro_rate_anj", 0.0, 1.253314 * 10.0 / 48.0, 0.0};
            priors[5] = new LeftTruncNorm{"intro_rate_gra", 0.0, 1.253314 * 10.0 / 48.0, 0.0};
            priors[6] = new LeftTruncNorm{"intro_rate_may", 0.0, 1.253314 * 10.0 / 48.0, 0.0};
            priors[7] = new LeftTruncNorm{"intro_rate_moh", 0.0, 1.253314 * 10.0 / 48.0, 0.0};

            // Scalar for the constant component of the transmission rate on each island.
            priors[8] = new Normal{"trans_scale_anj", -2.0, 2.0};
            priors[9] = new Normal{"trans_scale_gra", -2.0, 2.0};
            priors[10] = new Normal{"trans_scale_may", -2.0, 2.0};
            priors[11] = new Normal{"trans_scale_moh", -2.0, 2.0};

            // Scalar for the NDVI component the transmission rate on each island.
            priors[12] = new LeftTruncNorm{"ndvi_rate", 3.0, 2.0, 0.0};

            // Overdispersion of observations with respect to a binomial sample.
            priors[13] = new LeftTruncNorm{"overdispersion_anj", 0.0, 1.253314, 0.0};
            priors[14] = new LeftTruncNorm{"overdispersion_gra", 0.0, 1.253314, 0.0};
            priors[15] = new LeftTruncNorm{"overdispersion_may", 0.0, 1.253314, 0.0};
            priors[16] = new LeftTruncNorm{"overdispersion_moh", 0.0, 1.253314, 0.0};

            // Vector describing the design for block-wise updates.
            // Parameters of the same index will be put in the same block as one another.
            // The order of parameters corresponds to the ordering of theta below.
            // The block indices must start from zero. The increment between unique block indices is one.
            // The block design vector need not be monotonic.
            int *block_design = new int[n_pars]{0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0};

            // Set up the MCMC space.
            // Each chain begins (by default) at a random point in the prior, and explores the parameter space.
            // This is done for a short chain to initially explore the parameter space.
            Mcmc mcmc(priors, block_design, n_pars, n_rep, i);

            // Run the MCMC with the current simulation setup.
            mcmc.AssessLogLikelihood(&data, &pars, &particle, &sim);

            // Clear the block design matrices and prior distributions.
            delete[] block_design;
            for (int j = 0; j < n_pars; ++j)
            {
                delete priors[j];
            }
            delete[] priors;
        }
    }
    else
    {
        // For multiple MCMC chains...
        for (int i = 0; i < RVF_NCHAINS; ++i)
        {
            // Define the number of parmeters to infer.
            int n_pars = 17;

            // Declare space for all parameter prior distributions.
            Distribution **priors = new Distribution *[n_pars];

            // Set the prior distribution for all parameters of interest:
            // Proportion that are immune at time zero for each island.
            priors[0] = new Beta{"p_immune_start_anj", 5.0, 5.0};
            priors[1] = new Beta{"p_immune_start_gra", 5.0, 5.0};
            priors[2] = new Beta{"p_immune_start_may", 5.0, 5.0};
            priors[3] = new Beta{"p_immune_start_moh", 5.0, 5.0};

            // Maximum rate (per week) at which infections are introduced into each island.
            priors[4] = new LeftTruncNorm{"intro_rate_anj", 0.0, 1.253314 * 10.0 / 48.0, 0.0};
            priors[5] = new LeftTruncNorm{"intro_rate_gra", 0.0, 1.253314 * 10.0 / 48.0, 0.0};
            priors[6] = new LeftTruncNorm{"intro_rate_may", 0.0, 1.253314 * 10.0 / 48.0, 0.0};
            priors[7] = new LeftTruncNorm{"intro_rate_moh", 0.0, 1.253314 * 10.0 / 48.0, 0.0};

            // Scalar for the constant component of the transmission rate on each island.
            priors[8] = new Normal{"trans_scale_anj", -2.0, 2.0};
            priors[9] = new Normal{"trans_scale_gra", -2.0, 2.0};
            priors[10] = new Normal{"trans_scale_may", -2.0, 2.0};
            priors[11] = new Normal{"trans_scale_moh", -2.0, 2.0};

            // Scalar for the NDVI component the transmission rate on each island.
            priors[12] = new LeftTruncNorm{"ndvi_rate", 3.0, 2.0, 0.0};

            // Overdispersion of observations with respect to a binomial sample.
            priors[13] = new LeftTruncNorm{"overdispersion_anj", 0.0, 1.253314, 0.0};
            priors[14] = new LeftTruncNorm{"overdispersion_gra", 0.0, 1.253314, 0.0};
            priors[15] = new LeftTruncNorm{"overdispersion_may", 0.0, 1.253314, 0.0};
            priors[16] = new LeftTruncNorm{"overdispersion_moh", 0.0, 1.253314, 0.0};

            // Setup parameters for the model.
            Parameters pars(i);

            // Setup the data for the model.
            Data data(&pars);

            // Set the block design matrix for the sampling phase (post-exploration).
            // Here, it's generally more efficient to place all parameters on the same block.
            // Parameters of the same index will be put in the same block as one another.
            // The order of parameters corresponds to the ordering of theta below.
            // The block indices must start from zero. The increment between unique block indices is one.
            // The block design vector need not be monotonic.
            int *block_design = new int[n_pars]{0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0};

            // Set up the MCMC space for the sampling phase.
            Mcmc mcmc(priors, block_design, n_pars, RVF_NMCMC, i, false, 0.01);

            // This should only be done if not appending to an existing MCMC.
            if (RVF_APPEND == 0)
            {
                // Setup the particle filter and simulation space for the exploration phase
                // of the model fitting.
                Simulation sim_explore(&pars, RVF_NPARTICLES_EXPLORE, i, true);
                Particle particle_explore(&data, &pars, RVF_NPARTICLES_EXPLORE, i, true);

                // Vector describing the design for block-wise updates for the exploration phase.
                // Generally better to have more blocks during exploration.
                // The same block design rules from above apply.
                int *block_design_explore = new int[n_pars]{0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 2, 3, 3, 3, 3};

                // Set up the MCMC space for the exploration phase.
                // Each chain begins (by default) at a random point in the prior, and explores the parameter space.
                // This is done for a short chain to initially explore the parameter space.
                Mcmc mcmc_explore(priors, block_design_explore, n_pars, RVF_NMCMC_EXPLORE, i, true, 0.1);

                // Run the exploration phase of MCMC with the current simulation setup.
                mcmc_explore.Run(&data, &pars, &particle_explore, &sim_explore, false);

                // Use the exploration phase to set the initial parameter set of the sampling phase MCMC.
                double *explore_pars = new double[n_pars];
                mcmc_explore.GetFinalChain(explore_pars);

                // Set the initial parameter values for the chain. Use the end of the exploration phase.
                mcmc.SetInitialChain(explore_pars);

                // Clear up dynamically allocated memory of the exploration phase.
                delete[] block_design_explore;
                delete[] explore_pars;
            }

            // Setup space to run the simulation and particle filter for the sampling phase
            // of the model fitting procedure.
            Simulation sim(&pars, RVF_NPARTICLES, i);
            Particle particle(&data, &pars, RVF_NPARTICLES, i);

            // Run the sampling phase of the MCMC.
            mcmc.Run(&data, &pars, &particle, &sim);

            // Clear the block design matrices and prior distributions.
            delete[] block_design;
            for (int j = 0; j < n_pars; ++j)
            {
                delete priors[j];
            }
            delete[] priors;
        }
    }

    // Get the time at the end of the programme.
    auto end = std::chrono::high_resolution_clock::now();

    // Calculate the time the programme took to run.
    std::chrono::duration<double, std::ratio<60>> duration = end - start;
    std::cout << "\nTime to execute application: " << duration.count() << " minutes";

    // Return an error-free code.
    return 0;
}