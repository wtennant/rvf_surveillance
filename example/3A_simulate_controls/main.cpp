// main.cpp: Describes the workflow of running and fitting the RVF model.
#include <chrono>         // For timing the application.
#include <filesystem>     // For creating new directories.
#include <iostream>       // Input-output to console.
#include <math.h>         // Logarithms.
#include <cstring>        // Strings.
#include "stdlib.h"       // Standard library.
#include "omp.h"          // OpenMP.
#include "config.h"       // Number of MCMC chains to run.
#include "data.h"         // Data class definition.
#include "posterior.h"    // Posterior class definition.
#include "parameters.h"   // Parameter class definition.
#include "simulation.h"   // Function to simulate RVF dynamics.

// Function to check input arguments for a specific flag.
int argv_check(int argc, char* argv[], const char* flag)
{
    // By default assume the input arguments do not contain the desired string.
    int return_value = -1;

    // Check if there are even any arguments in argv.
    int i = 0;
    while (i < argc)
    {
        if (strcmp(argv[i], flag) == 0) {
            return_value = i;
        }

        // Check the next input argument.
        ++i;
    }

    // Return the index of the flag.
    return return_value;
}

int main(int argc, char* argv[])
{
    // Define the input and output directories.
    std::string in_dir = std::string(RVF_IDIR);
    std::string out_dir = std::string(RVF_ODIR);

    // If a command argument is given to adjust the input and output directories,
    // append this to the input and output strings.
    int argv_idx = argv_check(argc, argv, "-io");
    if (argv_idx != -1)
    {
        in_dir.append(std::string(argv[argv_idx + 1]));
        out_dir.append(std::string(argv[argv_idx + 1]));
    }

    // The output directory may be in an additional subdirectory.
    argv_idx = argv_check(argc, argv, "-o");
    if (argv_idx != -1)
    {
        out_dir.append(std::string(argv[argv_idx + 1]));
    }

    // First check if the configuration is specified correctly.
    if (omp_get_max_threads() < RVF_NTHREAD_PARTICLES)
    {
        std::cout << "Warning: requested threads exceeds capacity of the system." << std::endl;
    }

    // Inform the user of the input and output directories.
    std::cout << "Requested input directory: " << in_dir << std::endl;
    std::cout << "Requested output directory: " << out_dir << std::endl;

    // Check if the input directory exists.
    std::filesystem::path indir = in_dir;
    if (!std::filesystem::exists(indir))
    {
        std::cout << "The requested input folder (" << indir.string() << ") does not exist." << std::endl;
        std::cout << "Terminating the programme..." << std::endl;
        exit(1);
    }

    // Create directory for output files if necessary.
    // Check if the directory already exists first.
    std::filesystem::path outdir = out_dir;
    if (!std::filesystem::exists(outdir))
    {
        // If not does not exist, then just create the directory.
        bool dir_created = std::filesystem::create_directories(outdir);

        // If the directory name is invalid, then inform the user.
        if (dir_created)
        {
            std::cout << "The output folder (" << outdir.string() << ") was created." << std::endl;
        }
        else
        {
            std::cout << "The requested output folder (" << outdir.string() << ") is invalid." << std::endl;
            std::cout << "Terminating the programme..." << std::endl;
            exit(1);
        }        
    }

    // Get the start time of the programme.
    auto start = std::chrono::high_resolution_clock::now();

    // Setup default parameters for the model.
    Parameters pars;

    // If control arguments are supplied, modify the model parameters.
    // First check for transmission controls.
    argv_idx = argv_check(argc, argv, "-ct");
    if ((argv_idx != -1) && (argc > argv_idx + 1))
    {
        // If the command exists, update the transmission reduction factor for each island.
        // Split the string by commas.
        char* ptr = strtok(argv[argv_idx + 1], ",");
        for (int i = 0; i < pars.n_island; ++i)
        {
            pars.control_trans[i] = atof(ptr);
            ptr = strtok(NULL, ",");
        }
        
        // Inform the user of the control scenario.
        std::cout << "Control scenario (reduction to disease transmission): ";
        for (int i = 0; i < pars.n_island; ++i)
        {
            std::cout << "[" << i << "] <- " << pars.control_trans[i] << (i < pars.n_island - 1 ? ", " : "");
        }
        std::cout << std::endl;
    }

    // Check for vaccination controls.
    argv_idx = argv_check(argc, argv, "-cv");
    if ((argv_idx != -1) && (argc > argv_idx + 1))
    {
        // If the command exists, update the vaccination rate for each island.
        // Split the string by commas.
        char* ptr = strtok(argv[argv_idx + 1], ",");
        for (int i = 0; i < pars.n_island; ++i)
        {
            pars.control_vac_rate[i] = atof(ptr) / 48.0;
            ptr = strtok(NULL, ",");
        }
        
        // Inform the user of the control scenario.
        std::cout << "Control scenario (weekly vaccination probability): ";
        for (int i = 0; i < pars.n_island; ++i)
        {
            std::cout << "[" << i << "] <- " << pars.control_vac_rate[i] << (i < pars.n_island - 1 ? ", " : "");
        }
        std::cout << std::endl;
    }

    // Check if movement is restricted between islands.
    argv_idx = argv_check(argc, argv, "-cm");
    if ((argv_idx != -1) && (argc > argv_idx + 1))
    {
        // If the command exists, scale the imports into island i in
        // the movement matrix.
        char* ptr = strtok(argv[argv_idx + 1], ",");
        for (int i = 0; i < pars.n_island; ++i)
        {
            pars.control_move[i] = atof(ptr);
            ptr = strtok(NULL, ",");
            for (int j = 0; j < pars.n_island; ++j)
            {
                pars.p_move[j][i] *= (1.0 - pars.control_move[i]);
                pars.p_move[j][i] = pars.p_move[j][i] < 0.0 ? 0.0 : pars.p_move[j][i];
            }
        }
        
        // Inform the user of the control scenario.
        std::cout << "Control scenario (reduction to movement): ";
        for (int i = 0; i < pars.n_island; ++i)
        {
            std::cout << "[" << i << "] <- " << pars.control_move[i] << (i < pars.n_island - 1 ? ", " : "");
        }
        std::cout << std::endl;

        // Update the probability matrix for movement between islands.
        pars.UpdateNoMovement();
    }

    // Setup the data for the model.
    Data data(&pars, in_dir);

    // Setup the simulation space.
    Simulation sim(&pars, RVF_NPARTICLES, 0, out_dir, false);

    // Set up the posterior parameter and state space.
    Posterior post(&pars, in_dir, out_dir);

    // Update the user of progress.
    std::cout << std::format("Number of samples completed: {0:{2}d} / {1:{2}}", 0, RVF_NSAMPLES, static_cast<int>(ceil(log10(RVF_NSAMPLES + 1))));

    // Simulate the model forward in time for different samples from the posterior.
    #pragma omp parallel num_threads(RVF_NTHREAD_PARTICLES) shared(data, pars, sim, post)
    {
        for (int sample_id = 0; sample_id < RVF_NSAMPLES; ++sample_id)
        {
            #pragma omp single
            {
                // Sample from the posterior.
                post.SamplePosterior(&pars, &sim, sample_id);
            }

            // For every particle...
            #pragma omp for schedule(dynamic, RVF_OMP_CHUNK)
            for (int p = 0; p < RVF_NPARTICLES; ++p)
            {
                // Get the working ID of the thread.
                int thread_id = omp_get_thread_num();

                // Simulate from the model.
                sim.Simulate(&data, &pars, 0, pars.n_steps, p, thread_id);
            }

            // Write all trajectories to file and update the user of progress.
            #pragma omp single
            {
                if (argv_check(argc, argv, "-fullwrite") != -1)
                {
                    sim.WriteAllTraj(sample_id);
                }
                sim.WriteSummaryTraj(sample_id);

                // Update the user of progress.
                std::cout << std::format("\rNumber of samples completed: {0:{2}d} / {1:{2}}", sample_id + 1, RVF_NSAMPLES, static_cast<int>(ceil(log10(RVF_NSAMPLES + 1))));
            }
        }
    }

    // Write the model parameters to file.
    pars.WritePars(0, out_dir);

    // Write the IDs of the posterior to file.
    post.WriteSampleIds();

    // Get the time at the end of the programme.
    auto end = std::chrono::high_resolution_clock::now();

    // Calculate the time the programme took to run.
    std::chrono::duration<double, std::ratio<60>> duration = end - start;
    std::cout << "\nTime to execute application: " << duration.count() << " minutes" << std::endl;

    // Return an error-free code.
    return 0;
}