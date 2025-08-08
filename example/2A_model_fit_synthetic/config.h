// config.h: Configures macros for directories to read files in from.

#ifndef CONFIG_H
#define CONFIG_H

#define RVF_ASSESS_LL 0                // Whether to assess the log-likelihood (1) or perform fitting (0).
#define RVF_ASSESS_LL_NPART 25         // Number of particles to use to calculate log-likleihood.
#define RVF_NCHAINS 1                  // Define the total number of independent MCMC chains to execute.
#define RVF_NPARTICLES_EXPLORE 20      // The number of particles for the exploration phase.
#define RVF_NPARTICLES 500             // The number of particles to simulate given a single parameter set in fitting.
#define RVF_NTHREAD_PARTICLES 12       // The number of threads to simulate in parallel per chain.
#define RVF_NMCMC_EXPLORE 50000        // Define the exploration phase for the MCMC.
#define RVF_NMCMC 150000               // Maximum number of MCMC iterations to complete after the exploration phase.
#define RVF_RUN_EXTRA 0                // Run the remainder of the time steps after fitting.
#define RVF_UPDATE_FREQ 25             // Frequency to output MCMC information to console and save chains.
#define RVF_MAX_BUFFER 5 * 1024 * 1024 // Maximum number of characters allowed in any file buffer.
#define RVF_DEBUG_COV 0                // Whether or not to give debug information for the empirical covariance matrix.
#define RVF_NROLLING 25000             // How many samples to use in rolling mean and covariance matrix.
#define RVF_OMP_CHUNK 1                // Chunk-size in parallel for loops.

// File directories for input and output files.
#define RVF_IDIR "in/"                 // Relative path (from executable) to the main input folder.
#define RVF_ODIR "out/"                // Relative path (from executable) to the main output folder.
#define RVF_DIRSUFFIX "trajectory_00/waiting_time_03/"  // Suffix to add to the input and output directories.
#define RVF_APPEND 0                   // Whether or not to append to existing model fit (1) or not (0).

#endif