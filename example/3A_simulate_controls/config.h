// config.h: Configures macros for directories to read files in from.

#ifndef CONFIG_H
#define CONFIG_H

#define RVF_NSAMPLES 500               // Define the total number of samples from the posterior to take.
#define RVF_NPARTICLES 1               // The number of particles to simulate given a single posterior sample.
#define RVF_NTHREAD_PARTICLES 1        // The number of threads to simulate in parallel per chain.
#define RVF_MAX_BUFFER 5 * 1024 * 1024 // Maximum number of characters allowed in any file buffer.
#define RVF_OMP_CHUNK 1                // Chunk-size in parallel for loops.

// File directories for input and output files.
#define RVF_IDIR "in/"                 // Relative path (from executable) to the main input folder.
#define RVF_ODIR "out/"                // Relative path (from executable) to the main output folder.

#endif