// MCMC.h: Defines the class MCMC used to define priors, likelihood and
// store parameters to infer using an adaptive Metropolis-Hastings algorithm.
#include "gsl/gsl_matrix.h" // Definition of matrices in GSLibrary.
#include "data.h"           // Definition of data classes.
#include "particle.h"       // Definition of the particle filter class.
#include "simulation.h"     // Definition of simulation class.
#include "distribution.h"   // Definition of distribution class.

#ifndef MCMC_H
#define MCMC_H

class Mcmc
{
public:
    Mcmc(Distribution **in_priors, int *in_block_design, int in_n_pars, int in_max_iter, // Constructor.
         int id, bool explore = false, double in_prob_prior = 0.05);
    ~Mcmc(); // Default deconstructor.

    // Run the MCMC algorithm with the given data, model parameters and simulation.
    void Run(Data *data, Parameters *pars, Particle *particle, Simulation *sim, bool record_sim = true);

    // Compute the log-likelihood for the input set of parameters multiple times and write to file.
    void AssessLogLikelihood(Data *data, Parameters *pars, Particle *particle, Simulation *sim);

    // Set the initial parameters in the MCMC chain.
    void SetInitialChain(double *sample);

    // Extract the final parameter values in the chain.
    void GetFinalChain(double *sample);

private:
    // ID number of the Markov chain.
    int id;

    // Number of parameters to infer.
    int n_pars;

    // The initial and maximum number of iterations to store in the chain.
    int init_iter;
    int max_iter;

    // Integer for the number of blocks in block-wise proposals.
    // This will be initialised on construction of the class.
    int n_blocks;

    // The block design matrix describing what parameters belong to which block.
    int *block_design;

    // The size of each block.
    int *block_size;

    // The index of each parameter on their respective block.
    int *block_idx;

    // Address of the prior parameter distributions.
    Distribution **priors;

    // The Markov chains of each parameter to be inferred.
    double **chains;

    // The accepted log-likelihood of the data given the simulation at each step in the chain.
    double *log_likelihood;

    // The chain of whether parameters were accepted or not.
    bool *accepted_chain;

    // The proposal equivalents for parameter chains and log-likelihood.
    double **proposal_chains;
    double *proposal_log_likelihood;

    // Delcare a random number generator.
    gsl_rng *rng;

    // Rolling summary statistics for each parameter block.
    int *rolling_accepted;            // Rolling number of acceptances for each block.
    double *mean;                     // Mean of each fitted parameter.
    gsl_vector **proposal;            // The independent proposed parameter set for each block.
    gsl_vector **zero_vec;            // A zero vector for each block.
    gsl_matrix **covariance;          // Covariance matrix on GSL to use for updating per block.
    gsl_matrix **rw_covariance;       // Covariance defining a small fixed random walk per block.
    gsl_matrix **proposal_covariance; // Covariance matrix on GSL used to propose new parameters per block.

    // Probability of proposing from the prior.
    double prob_prior;

    // Declare the file stream.
    std::fstream file_chains;   // File stream for chain output.
    std::fstream file_proposal; // File stream for proposal chain output.

    // Functions to carry out the MCMC.
    void ReadDataMCMC(std::string file_chains_path);                             // Read in the existing MCMC data for appending.
    void CheckDataPriorNameBlock(std::fstream &file, int n_cols, char sep);      // Checks that the chain file information matches the requested prior names and block design.
    void SetDataInitialStep(std::fstream &file);                                 // Function to set the initial step number of the MCMC based on previous data given in a filestream.
    void SetDataInitialLogLikelihood(std::fstream &file);                        // Function to copy across the final log-likelihood given in a filestream
                                                                                 // containing the chain information.
    void CopyDataChains(std::fstream &file, int n_cols, char sep);               // Function to copy across chain information from a filestream
                                                                                 // containing the chain information in the first column of a delimited file.
    void CopyDataAccepted(std::string proposal_file_path, int n_cols, char sep); // Function to copy across acceptance information from a filestream
                                                                                 // containing the proposal chain information.
    void CalculateRollingAccepted(int iter);                                     // Calculate the rolling number of acceptances for each block (full calculation).
    void CalculateRollingMeanCov(int iter);                                      // Calculate the rolling mean and covariance of the chains (full calculation).
    void UpdateMeanCov(int iter);                                                // Update the mean and covariance matrix of the chains.
    double ProposeAMH(int iter, int block_id);                                   // Function to propose new set of parameters using standard Adaptive Metropolis.
    void SetSimPars(int iter, int block_id, Parameters *pars);                   // Set the parameters of the simulation.
    void CopyParsToChains(int iter, int block_id, Parameters *pars);             // Inverse function of the SetSimPars. Copy parameters to Markov chains.
    bool IsProposalValid(int iter, int block_id);                                // Check the validity of proposed parameters.
    double EvaluatePriorRatio(int iter, int block_id);                           // Evaluate the priors at the current and previous
                                                                                 // parameters in the chain.
    void PrintProgress(int iter);                                                // Print progress of the MCMC to console.
    void WritePriors();                                                          // Output priors to file.
    void WriteChains(int iter, int block_id);                                    // Write output of the MCMC.
    void WriteProposal(int iter, int block_id);                                  // Write the proposed parameters of the MCMC.
};

#endif