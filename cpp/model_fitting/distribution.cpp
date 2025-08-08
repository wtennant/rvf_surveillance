// distribution.cpp: Defines class constructors and member functions of
// different statistical distributions.
#include <chrono>            // Generate random number seed.
#include "math.h"            // Mathematical functions.
#include "config.h"          // Configuration for the length of chains.
#include "gsl/gsl_randist.h" // Probability density functions.
#include "gsl/gsl_cdf.h"     // Cumulative density functions.
#include "distribution.h"    // Class defining parameters to be inferred.

// Constructor of the base class Distribution.
Distribution::Distribution()
{
    // Set up a random number generator used to sample from the dist.
    rng = gsl_rng_alloc(gsl_rng_mt19937);
    unsigned long seed = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
    gsl_rng_set(rng, seed);
}

// Default deconstructor of the base class Distribution.
Distribution::~Distribution()
{
    // Free up chain of accepted parameters, parameters for the dists
    // and the random number generator.
    delete[] dist_pars;
    gsl_rng_free(rng);
}

// Function to get information on the inferred parameter as a string.
// This is used to output information on the dists.
std::string Distribution::GetInfo()
{
    // Get the parameters as a string, separated by '-'.
    std::string str_dist_pars = "";
    for (int i = 0; i < n_dist_pars; ++i)
    {
        str_dist_pars += (i != 0 ? "-" : "") + std::to_string(dist_pars[i]);
    }

    // Output the concatenation of parameter name, dist distribution name
    // and parameter values used for the dist.
    return par_name + "," + dist_name + "," + str_dist_pars;
}

// Function to evaluates log probability of beta distribution.
double Beta::Lpdf(double x)
{
    if (IsValid(x))
    {
        return log(gsl_ran_beta_pdf(x, dist_pars[0], dist_pars[1]));
    }
    else
    {
        return -1.0e10;
    }
}

// Is the parameter at the given iteration in the chain valid?
bool Beta::IsValid(double x)
{
    return ((x >= 0.0) && (x <= 1.0)) ? true : false;
}

// Sampling from the Beta distribution.
double Beta::Sample()
{
    return gsl_ran_beta(rng, dist_pars[0], dist_pars[1]);
}

// Constructor for the derived class Beta.
Beta::Beta(std::string in_par_name, double in_a, double in_b)
{
    // Define the number of parameters in the dist.
    n_dist_pars = 2;

    // Set up the parameters of the beta dist distribution.
    dist_pars = new double[n_dist_pars]{in_a, in_b};

    // Set up the parameter and dist distribution name.
    par_name = in_par_name;
    dist_name = "beta";
}

// Function to evaluates log probability of beta distribution.
double RightTruncBeta::Lpdf(double x)
{
    if (IsValid(x))
    {
        return log(gsl_ran_beta_pdf(x, dist_pars[0], dist_pars[1])) -
               log(gsl_cdf_beta_P(dist_pars[2], dist_pars[0], dist_pars[1]));
    }
    else
    {
        return -1.0e10;
    }
}

// Is the parameter at the given iteration in the chain valid?
bool RightTruncBeta::IsValid(double x)
{
    return ((x >= 0.0) && (x <= dist_pars[2])) ? true : false;
}

// Sampling from the right-truncated Beta distribution.
double RightTruncBeta::Sample()
{
    // Setup the sample variable.
    double x;

    // Keep sampling until the value is within the appropriate bounds.
    do
    {
        x = gsl_ran_beta(rng, dist_pars[0], dist_pars[1]);
    } while (x > dist_pars[2]);

    // Return the appropriate value.
    return x;
}

// Constructor for the derived class RightTruncBeta.
RightTruncBeta::RightTruncBeta(std::string in_par_name, double in_a, double in_b, double in_max)
{
    // Define the number of parameters in the dist.
    n_dist_pars = 3;

    // Set up the parameters of the beta dist distribution.
    dist_pars = new double[n_dist_pars]{in_a, in_b, in_max};

    // Set up the parameter and dist distribution name.
    par_name = in_par_name;
    dist_name = "rtbeta";
}

// Function to evaluates log probability of an exponential distribution.
double Exponential::Lpdf(double x)
{
    if (IsValid(x))
    {
        return log(gsl_ran_exponential_pdf(x, dist_pars[0]));
    }
    else
    {
        return -1.0e10;
    }
}

// Is the parameter at the given iteration in the chain valid?
bool Exponential::IsValid(double x)
{
    return (x > 0.0) ? true : false;
}

// Sampling from the exponential distribution.
double Exponential::Sample()
{
    return gsl_ran_exponential(rng, dist_pars[0]);
}

// Constructor for the derived class Exponential.
Exponential::Exponential(std::string in_par_name, double in_mu)
{
    // Define the number of parameters in the dist.
    n_dist_pars = 1;

    // Set up the parameters of the beta dist distribution.
    dist_pars = new double[n_dist_pars]{in_mu};

    // Set up the parameter and dist distribution name.
    par_name = in_par_name;
    dist_name = "exponential";
}

// Function to evaluate the log probability density function of a uniform
// distribution at a given value in the chain of inferred parameter values.
double Uniform::Lpdf(double x)
{
    if (IsValid(x))
    {
        return log(gsl_ran_flat_pdf(x, dist_pars[0], dist_pars[1]));
    }
    else
    {
        return -1.0e10;
    }
}

// Is the parameter at the given iteration in the chain valid?
bool Uniform::IsValid(double x)
{
    return ((x > dist_pars[0]) && (x < dist_pars[1])) ? true : false;
}

// Constructor of an inferred parameter with a uniform dist.
Uniform::Uniform(std::string in_par_name, double in_a, double in_b)
{
    // Define the number of parameters in the dist.
    n_dist_pars = 2;

    // Set up the paramters of a uniform distribution.
    dist_pars = new double[n_dist_pars]{in_a, in_b};

    // Set up the parameter and dist distribution name.
    par_name = in_par_name;
    dist_name = "uniform";
}

// Sampling from the uniform distribution.
double Uniform::Sample()
{
    return gsl_ran_flat(rng, dist_pars[0], dist_pars[1]);
}

// Function to evaluate the log-probability density function
// of the normal distribution.
double Normal::Lpdf(double x)
{
    return log(gsl_ran_gaussian_pdf(x - dist_pars[0], dist_pars[1]));
}

// Is the parameter at the given iteration in the chain valid?
bool Normal::IsValid(double x)
{
    return x ? true : true;
}

// Function to sample from a normal distribution.
double Normal::Sample()
{
    // Declare the value to be sampled.
    double x;

    // Sample from a Gaussian
    x = dist_pars[0] + gsl_ran_gaussian(rng, dist_pars[1]);

    // Return the sampled value of the normal.
    return x;
}

// Constructor of the normal distribution.
Normal::Normal(std::string in_par_name, double in_mu, double in_sd)
{
    // Define the number of parameters in the dist.
    n_dist_pars = 2;

    // Set up the parameters of the dists
    dist_pars = new double[n_dist_pars]{in_mu, in_sd};

    // Set up the parameter and dist distribution name.
    par_name = in_par_name;
    dist_name = "norm";
}

// Function to evaluate the log-probability density function
// of the left-truncated normal distribution.
double LeftTruncNorm::Lpdf(double x)
{
    if (IsValid(x))
    {
        return log(gsl_ran_gaussian_pdf(x - dist_pars[0], dist_pars[1])) -
               log(1.0 - gsl_cdf_gaussian_P(dist_pars[2] - dist_pars[0], dist_pars[1]));
    }
    else
    {
        return -1.0e10;
    }
}

// Is the parameter at the given iteration in the chain valid?
bool LeftTruncNorm::IsValid(double x)
{
    return (x >= dist_pars[2]) ? true : false;
}

// Function to sample from a truncated normal distribution.
double LeftTruncNorm::Sample()
{
    // Declare the value to be sampled.
    double x;

    // Take the naive strategy of continuously sampling from a Gaussian
    // until inside the bounds.
    do
    {
        x = dist_pars[0] + gsl_ran_gaussian(rng, dist_pars[1]);
    } while (x < dist_pars[2]);

    // Return the sampled value of the truncated normal.
    return x;
}

// Constructor of the left-truncated normal distribution.
LeftTruncNorm::LeftTruncNorm(std::string in_par_name, double in_mu, double in_sd, double in_a)
{
    // Define the number of parameters in the dist.
    n_dist_pars = 3;

    // Set up the parameters of the dists
    dist_pars = new double[n_dist_pars]{in_mu, in_sd, in_a};

    // Set up the parameter and dist distribution name.
    par_name = in_par_name;
    dist_name = "ltnorm";
}

// Function to evaluate the log-probability density function
// of the right-truncated normal distribution.
double RightTruncNorm::Lpdf(double x)
{
    if (IsValid(x))
    {
        return log(gsl_ran_gaussian_pdf(x - dist_pars[0], dist_pars[1])) -
               log(gsl_cdf_gaussian_P(dist_pars[2] - dist_pars[0], dist_pars[1]));
    }
    else
    {
        return -1.0e10;
    }
}

// Is the parameter at the given iteration in the chain valid?
bool RightTruncNorm::IsValid(double x)
{
    return (x < dist_pars[2]) ? true : false;
}

// Function to sample from a truncated normal distribution.
double RightTruncNorm::Sample()
{
    // Declare the value to be sampled.
    double x;

    // Take the naive strategy of continuously sampling from a Gaussian
    // until inside the bounds.
    do
    {
        x = dist_pars[0] + gsl_ran_gaussian(rng, dist_pars[1]);
    } while (x > dist_pars[2]);

    // Return the sampled value of the truncated normal.
    return x;
}

// Constructor of the right-truncated normal distribution.
RightTruncNorm::RightTruncNorm(std::string in_par_name, double in_mu, double in_sd, double in_b)
{
    // Define the number of parameters in the dist.
    n_dist_pars = 3;

    // Set up the parameters of the dists
    dist_pars = new double[n_dist_pars]{in_mu, in_sd, in_b};

    // Set up the parameter and dist distribution name.
    par_name = in_par_name;
    dist_name = "rtnorm";
}

// Function to evaluate the log-probability density function
// of the truncated normal distribution.
double TruncNorm::Lpdf(double x)
{
    if (IsValid(x))
    {
        return log(gsl_ran_gaussian_pdf(x - dist_pars[0], dist_pars[1])) -
               log(gsl_cdf_gaussian_P(dist_pars[3] - dist_pars[0], dist_pars[1]) -
                   gsl_cdf_gaussian_P(dist_pars[2] - dist_pars[0], dist_pars[1]));
    }
    else
    {
        return -1.0e10;
    }
}

// Is the parameter at the given iteration in the chain valid?
bool TruncNorm::IsValid(double x)
{
    return ((x < dist_pars[3]) && (x > dist_pars[2])) ? true : false;
}

// Function to sample from a truncated normal distribution.
double TruncNorm::Sample()
{
    // Declare the value to be sampled.
    double x;

    // Take the naive strategy of continuously sampling from a Gaussian
    // until inside the bounds.
    do
    {
        x = dist_pars[0] + gsl_ran_gaussian(rng, dist_pars[1]);
    } while ((x < dist_pars[2]) || (x > dist_pars[3]));

    // Return the sampled value of the truncated normal.
    return x;
}

// Constructor of the truncated normal distribution.
TruncNorm::TruncNorm(std::string in_par_name, double in_mu, double in_sd, double in_a, double in_b)
{
    // Define the number of parameters in the dist.
    n_dist_pars = 4;

    // Set up the parameters of the dists
    dist_pars = new double[n_dist_pars]{in_mu, in_sd, in_a, in_b};

    // Set up the parameter and dist distribution name.
    par_name = in_par_name;
    dist_name = "tnorm";
}