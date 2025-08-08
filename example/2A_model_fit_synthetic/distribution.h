// Distribution.h: defines classes of a parameter distributions allowing different distributions
// to be combined into an array of the base class Distribution.
#include <string>        // String standard library.
#include "gsl/gsl_rng.h" // Defines random number generator.

#ifndef DISTRIBUTION_H
#define DISTRIBUTION_H

// Base class of a parameter distribution.
class Distribution
{
public:
    std::string par_name;               // Name of the parameter being inferred;
    virtual double Lpdf(double x) = 0;  // Virtual function to evaluate the log-probability.
                                        // density function of derived classes.
    virtual bool IsValid(double x) = 0; // Virtual function to check the validity of a parameter.
    virtual double Sample() = 0;        // Virtual function to sample from the dsitribution.
    std::string GetInfo();              // Get information of the inferred parameter as a string.
    Distribution();                     // Constructor.
    virtual ~Distribution();            // Deconstructor.

protected:
    std::string dist_name; // Name of the distribution.
    int n_dist_pars;       // Number of parameters in the distribution.
    double *dist_pars;     // Parameter values of the prior.
    gsl_rng *rng;          // Random number generator to sample from the prior.
};

// Class of an inferred parameter with a beta prior.
class Beta : public Distribution
{
public:
    // Evaluates log probability of beta distribution.
    double Lpdf(double x);

    // Check the validity of the parameter at a given iteration in the chain.
    bool IsValid(double x);

    // Samples a value from a beta distribution.
    double Sample();

    // Constructor for an inferred parameter with beta prior (a, b).
    Beta(std::string in_par_name, double in_a, double in_b);
};

// Class of an inferred parameter with a right-truncated beta prior.
class RightTruncBeta : public Distribution
{
public:
    // Evaluates log probability of beta distribution.
    double Lpdf(double x);

    // Check the validity of the parameter at a given iteration in the chain.
    bool IsValid(double x);

    // Samples a value from a beta distribution.
    double Sample();

    // Constructor for an inferred parameter with beta prior (a, b) and upper limit max.
    RightTruncBeta(std::string in_par_name, double in_a, double in_b, double in_max);
};

// Class of an inferred parameter with an exponential prior.
class Exponential : public Distribution
{
public:
    // Evaluates log probability of an exponential distribution.
    double Lpdf(double x);

    // Check the validity of the parameter at a given iteration in the chain.
    bool IsValid(double x);

    // Samples a value from an exponential distribution.
    double Sample();

    // Constructor for an inferred parameter with exponential prior (mu).
    Exponential(std::string in_par_name, double in_mu);
};

// Class of an inferred parameter with an uniform prior.
class Uniform : public Distribution
{
public:
    // Evaluate the log pdf of a uniform distribution.
    double Lpdf(double x);

    // Check the validity of the parameter at a given iteration in the chain.
    bool IsValid(double x);

    // Samples a value from a uniform distribution.
    double Sample();

    // Constructor of an inferred parameter with a uniform prior.
    Uniform(std::string in_par_name, double in_a, double in_b);
};

// Class of an inferrer parameter with a normal prior.
class Normal : public Distribution
{
public:
    // Evaluates the log probability of a normal distribution.
    double Lpdf(double x);

    // Check the validity of the parameter at a given iteration in the chain.
    bool IsValid(double x);

    // Samples a value from a normal distribution.
    double Sample();

    // Constructor for an inferred parameter with a normal distribution.
    Normal(std::string in_par_name, double in_mu, double in_sd);
};

// Class of an inferrer parameter with a left-truncated normal prior.
class LeftTruncNorm : public Distribution
{
public:
    // Evaluates the log probability of a left-truncated normal distribution.
    double Lpdf(double x);

    // Check the validity of the parameter at a given iteration in the chain.
    bool IsValid(double x);

    // Samples a value from a left-truncated normal distribution.
    double Sample();

    // Constructor for an inferred parameter with a left-truncated normal distribution.
    LeftTruncNorm(std::string in_par_name, double in_mu, double in_sd, double in_a);
};

// Class of an inferrer parameter with a right-truncated normal prior.
class RightTruncNorm : public Distribution
{
public:
    // Evaluates the log probability of a right-truncated normal distribution.
    double Lpdf(double x);

    // Check the validity of the parameter at a given iteration in the chain.
    bool IsValid(double x);

    // Samples a value from a right-truncated normal distribution.
    double Sample();

    // Constructor for an inferred parameter with a right-truncated normal distribution.
    RightTruncNorm(std::string in_par_name, double in_mu, double in_sd, double in_b);
};

// Class of an inferrer parameter with a truncated normal prior.
class TruncNorm : public Distribution
{
public:
    // Evaluates the log probability of a truncated normal distribution.
    double Lpdf(double x);

    // Check the validity of the parameter at a given iteration in the chain.
    bool IsValid(double x);

    // Samples a value from a truncated normal distribution.
    double Sample();

    // Constructor for an inferred parameter with a left-truncated normal distribution
    TruncNorm(std::string in_par_name, double in_mu, double in_sd, double in_a, double in_b);
};

#endif