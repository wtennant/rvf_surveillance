// data.h: Defines the Seroprev and Data classes. These class contains the data
// needed to run and fit the RVF simulation model.
#include "parameters.h" // Definition of the Parameter class.

#ifndef DATA_H
#define DATA_H

class Ndvi
{
public:
    double start_month;     // Starting month of the NDVI data.
    double start_year;      // Starting year of the NDVI data.
    double **ndvi;          // Time-series of the NDVI data.
    double *min_ndvi;       // Get the minimum NDVI on each island.
    Ndvi(Parameters *pars); // Constructor for the Ndvi class.
    ~Ndvi();                // Deconstructor.
private:
    int n_series;                    // Number of time series of NDVI data.
    void ReadNDVI(Parameters *pars); // Function to read and store the NDVI data.
                                     // Also sets the simulation length.
};

class Seroprev
{
public:
    // Raw data as read in directly from the file.
    int *age_group;      // Age group of the animals, -1 indicates
                         // that the data was not age-stratified.
    int *epi_year_start; // Epidemiological year the data is collected from.
    int *epi_month;      // Epidemiological month the data is collected from.
    int *n_tested;       // Number of animals tested.
    int *n_positive;     // Number of animals tested which were positive.
    int *island_id;      // ID number of the island the data entries are from.
    int n_obs;           // The number of oibservations in the data.

    // Processed data for ease of comparison against simulations.
    int *sim_age_min; // Minimum simulation age group.
    int *sim_age_max; // Maximum (inclusive) simulation age group.
    int *sim_t_start; // First corresponding simulation time.
    int *sim_t_end;   // Final (inclusive) corresponding simulation time.

    Seroprev(Parameters *pars, Ndvi *ndvi); // Default constructor of the class.
    ~Seroprev();                            // Default destructor of the class.
private:
    void ReadSeroprev();                                  // Function to read and store the
                                                          // seroprevalence data.
    void PreprocessRawData(Parameters *pars, Ndvi *ndvi); // Process raw input data to determine
                                                          // corresponding simulation information.
};

class Data
{
public:
    Ndvi *ndvi;             // NDVI data.
    Seroprev *sero;         // Seroprevalence data.
    Data(Parameters *pars); // Constructor.
    ~Data();                // Default destructor of the class.
private:
};

#endif