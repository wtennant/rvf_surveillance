// data.h: Defines the Seroprev and Data classes. These class contains the data
// needed to run and fit the RVF simulation model.
#include "parameters.h" // Definition of the Parameter class.

#ifndef DATA_H
#define DATA_H

class Ndvi
{
public:
    double start_month;                         // Starting month of the NDVI data.
    double start_year;                          // Starting year of the NDVI data.
    double **ndvi;                              // Time-series of the NDVI data.
    double *min_ndvi;                           // Get the minimum NDVI on each island.
    Ndvi(Parameters *pars, std::string in_dir); // Constructor for the Ndvi class.
    ~Ndvi();                                    // Deconstructor.
private:
    int n_series;                                           // Number of time series of NDVI data.
    void ReadNDVI(Parameters *pars, std::string in_dir);    // Function to read and store the NDVI data.
                                                            // Also sets the simulation length.
    void ReadMinNDVI(std::string in_dir);                   // Read in the minimum NDVI data that was used during model fitting.
};

class Data
{
public:
    Ndvi *ndvi;                                 // NDVI data.
    Data(Parameters *pars, std::string in_dir); // Constructor.
    ~Data();                                    // Default destructor of the class.
};

#endif