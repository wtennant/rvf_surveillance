// data.cpp: Contains the constructor and destructor of the data classes.
#include <fstream>  // For reading in the data from file.
#include <iostream> // Input-output to console.
#include "config.h" // Configuration for the RVF model.
#include "data.h"   // Definition of the data classes.

// Function to read in the NDVI data.
void Ndvi::ReadNDVI(Parameters *pars, std::string in_dir)
{
    // Create a file stream.
    std::fstream file;

    // Open the file to read in.
    std::string in_file_path = in_dir + "ndvi.csv";
    file.open(in_file_path, std::fstream::in);

    // Check that the file opened.
    if (file.is_open())
    {
        // Define the contents of a line.
        std::string line;

        // Throw away the first line of the data (the header).
        getline(file, line);

        // Get the number of lines in the file.
        int n_lines = 0;
        while (getline(file, line))
        {
            ++n_lines;
        }

        // Set the length of the simulation.
        // There are n_island times as many lines as simulation steps.
        pars->n_steps = n_lines / n_series;

        // For each island, allocate space to store the data based on the number
        // of lines in the file. The data is in months, so multiply by four to
        // get the data in weeks.
        for (int i = 0; i < n_series; ++i)
        {
            ndvi[i] = new double[pars->n_steps];
        }

        // Reset the position of the file stream to the first line.
        file.clear();
        file.seekg(0, std::ios::beg);

        // Throw away the first line of the data (the header) again.
        getline(file, line);

        // Keep track of the number of entries scanned, and the
        // number of entries read in to the data.
        int entries = 0;
        int *read_entries = new int[n_series]{0};

        // Define the number of columns in the data.
        int n_cols = 6;

        // Define the separator of entries.
        char sep = ',';

        // Variable to keep track of the island ID number.
        int island_id = 0;

        // For each line, extract the final entry in the data.
        // The final entry is the NDVI data.
        while (getline(file, line, sep))
        {
            // Increase the counter for the number of entries that have been read.
            ++entries;

            // If this value is divisible by four, then the current line contains
            // the ndvi data.
            // On the first pass, record the month and year that the NDVI data
            // starts at.
            if (entries % n_cols == 0)
            {
                // Write the entry to the NDVI time-series for each
                // epidemiological week.
                ndvi[island_id][read_entries[island_id]] = std::stod(line);

                // Increase the number of entries that have been read.
                ++read_entries[island_id];
            }
            else if (entries == 4)
            {
                // Get the starting month of the data.
                start_month = std::stoi(line);
            }
            else if (entries == 5)
            {
                // Get the starting year of the data.
                start_year = std::stoi(line);
            }
            else if ((entries - 1) % n_cols == 0)
            {
                // Get the island ID number for the row.
                island_id = std::stoi(line);
            }

            // Define the next separator character.
            // If about to read the final entry of a line, change the separator
            // to a new line.
            sep = (entries + 1) % n_cols == 0 ? '\n' : ',';
        }

        // Free the read-entries array.
        delete[] read_entries;

        // Close the file.
        file.close();
    }
    else
    {
        // Write an error messsage and terminate the execution of the program.
        std::cout << "Error: NDVI file (" << in_file_path << ") could not be read." << std::endl;
        exit(1);
    }
}

// Function to read in the minimum NDVI data.
void Ndvi::ReadMinNDVI(std::string in_dir)
{
    // Create a file stream.
    std::fstream file;

    // Open the file to read in.
    std::string in_file_path = in_dir + "min_ndvi.csv";
    file.open(in_file_path, std::fstream::in);

    // Check that the file opened.
    if (file.is_open())
    {
        // Define the contents of a line.
        std::string line;

        // Throw away the first line of the data (the header) again.
        getline(file, line);

        // Keep track of the number of entries scanned, and the
        // number of entries read in to the data.
        int entries = 0;

        // Define the number of columns in the data.
        int n_cols = 6;

        // Define the separator of entries.
        char sep = ',';

        // Variable to keep track of the island ID number.
        int island_id = 0;

        // For each line, extract the final entry in the data.
        // The final entry is the NDVI data.
        while (getline(file, line, sep))
        {
            // Increase the counter for the number of entries that have been read.
            ++entries;

            // If this value is divisible by four, then the current line contains
            // the ndvi data.
            // On the first pass, record the month and year that the NDVI data
            // starts at.
            if (entries % n_cols == 0)
            {
                // Write the minimum NDVI value from the data.
                min_ndvi[island_id] = std::stod(line);
            }
            else if (entries == 4)
            {
                // Get the starting month of the data.
                start_month = std::stoi(line);
            }
            else if (entries == 5)
            {
                // Get the starting year of the data.
                start_year = std::stoi(line);
            }
            else if ((entries - 1) % n_cols == 0)
            {
                // Get the island ID number for the row.
                island_id = std::stoi(line);
            }

            // Define the next separator character.
            // If about to read the final entry of a line, change the separator
            // to a new line.
            sep = (entries + 1) % n_cols == 0 ? '\n' : ',';
        }

        // Close the file.
        file.close();
    }
    else
    {
        // Write an error messsage and terminate the execution of the program.
        std::cout << "Error: Minimum NDVI file (" << in_file_path << ") could not be read." << std::endl;
        exit(1);
    }
}

// Constructor for the seroprevalence class.
Ndvi::Ndvi(Parameters *pars, std::string in_dir)
{
    // Set up the number of time series in the NDVI data.
    n_series = pars->n_island;

    // Set up space to store the NDVI data for each island.
    ndvi = new double *[n_series];

    // Set up space to store the minimum NDVI for each island.
    min_ndvi = new double[n_series];

    //... and initialise.
    ReadMinNDVI(in_dir);

    // Set up space to store the NDVI data and read in the NDVI data.
    // Also set the length of the simulation.
    ReadNDVI(pars, in_dir);
}

// Deconstructor for the seroprevalence class.
Ndvi::~Ndvi()
{
    // De-allocate space for the NDVI date.
    for (int i = 0; i < n_series; ++i)
    {
        delete[] ndvi[i];
    }
    delete[] min_ndvi;
    delete[] ndvi;
}

// Constructor for the data class.
Data::Data(Parameters *pars, std::string in_dir)
{
    // First read in the NDVI information.
    ndvi = new Ndvi(pars, in_dir);
}

// Deconstructor for the Data class.
Data::~Data()
{
    delete ndvi;
}