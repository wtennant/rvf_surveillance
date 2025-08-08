// data.cpp: Contains the constructor and destructor of the data classes.
#include <fstream>  // For reading in the data from file.
#include <iostream> // Input-output to console.
#include "config.h" // Configuration for the RVF model.
#include "data.h"   // Definition of the data classes.

// Function to read in the NDVI data.
void Ndvi::ReadNDVI(Parameters *pars)
{
    // Create a file stream.
    std::fstream file;

    // Open the file to read in.
    std::string in_file_path = static_cast<std::string>(RVF_IDIR) + static_cast<std::string>(RVF_DIRSUFFIX) + "ndvi.csv";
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

                // Store the minimum NDVI value if necessary.
                if (ndvi[island_id][read_entries[island_id]] < min_ndvi[island_id])
                {
                    min_ndvi[island_id] = ndvi[island_id][read_entries[island_id]];
                }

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

// Function to read in the seroprevalence data.
void Seroprev::ReadSeroprev()
{
    // Create a file stream.
    std::fstream file;

    // Open the file to read in.
    file.open(static_cast<std::string>(RVF_IDIR) + static_cast<std::string>(RVF_DIRSUFFIX) + "seroprev.csv",
              std::fstream::in);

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

        // Allocate space to store the data based on the number of lines in the file.
        age_group = new int[n_lines];
        epi_year_start = new int[n_lines];
        n_tested = new int[n_lines];
        n_positive = new int[n_lines];
        island_id = new int[n_lines];
        epi_month = new int[n_lines];
        n_obs = n_lines;

        // Reset the position of the file stream to the first line.
        file.clear();
        file.seekg(0, std::ios::beg);

        // Throw away the first line of the data (the header) again.
        getline(file, line);

        // Define the entry number and line number.
        int entry = 0, i_line = 0;

        // Define the number of columns in the data.
        int n_cols = 7;

        // Define the separator of entries.
        char sep = ',';

        // For each line, extract the final entry in the data.
        // The final entry is the NDVI data.
        while (getline(file, line, sep))
        {
            // Store the data depending on the column that is currently being read.
            if (entry % n_cols == 0) // First column of the data.
            {
                island_id[i_line] = std::stoi(line);
            }
            else if (entry % n_cols == 1) // Second column of the data.
            {
                n_positive[i_line] = std::stoi(line);
            }
            else if (entry % n_cols == 2) // Third column of the data.
            {
                n_tested[i_line] = std::stoi(line);
            }
            else if (entry % n_cols == 3) // Fourth column of the data.
            {
                age_group[i_line] = std::stoi(line);
            }
            else if (entry % n_cols == 4) // Fifth column of the data.
            {
                epi_year_start[i_line] = std::stoi(line);
            }
            else if (entry % n_cols == 6) // Seventh column.
            {
                epi_month[i_line] = std::stoi(line);
            }

            // Define the next separator character.
            // If about to read the final entry of a line, change the separator
            // to a new line.
            sep = (entry + 2) % n_cols == 0 ? '\n' : ',';

            // Increase the line counter if on the final entry of the line.
            i_line = (entry + 1) % n_cols == 0 ? i_line + 1 : i_line;

            // Move on to the next entry.
            ++entry;
        }

        // Close the file.
        file.close();
    }
    else
    {
        // Write an error messsage and terminate the execution of the program.
        std::cout << "Error: seroprevalence data file could not be read." << std::endl;
        exit(1);
    }
}

// Take the raw data and store information that can be used directly
// in the simulation to avoid repeated re-calculations later.
void Seroprev::PreprocessRawData(Parameters *pars, Ndvi *ndvi)
{
    // For each observation point, we need to calculate the corresponding
    // age groups and time points as they appear in the simulation.
    for (int i_obs = 0; i_obs < n_obs; ++i_obs)
    {
        // Calculate the minimum and maximum age for which the seroprevalence
        // needs to be computed given the current data entry.
        // If the age_group entry is -1, all simulation ages need to be aggregated.
        // If the age_group entry is -2, then all except the first should be used.
        // If the age_group entry is -3, then this corresponds only to the first age group.
        // Else, just use the raw data age group.
        if (age_group[i_obs] == -1)
        {
            sim_age_min[i_obs] = 0;
            sim_age_max[i_obs] = pars->n_age - 1;
        }
        else if (age_group[i_obs] == -2)
        {
            sim_age_min[i_obs] = 1;
            sim_age_max[i_obs] = pars->n_age - 1;
        }
        else if (age_group[i_obs] == -3)
        {
            sim_age_min[i_obs] = 0;
            sim_age_max[i_obs] = 0;
        }
        else if (age_group[i_obs] == 0)
        {
            std::cout << "Error: age-group zero in serological data cannot be handled.\nTerminating the programme..." << std::endl;
            exit(3);
        }
        else
        {
            sim_age_min[i_obs] = age_group[i_obs] - 1;
            sim_age_max[i_obs] = age_group[i_obs] - 1;
        }

        // Check first if the data is aggregated by year.
        if (epi_month[i_obs] == 13)
        {
            // If aggregated by year, the final simulation time is the start of the following epi-year.
            // Epidemiological years begin in July.
            sim_t_start[i_obs] = (epi_year_start[i_obs] - ndvi->start_year) * 12 - ndvi->start_month + 7;
            sim_t_end[i_obs] = (epi_year_start[i_obs] - ndvi->start_year + 1) * 12 - ndvi->start_month + 7;

            // There are four epidemiological weeks per epimidemiological month.
            sim_t_start[i_obs] *= 4;
            sim_t_end[i_obs] *= 4;

            // The final time is inclusive.
            sim_t_end[i_obs] -= 1;
        }
        else
        {
            // If not aggregated by year, then the final simulation time is the start of the following epi-month.
            sim_t_start[i_obs] = (epi_year_start[i_obs] - ndvi->start_year) * 12 - ndvi->start_month + 7;
            sim_t_start[i_obs] += epi_month[i_obs] - 1;
            sim_t_end[i_obs] = (epi_year_start[i_obs] - ndvi->start_year) * 12 - ndvi->start_month + 7;
            sim_t_end[i_obs] += epi_month[i_obs];

            // There are four epidemiological weeks per epimidemiological month.
            sim_t_start[i_obs] *= 4;
            sim_t_end[i_obs] *= 4;

            // The final time is inclusive.
            sim_t_end[i_obs] -= 1;
        }
    }
}

// Constructor for the seroprevalence class.
Ndvi::Ndvi(Parameters *pars)
{
    // Set up the number of time series in the NDVI data.
    n_series = pars->n_island;

    // Set up space to store the NDVI data for each island.
    ndvi = new double *[n_series];

    // Set up space to store the minimum NDVI for each island.
    min_ndvi = new double[n_series];

    //... and initialise.
    for (int i = 0; i < n_series; ++i)
    {
        min_ndvi[i] = 1.5;
    }

    // Set up space to store the NDVI data and read in the NDVI data.
    // Also set the length of the simulation.
    ReadNDVI(pars);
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

// Constructor for the seroprevalence class.
Seroprev::Seroprev(Parameters *pars, Ndvi *ndvi)
{
    // Allocate, read and store the seroprevalence data.
    ReadSeroprev();

    // Allocate space for processed information.
    sim_age_min = new int[n_obs];
    sim_age_max = new int[n_obs];
    sim_t_start = new int[n_obs];
    sim_t_end = new int[n_obs];

    // Process age information and time windows.
    PreprocessRawData(pars, ndvi);
}

// Deconstructor for the seroprevalence class.
Seroprev::~Seroprev()
{
    // De-allocate space for the seroprevalence data.
    delete[] epi_month;
    delete[] island_id;
    delete[] n_positive;
    delete[] n_tested;
    delete[] epi_year_start;
    delete[] age_group;
    delete[] sim_age_min;
    delete[] sim_age_max;
    delete[] sim_t_start;
    delete[] sim_t_end;
}

// Constructor for the data class.
Data::Data(Parameters *pars)
{
    // First read in the NDVI information.
    ndvi = new Ndvi(pars);

    // Next, read in and process the observed
    // data. We require some information from NDVI
    // as well as this acts as a reference point for
    // when simulations begin.
    sero = new Seroprev(pars, ndvi);
}

// Deconstructor for the Data class.
Data::~Data()
{
    delete sero;
    delete ndvi;
}