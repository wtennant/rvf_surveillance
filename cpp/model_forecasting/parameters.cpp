// parameters.cpp: Contains the constructor and destructor of the
// class, Parameters.
#include <fstream>      // File stream.
#include <iostream>     // Input-output stream.
#include "config.h"     // Output directory.
#include "parameters.h" // Definition of the Parameters class.

// Default constructor for the Parameters class.
Parameters::Parameters()
{
    // Number of possible infectious disease states.
    // Currently: S, E, I and R.
    n_inf_states = 4;

    // Number of possible vaccine states.
    n_vac_states = 3;

    // Number of livestock age-groups (grouped by year).
    // Note: Currently undefined behaviour if n_age is not equal to 10.
    n_age = 10;

    // Maximum age group which can be moved.
    n_age_move = 2;

    // Define the number of islands in the metapopulation model.
    n_island = 4;

    // Number of livestock in the population.
    n_pop = new double[n_island];
    n_pop[0] = 93616.0;  // Anjouan.
    n_pop[1] = 224353.0; // Grande Comore.
    n_pop[2] = 20052.0;  // Mayotte.
    n_pop[3] = 31872.0;  // Moheli.

    // Number of time steps to simulate (epi-weeks).
    n_steps = 576;

    // Default disease introduction rate into each island (per week).
    intro_rate = new double[n_island];
    intro_rate[0] = 1.0 / 48.0;
    intro_rate[1] = 1.0 / 48.0;
    intro_rate[2] = 1.0 / 48.0;
    intro_rate[3] = 1.0 / 48.0;

    // Proportion of animals that are immune at time zero on each island.
    p_immune_start = new double[n_island];
    p_immune_start[0] = 0.554; // 0.04;
    p_immune_start[1] = 0.568; // 0.39;
    p_immune_start[2] = 0.278; // 0.14;
    p_immune_start[3] = 0.341; // 0.45;

    // Scalars for how NDVI influences the force of infection (FoI).
    // FoI = 1 - exp(-exp(-rate*NDVI + constant)*I/N).
    trans_scale = new double[n_island];
    trans_scale[0] = -1.18;
    trans_scale[1] = -0.85;
    trans_scale[2] = -1.14;
    trans_scale[3] = -0.89;
    ndvi_rate = new double[n_island];
    ndvi_rate[0] = 8.5;
    ndvi_rate[1] = 8.5;
    ndvi_rate[2] = 8.5;
    ndvi_rate[3] = 8.5;

    // Declare space for each of the age-dependent parameters.
    // Proportion of the population in each age group.
    pop_structure = new double[n_age]{0.294, 0.206, 0.144, 0.101, 0.071,
                                      0.050, 0.035, 0.024, 0.017, 0.058};

    // Mortality rate for each age group.
    mortality = new double[n_age]{0.0088, 0.0088, 0.0088, 0.0088, 0.0088,
                                  0.0088, 0.0088, 0.0088, 0.0088, 0.0062};

    // Calculate the total population on each island eligible
    // for movement.
    double movement_prop = 0.0;
    for (int age = 0; age < n_age_move; ++age)
    {
        movement_prop += pop_structure[age];
    }

    // Declare space for the number of movements between islands.
    p_move = new double *[n_island];
    for (int i = 0; i < n_island; ++i)
    {
        p_move[i] = new double[n_island];
        for (int j = 0; j < n_island; ++j)
        {
            p_move[i][j] = 0.0;
        }
    }

    // Prior mode from expert elicitation.
    p_move[1][3] = 350.0 / 48.0 / n_pop[1] / movement_prop;
    p_move[1][0] = 50.0 / 48.0 / n_pop[1] / movement_prop;
    p_move[3][1] = 676.0 / 48.0 / n_pop[3] / movement_prop;
    p_move[3][0] = 50.0 / 48.0 / n_pop[3] / movement_prop;
    p_move[0][1] = 625.0 / 48.0 / n_pop[0] / movement_prop;
    p_move[0][2] = 1500.0 / 48.0 / n_pop[0] / movement_prop;
    p_move[0][3] = 409.0 / 48.0 / n_pop[0] / movement_prop;

    // Update the movement matrix to calculate the probability of not moving.
    UpdateNoMovement();

    // Overdispersion parameter only relevant for likelihood assessment.
    overdispersion = new double[n_island];
    for (int i = 0; i < n_island; ++i)
    {
        overdispersion[i] = 1.0;
    }

    // Control of disease transmission rates.
    control_trans = new double[n_island];
    for (int i = 0; i < n_island; ++i)
    {
        control_trans[i] = 0.0;
    }

    // Reduction to imports of each island.
    control_move = new double[n_island];
    for (int i = 0; i < n_island; ++i)
    {
        control_move[i] = 0.0;
    }

    // Probability of being vaccinated per week.
    control_vac_rate = new double[n_island];
    for (int i = 0; i < n_island; ++i)
    {
        control_vac_rate[i] = 0.0;
    }

    // Vaccine properties.
    control_vac_eff = 0.9;          // Vaccine efficacy.
    control_vac_dur = 3.0 * 48.0;   // Mean weeks of vaccine-induced protection.
}

// Default deconstructor for the Parameter class.
Parameters::~Parameters()
{
    // Free dynamically allocated memory.
    for (int i = 0; i < n_island; ++i)
    {
        delete[] p_move[i];
    }
    delete[] p_move;
    delete[] trans_scale;
    delete[] p_immune_start;
    delete[] mortality;
    delete[] pop_structure;
    delete[] n_pop;
    delete[] intro_rate;
    delete[] overdispersion;
    delete[] control_trans;
    delete[] control_move;
    delete[] control_vac_rate;
}

// Normalise the movement matrix.
void Parameters::UpdateNoMovement()
{
    // Remaining individuals stay on island i.
    for (int i = 0; i < n_island; ++i)
    {
        double p_sum = 0.0;
        for (int j = 0; j < n_island; ++j)
        {
            if (i != j)
            {
                p_sum += p_move[i][j];
            }
        }
        p_move[i][i] = 1.0 - p_sum;
    }
}

// Write parameters to file.
void Parameters::WritePars(int id, std::string out_dir)
{
    // Declare the file stream.
    std::fstream file;

    // Convert the file ID to have a leading zero if necessary.
    char id_string[5];
    sprintf(id_string, "%.2d", id);

    // Open the file to record parameters.
    file.open(out_dir + "pars_" + id_string + ".csv", std::fstream::out);

    // Check that the file is open.
    if (file.is_open())
    {
        // Record the header for the default parameter file.
        file << "PAR_NAME,PAR_INDEX,PAR_VALUE" << std::endl;

        // For each parameter, output the name and value.
        file << "n_inf_states,0," << n_inf_states << std::endl;
        file << "n_age,0," << n_age << std::endl;
        file << "n_steps,0," << n_steps << std::endl;
        for (int i = 0; i < n_island; ++i)
        {
            file << "p_immune_start," << i << "," << p_immune_start[i] << std::endl;
        }
        for (int i = 0; i < n_island; ++i)
        {
            file << "n_pop," << i << "," << n_pop[i] << std::endl;
        }

        for (int age = 0; age < n_age; ++age)
        {
            file << "pop_structure," << age << "," << pop_structure[age] << std::endl;
        }

        for (int age = 0; age < n_age; ++age)
        {
            file << "mortality," << age << "," << mortality[age] << std::endl;
        }

        for (int i = 0; i < n_island; ++i)
        {
            file << "control_trans," << i << "," << control_trans[i] << std::endl;
        }

        for (int i = 0; i < n_island; ++i)
        {
            file << "control_move," << i << "," << control_move[i] << std::endl;
        }

        for (int i = 0; i < n_island; ++i)
        {
            file << "control_vac_rate," << i << "," << control_vac_rate[i] << std::endl;
        }

        file << "control_vac_eff,0," << control_vac_eff << std::endl;
        file << "control_vac_dur,0," << control_vac_dur << std::endl;
    }
    else
    {
        // If the file could not be opened, throw a wobbly.
        std::cout << "File could not be opened to record the parameter set." << std::endl;
        exit(2);
    }

    // Close the file after writing has finished.
    file.close();
}