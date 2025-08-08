# Supporting data and code for the paper entitled *Impacts of disease surveillance frequency on the epidemiological inference and control of Rift Valley fever virus*
This repository contains the data and code which were used to produce the manuscript entitled 'Impacts of disease surveillance frequency on the epidemiological inference and control of Rift Valley fever virus'.

In our manuscript, we developed a stochastic metapopulation model for RVF transmission in livestock across the Comoros archipelago. We fitted the model to empirical seroprevalence suveys conducted across the archipelago from July 2008 until June 2015. Five outbreak scenarios were sampled from this empirically fitted model. From the five scenarios, synthetic serological surveys with different frequencies were generated. The model was fitted back to each of these synthetic data and then forecasted under a range of control scenarios. This process allowed for a comprehensive assessment of how serological surveillance frequency infleunce model-based inference and control strategy predictions.

> **Reproducing all results from the entire study is not recommended. The full set of results presented in the manuscript took over one month of computational runtime to produce with twelve CPU threads on an AMD Ryzen 9 5900X processor. Example code to produce a small subset of the results from the manuscript is presented in this repository.**

Below we outline how the outputs from a single set of synthetic serological surveys were generated using the supplied code, a description of the input data used in the study, and provide a description of the full source code used to produce all results in our manuscript.

### Table of Contents
- [Example for reproducing an output from the study](#example-for-reproducing-an-output-from-the-study)
    - [Step 1A: model fitting to empirical data](#step-1a-model-fitting-to-empirical-data)
    - [Step 1B: generating synthetic data](#step-1b-generating-synthetic-data)
    - [Step 2A: model fitting to synthetic data](#step-2a-model-fitting-to-synthetic-data)
    - [Step 2B: preparing synthetic models for forecasting](#step-2b-preparing-synthetic-models-for-forecasting)
    - [Step 3A: forecasting control scenarios](#step-3a-forecasting-control-scenarios)
    - [Step 3B: visualisation](#step-3b-visualisation)
- [Description of input data](#description-of-input-data)
    - [Normalised Difference Vegetation Index](#normalised-difference-vegetation-index)
    - [Seroprevalence data](#seroprevalence-data)
- [Description of the source code](#description-of-the-source-code)
    - [Model fitting](#model-fitting)
    - [Model forecasting](#model-forecasting)
    - [Data manipulation and visualisation](#data-manipulation-and-visualisation)

## Example for reproducing an output from the study
The `example` folder is set up such that steps (subfolders) executed sequentially will reproduce a (small) subset of the main outputs used in the paper.

> **Complete steps in the example may be skipped (e.g., step 2A can be executed without running step 1A/B), however substeps cannot be skipped (e.g., step 2B cannot be executed without running step 2A). This is due to the large files produced by model fitting and forecasting being unsuitable for storage on GitHub.**

This example will reproduce results for when seroprevalence surveys are conducted once every 3 months from a single outbreak scenario: outbreak scenario `01` presented in the manuscript.

> **The execution of all code in this walkthrough will take a significant amount of runtime. This walkthrough took over 48 hours to execute on twelve CPU threads on an AMD Ryzen 9 5900X processor. This runtime does not include time to read the documentation or install any pre-requisites. The time to execute all scenarios presented in the manuscript was thus on the order of weeks.**

### <ins>Step 1A: model fitting to empirical data</ins>
The purpose of this step is to use the Particle Marignal Metropolis-Hastings algorithm to estimate model parameters from
the seroprevalence data conducted across the archipelago from 2008 and 2015. The relevant code is contained in the `example/1A_model_fit_empirical` folder.

#### Pre-requisites
In order to run this example, your system requires a method for compiling `C++` code. Here, we used the gcc version 13.1.0 executed on Windows 11. The environment also requires a compiled library of GNU Scientific Library (GSL). The version used in this code is GSL 2.7.

#### Execution
- Prior to compilation, the number of CPU threads used to execute the code may be changed by modifying `RVF_NTHREAD_PARTICLES` definition in the 'config.h' file (line 11). The default number of threads is 12.
- Set the working directory to `example/1A_model_fit_empirical`.
- Compile all .cpp files in the `example/1A_model_fit_empirical` folder using
```bash
    g++.exe *.cpp -Wall -Wextra -fopenmp -O3 -std=c++20 -lgsl -lgslcblas -o rvf_comoros_fitting.exe
```
- Execute `rvf_comoros_fitting.exe`.
Execution on an AMD Ryzen 9 5900X processor took over 24 hours.

#### Expected output
Compiling the code and running the executable results in a series of .csv files that contain the inferred states of the model and
parameters at each step in the Markov chain of the model fitting algorithm within the `out` subfolder.

### <ins>Step 1B: generating synthetic data</ins>
Executing the above code results chains of model states and parameters which are inferred from the data. In this step,
outbreak scenarios are extracted from these chains, and different frequencies of synthetic seroprevalence surveys are 
generated. The code to achieve this is contained in the `example/1B_generate_synthetic` folder.

#### Pre-requisites
In order to run this example, step 1A must be completed. Your system also requires a method for executing `R` code. Here, we used `R` version 4.4.1 on Windows 11. The following `R` packages need to be installed prior to executing the code: data.table (version 1.15.4), tidyr (version 1.3.0), dplyr (version 1.1.4), VGAM (version 1.1.13) and numbers (0.8.5).

#### Execution
- Set the working directory to `example/1B_generate_synthetic`.
- Run `data_empirical_to_synthetic.R` in an `R` environment.
Executing the code on an AMD Ryzen 9 5900X processor took 2 minutes.

#### Expected output
Executing this code will produce a series of .csv files containing information on synthetic seroprevalence surveys for
a defined number of outbreak scenarios and survey frequencies in the `out` subfolder.

### <ins>Step 2A: model fitting to synthetic data</ins>
The purpose of this step is to use the Particle Marignal Metropolis-Hastings algorithm to estimate model states and parameters from
the synthetic seroprevalence data generated from outbreak scenarios (as in the previous step). The relevant code is contained in the `example/2A_model_fit_synthetic` folder. The folder is setup to fit the model to synthetic seroprevalence surveys conducted every three
months in outbreak scenario `01` presented in the manuscript.

#### Pre-requisites
An example output of the previous steps have been placed in the `in` folder for convenience. The data produced by the previous steps may be used instead, but must be placed in the `in` folder. As with Step 1A, your system requires a method for compiling `C++` code. Here, we used the gcc version 13.1.0 executed on Windows 11. The environment also requires a compiled library of GNU Scientific Library (GSL). The version used in this code is GSL 2.7.

#### Execution
- Prior to compilation, the number of CPU threads used to execute the code may be changed by modifying `RVF_NTHREAD_PARTICLES` definition in the 'config.h' file (line 11). The default number of threads is 12.
- Set the working directory to `example/2A_model_fit_synthetic`.
- Compile all .cpp files in the `example/2A_model_fit_synthetic` folder using
```cpp
    g++.exe *.cpp -Wall -Wextra -fopenmp -O3 -std=c++20 -lgsl -lgslcblas -o rvf_comoros_fitting.exe
```
- Run the executable `rvf_comoros_fitting.exe`.
Executing the code on an AMD Ryzen 9 5900X processor took over 24 hours.

#### Expected output
Compiling the code and running the executable results in a series of .csv files that contain the inferred states of the model and
parameters at each step in the Markov chain of the model fitting algorithm within the `out/trajectory_00/waiting_time_03` subfolder. 

### <ins>Step 2B: preparing synthetic models for forecasting</ins>
Executing the above code results chains of model states and parameters which are inferred from the synthetic data. This step prepares these inferred parameters to be carried forward for forecasting under a range of disease control scenarios. This code is contained in the `example/2B_prepare_forecast` folder. Step 2A must be completed prior to this step.

#### Pre-requisites
In order to run this example, your system requires a method for executing `R` code. Here, we used `R` version 4.4.1 on Windows 11. The following `R` packages need to be installed prior to executing the code: data.table (version 1.15.4), tidyr (version 1.3.0) and dplyr (version 1.1.4).

#### Execution
- Set the working directory to `example/2B_prepare_forecast`.
- Run `data_dt_fit_to_forecast.R` in an `R` environment.
Executing the code on an AMD Ryzen 9 5900X processor took 1 minute.

#### Expected output
The output is a series of .csv files, which act as inputs to further model simulations, located in the `out/trajectory_00` subfolder.

### <ins>Step 3A: forecasting control scenarios</ins>
The purpose of this step is to simulate the model fitted to synthetic data forward in time under a range of disease control
scenarios. The relevant code is contained in the `example/3A_simulate_controls` folder. 

#### Pre-requisites
An example output of the previous steps have been placed in the `in` folder for convenience. As with Step 1A, your system requires a method for compiling `C++` code. Here, we used the gcc version 13.1.0 executed on Windows 11. The environment also requires a compiled library of GNU Scientific Library (GSL). The version used in this code is GSL 2.7.

#### Execution
- Set the working directory to `example/3A_simulate_controls`.
- Compile all .cpp files in the `example/3A_simulate_controls` folder using
```cpp
    g++.exe *.cpp -Wall -Wextra -fopenmp -O3 -std=c++20 -lgsl -lgslcblas -o rvf_comoros_forecasting.exe
```
- Run the powershell file `degrade_time.ps1`.
Executing the code on an AMD Ryzen 9 5900X processor took 30 minutes.

#### Expected output
Compiling the code and running the powershell script results in a series of .csv files that contain the forecasted states of the model contained in the `out/trajectory_00` subfolder. 

### <ins>Step 3B: visualisation</ins>
The optimisation and simulation outputs above are used to produce the figures and summary metrics presented in the paper. This code is contained in the `example/3B_visualise` folder.

#### Pre-requisites
The .csv files from the above code may be copy and pasted into the `in` folder, or the supplied example .csv files may be used. In order to run this example, your system requires a method for executing `R` code. Here, we used `R` version 4.3.2 on Windows 11. The following `R` packages need to be installed prior to executing the code: data.table (version 1.15.4), tidyr (version 1.3.0), dplyr (version 1.1.4), ggpubr (version 0.6.0), colorspace (version 2.1.0), ggplot2 (version 3.5.1) and ggokabeito (version 0.1.0).

#### Execution
- Set the working directory to `example/3B_visualise`.
- Run `plot_dt_control.R` in an `R` environment.
Executing the code on an AMD Ryzen 9 5900X processor took 10 seconds.

#### Expected output
The output is four .pdf and .png files in the `figure` subfolder of (subsets of) Figures 4 and Figures S9 from the paper: influence of surveillance frequency on confidence in disease control measure forecasts, and model-predicted livestock infections under disease control measures for outbreak scenario `00` and surveillance every three months.

## Description of input data
All data used to produce the results from the manuscript are contained within the `data` folder. Each subfolder describes the outbreak scenario (`/trajectory_XX/`) and time between seroprevalence surveys (`/waiting_time_YY/`) corresponding to each seroprevalence (`seroprev.csv`) and Normalised Difference Vegetation Index (`ndvi.csv`) data of each scenario.  Each outbreak scenario also contains its corresponding posterior sample of parameters (`true_posterior.csv`) and model states (`true_simulation.csv`).

### Normalised Difference Vegetation Index
Normalised Difference Vegetation Index (NDVI) was used to inform time-dependent transmission rates of RVF between livestock on each island in our transmission model. The data is provided as a `.csv` file in each subfolder. This file gives the summarised NDVI data for each island in the Comoros archipelago and simulation week (note: there are 4 simulation weeks per month for ease of computation). The NDVI data from 1st July 2007 until 21st June 2015 The columns of this data are as follows:

| Column name | Description |
| ----------- | ----------- |
| ISLAND_ID | Unique identifier for each island in the archipelago: Anjouan (0), Grande Comore (1), Mayotte (2), Mohéli (3) |
| DATE | Approximate corresponding date for NDVI data |
| WEEK | Simulation week of a month |
| MONTH | Month of the calendar year |
| YEAR | Calendar year |
| NDVI | Value of NDVI at the given location and time point |

### Seroprevalence data
The `data` folder contains the empirical seroprevalence and NDVI data. This empirical data was secondary in our study.
The Comoros archipelgo consists of the Union of Comoros and Mayotte.

Data for the Union of Comoros was is presented in:

- Roger, M., Girard, S., Faharoudine, A., Halifa, M., Bouloy, M., Cetre-Sossah, C., and Cardinale,
E. Rift Valley fever in ruminants, Republic of Comoros, 2009. Emerging infectious diseases, 17(7):
1319, 2011.

- Roger, M., Beral, M., Licciardi, S., Soule, M., Faharoudine, A., Foray, C., Olive, M.-M., Maquart,
M., Soulaimane, A., Kassim, A. M., et al. Evidence for circulation of the Rift Valley fever virus
among livestock in the union of Comoros. PLoS Negl Trop Dis, 8(7):e3045, 2014.

All data for Mayotte has been presented in:

- Metras, R., Cavalerie, L., Dommergues, L., Merot, P., Edmunds, W. J., Keeling, M. J., Cetre-Sossah,
C., and Cardinale, E. The epidemiology of Rift Valley fever in Mayotte: insights and perspectives
from 11 years of data. PLoS neglected tropical diseases, 10(6):e0004783, 2016.

- Metras, R., Fournie, G., Dommergues, L., Camacho, A., Cavalerie, L., Merot, P., Keeling, M. J.,
Cetre-Sossah, C., Cardinale, E., and Edmunds, W. J. Drivers for Rift Valley fever emergence in
Mayotte: a Bayesian modelling approach. PLoS neglected tropical diseases, 11(7):e0005767, 2017.

Synthetic seroprevalence surveys were derived from this data by first fitting the mathematical model to the empirical data as
presented in `data/seroprev.csv`. Synthetic seroprevalence surveys were then generated from outbreak scenarios sampled from the empirical model fit. This yielded many sets of seroprevalence surveys each with different frequencies. All `seroprev.csv` files are structured to represent  the number which were positive for RVF-specific IgG antibodies per island, age group and time point. The columns of this data set are as follows:

| Column name | Description |
| ----------- | ----------- |
| `ISLAND_ID` | Each island in the archipelago was given a unique identifier: Anjouan (0), Grande Comore (1), Mayotte (2), Mohéli (3). |
| `N_POSITIVE` | Number of tested animals with RVF-specific IgG antibodies. | 
| `N_TESTED` | Number of tested animals. |
| `AGE_GROUP` | The age group of tested animals. Values 1–9 correspond to animals ages 0–8. A value of 9 corresponds to animals greater than or equal to 9 years old. Animals only identified as either infant or adult are marked with a -3 and -2 respectively. Tests where animal age was not identified are under age group -1. |
| `EPI_YEAR_START` | The calendar year which the epidemiological year started. |
| `EPI_YEAR_END` | The calendar year which the epidemiological year ended. |
| `EPI_MONTH` | The month (from July) the data refers to. Epidemiological years began in July of each calendar. A value of 13 corresponds to the entire epidemiological year. |

## Description of the source code
To assess the impact of serosurveillance frequency on understand and control of Rift Valley Fever, we produced custom `C++` and `R` code to generate a series of synthetic seroprevalence surveys, fit the mathematical model to the data, and forecast the fitted models forward in time.

The `cpp` and `r` folder contains the code that was used to produce all results in the manuscript. Note that the code would need to be modified to produce each result presented in the main manuscript. The full set of results generated in the manuscript took over one month on an AMD Ryzen 9 5900X processor. For this reason, a [waltkhrough example](#example-code-for-reproducing-results-from-the-study) is provided above to run a subset of the results from the main manuscript.

Below we describe the main files in the `C++` and `R` code which were used to produce the main results in the manuscript.

### Model fitting
The `cpp/model_fitting` folder contains the source code to fit the mathematical model to a set of seroprevalence surveys using a Particle Marginal Metropolis Hastings (PMMH) algorithm.

#### Pre-requisites
To produce executables from this code, your system requires a method for compiling `C++` code. Here, we used the gcc version 13.1.0 executed on Windows 11. The environment also requires a compiled library of GNU Scientific Library (GSL). The version used in this code is GSL 2.7.

#### Key files
All provided `.cpp` and `.h` files are fully commented and describe what they do. In order to reproduce the results from the study, the following key files would need to be modified:
- `config.h`: this file contains all configuration macros specifying technical details used in model fitting. These include:
    - `RVF_ASSESS_LL`: A flag to determine if the program should calculate the log-likelihood (1) or perform a fitting procedure (0).
    - `RVF_NCHAINS`: Specifies the total number of independent MCMC chains to run. This is useful for checking convergence and reproducibility of results.
    - `RVF_NPARTICLES_EXPLORE`: Defines the number of particles to use during the exploration phase of the MCMC algorithm.
    - `RVF_NPARTICLES`: This sets the number of particles to simulate for a single parameter set during the fitting process.
    - `RVF_NMCMC_EXPLORE`: The number of MCMC iterations for the exploration phase.
    - `RVF_NMCMC`: The maximum number of MCMC iterations to complete after the exploration phase.
    - `RVF_IDIR`: The relative path to the main input folder containing NDVI and seroprevalence data.
    - `RVF_ODIR`: The relative path to the main output folder.
    - `RVF_DIRSUFFIX`: The suffix to add to the input and output directories. This was used to indicate which set of serosurveillance data was fitted to.
    - The definition of all other macros described as comments in the file.

#### Compilation and execution
After setting the working directory to `cpp/model_fitting`, for each serosurveillance data, we compiled the files to an executable using the following command:
```
    g++.exe *.cpp -Wall -Wextra -fopenmp -O3 -std=c++20 -lgsl -lgslcblas -o rvf_surveillance.exe
```
The code was then executed by calling `rvf_surveillance.exe`.

### Model forecasting 
The `cpp/model_forecasting` folder contains the source code used to simulate the mathematical model under a range of control scenarios given samples from the posterior distribution of parameters generated from fitting to each set of seroprevalence surveys in the study.

#### Pre-requisites
To produce executables from this code, your system requires a method for compiling `C++` code. Here, we used the gcc version 13.1.0 executed on Windows 11. The environment also requires a compiled library of GNU Scientific Library (GSL). The version used in this code is GSL 2.7. For the code to run successfully, the model most first be fitted to the desired outbreak scenario and seroprevalence survey frequency using the model fitting code described above. The posterior samples from that fitted model then need to be prepared for forecasting using the `data_dt_fit_to_forecast.R` script in the `r` folder.

#### Key files
All provided `.cpp` and `.h` files are fully commented and describe what they do. In order to reproduce the results from the study, the following key files would need to be modified:
- `config.h`: this file primarily focuses on configuring the number of simulations to use during forecasting.
    - `RVF_NSAMPLES`: Defines the total number of posterior samples the programme will take.
    - `RVF_NPARTICLES`: This sets the number of particles to simulate for a single posterior sample.
    - `RVF_NTHREAD_PARTICLES`: Specifies the number of threads to use in parallel per chain.
    - `RVF_IDIR` and `RVF_ODIR`: The relative paths of the root directories containing the posterior distributions of the fitted models.
- `forecast_controls.ps1`: this file contains the disease control scenarios to simulate with model forecasts.
    - `$trajectories`: Defines the outbreak scenarios which the model was fitted to.
    - `$waitingTimes`:  Defines the months between consecutive sero-surveys.
    - `$controlTrans`: Defines percentages to reduce transmission by.
    - `$controlVacs`: Define the proportion of livestock to vaccinate annually.
    - `$controlMoves`: Define the proportion to reduce livestock movement between locations.

#### Compilation and execution
After setting the working directory to `cpp/model_forecasting`, for each serosurveillance data, we compiled the files to an executable using the following command:
```
    g++.exe *.cpp -Wall -Wextra -fopenmp -O3 -std=c++20 -lgsl -lgslcblas -o rvf_surveillance_forecast.exe
```
The powershell script `forecast_controls.ps1` was then executed to produce model forecasts for each control scenario and fitted model.

### Data manipulation and visualisation
The `r` folder contains the source code to manipulate outputs from the optimisation algorithm or model simulation, as well as code to produce all visualisations presented in the manuscript.

#### Pre-requisites
To run the scripts, your system requires a method for executing `R` code. Here, we used `R` version 4.4.1 on Windows 11. The following `R` packages need to be installed prior to executing the code: data.table (version 1.15.4), tidyr (version 1.3.0),  dplyr (version 1.1.4), egg (version 0.4.5), gridExtra (version 2.3), ggokabeito (version 0.1.0), colorspace (version 2.1), ggplot2 (version 3.4.4) and stringr (version 1.5.1).

#### Key files
All provided `.R` files are fully commented and describe what they do. Note that any directories set within these scripts are specific to the location of outputs produced by the the optimisation algorithm and model simulation code.

Here is a brief description of the key files used to reproduce our analysis:
- `data_dt_bind_fit_forecast.R`: Binds together the results from the model fitting and forecasting stages.
- `data_dt_fit_to_forecast.R`: Pepares the fitted model data to be used as input for the forecasting stage.
- `data_dt_seroprev.R`: Combines all seroprevalence data into a single file.
- `data_empirical_to_synthetic.R`: Produces synthetic seroprevalence surveys from outbreak scenarios sampled from a model fitted to empirical data.
- `plot_dt_control.R`: Generates plots related to the different control scenarios run in the model (Figure 4).
- `plot_dt_forecast_outbreak_size.R`: Creates plots to visualise the predicted outbreak size from the forecast (Figure 3).
- `plot_dt_forecast_seroprev.R`: Generates plots of the fitted and forecasted seroprevalence (Figure 2).
- `plot_dt_outbreak_scenarios.R`: Plot the results of the outbreak scenarios.
- `plot_dt_posterior_validate.R`: Plots to the posterior distributions of the fitted model parameters of synthetic data to validate the identifiability of the parameters.
- `plot_empirical_chains.R`: Plot the MCMC chains for each parameter for the empirical data.
- `plot_empirical_posterior.R`: Plots of the posterior distributions of the model parameters fitted to the empirical data.
- `plot_empirical_predictive.R`: Posterior predictive checks to compare the model's predictions with the actual empirical data.
