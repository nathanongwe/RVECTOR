#pragma once

#include <vector>
#include <random>

#include <array>
#include <cstdint>
#include <algorithm>

// Struct for storing Individual Modelling Parameters
struct IndividualParamaters{
    bool is_control = false; // If true drug will not be administered

    double t_sigma; // Time from infection to randomization (days)
    double infectivity_rate;
    double viral_production_rate;
    double productive_to_refractory_rate;
    double refractory_reversion_rate;
    double productive_clearance_rate;
    double IC50;
};

struct PkpdParameters{
    int dosing_duration = 5;
    int dose = 300;

    double eclipse_to_refractory_rate = 4.0;
    double virus_clearance_rate = 15.0;
    double k_a  = 9.98; 
    double k_PL = 1.58; 
    double k_LP = 1.22; 
    double k_CL = 4.96; 
    double Vol  = 41743.0; 
    double M    = 499.5;   
    double E_max  = 0.999; 
    double hill_n = 3.16;  
};

struct SolverParameters{
    double dt = 0.1;
    int t_max = 30;
};

// Struct for storing Individual Modelling Results
struct IndividualResults{
    double t_sigma;
    double dt;

    // Only assigned in ModelPopulation() for endpoint analysis
    int age; 
    double t_psi; // Time from symptom onset to randomisation

    std::vector<double> log10V;
    std::vector<double> log10V_observed;
    
    std::vector<double> C_P_uM;

    void init(size_t expected_steps, bool is_control) {
        log10V.reserve(expected_steps);
        log10V_observed.reserve(expected_steps);
        if (!is_control) {
            C_P_uM.reserve(expected_steps);
        }
    }
};

bool ModelIndividual(const IndividualParamaters& parameters,
    const PkpdParameters& pkpd, const SolverParameters& solver,
    IndividualResults& results);

bool ModelIndividual(const IndividualParamaters& parameters,
    const PkpdParameters& pkpd, const SolverParameters& solver,
    IndividualResults& results, std::mt19937& rng);


// Struct for storing Population Modelling Parameters
struct PopulationParamaters{
    int sample_size;
    bool is_control = false; // If false drug will not be administered

    double vaccination_proportion;
    double age_mean;
    double age_sd;

    double t_psi_shape; // Shape from symptom onset to randomisation
    double t_psi_rate;  // Rate of time from symptom onset to randomisation
    bool has_t_psi_max; // If false, no limit on t_psi will be set
    double t_psi_max;   // Maximum time from symptom onset to randomisation
};

// Struct for storing Population Distribution Parameters (Only in code for R package)
struct ModelDistributionParamaters{
    double infectivity_rate_mean = -7.24;
    double infectivity_rate_sd = 0.248;

    double viral_production_rate_mean = 3.43;
    double viral_production_rate_sd = 0.118;

    double productive_to_refractory_rate_mean = -6.93;
    double productive_to_refractory_rate_sd = 0.0104;

    double refractory_reversion_rate_mean = -1.12;
    double refractory_reversion_rate_sd = 0.140;

    double productive_clearance_rate_sd = 0.218;
    double ec50_sd = 1.63;
};

struct RngSeed {
    std::array<std::uint32_t, 8> words{};

    static RngSeed generate_seed(std::mt19937& master) {
        RngSeed s;
        std::generate(s.words.begin(), s.words.end(), std::ref(master));
        return s;
    }

    std::mt19937 create_rng() const {
        std::seed_seq seq(words.begin(), words.end());
        return std::mt19937{seq};
    }
};

void ModelPopulation(const PopulationParamaters& population_parameters,
    const ModelDistributionParamaters& distribution_parameters,
    const PkpdParameters& pkpd, const SolverParameters& solver,
    RngSeed seed,std::vector<IndividualResults>& population_results);