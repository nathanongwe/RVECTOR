#include <cpp11.hpp>
#include "models.hpp"
#include "xlsx_helper.hpp"

#include <atomic>

using namespace cpp11;

struct TrialParameters{
    int runs = 100;
    int control_n;
    int treatment_n;
};

static TrialParameters unpack_trial(const list& x) {
    TrialParameters p;
    p.runs        = as_cpp<int>(x["runs"]);
    p.control_n   = as_cpp<int>(x["control_n"]);
    p.treatment_n = as_cpp<int>(x["treatment_n"]);
    return p;
}

static PopulationParamaters unpack_pop(const list& x) {
    PopulationParamaters p;
    p.vaccination_proportion = as_cpp<double>(x["vaccination_proportion"]);
    p.age_mean               = as_cpp<double>(x["age_mean"]);
    p.age_sd                 = as_cpp<double>(x["age_sd"]);
    p.t_psi_shape            = as_cpp<double>(x["t_psi_shape"]);
    p.t_psi_rate             = as_cpp<double>(x["t_psi_rate"]);
    p.has_t_psi_max          = as_cpp<bool>(x["has_t_psi_max"]);
    p.t_psi_max              = as_cpp<double>(x["t_psi_max"]);
    return p;
}

static ModelDistributionParamaters unpack_dist(const list& x) {
    ModelDistributionParamaters d;
    d.infectivity_rate_mean              = as_cpp<double>(x["infectivity_rate_mean"]);
    d.infectivity_rate_sd                = as_cpp<double>(x["infectivity_rate_sd"]);
    d.viral_production_rate_mean         = as_cpp<double>(x["viral_production_rate_mean"]);
    d.viral_production_rate_sd           = as_cpp<double>(x["viral_production_rate_sd"]);
    d.productive_to_refractory_rate_mean = as_cpp<double>(x["productive_to_refractory_rate_mean"]);
    d.productive_to_refractory_rate_sd   = as_cpp<double>(x["productive_to_refractory_rate_sd"]);
    d.refractory_reversion_rate_mean     = as_cpp<double>(x["refractory_reversion_rate_mean"]);
    d.refractory_reversion_rate_sd       = as_cpp<double>(x["refractory_reversion_rate_sd"]);
    d.productive_clearance_rate_sd       = as_cpp<double>(x["productive_clearance_rate_sd"]);
    d.ec50_sd                            = as_cpp<double>(x["ec50_sd"]);
    return d;
}

static PkpdParameters unpack_pkpd(const list& x) {
    PkpdParameters p;
    p.dosing_duration            = as_cpp<int>(x["dosing_duration"]);
    p.dose                       = as_cpp<int>(x["dose"]);
    p.eclipse_to_refractory_rate = as_cpp<double>(x["eclipse_to_refractory_rate"]);
    p.virus_clearance_rate       = as_cpp<double>(x["virus_clearance_rate"]);
    p.k_a                        = as_cpp<double>(x["k_a"]);
    p.k_PL                       = as_cpp<double>(x["k_PL"]);
    p.k_LP                       = as_cpp<double>(x["k_LP"]);
    p.k_CL                       = as_cpp<double>(x["k_CL"]);
    p.Vol                        = as_cpp<double>(x["Vol"]);
    p.M                          = as_cpp<double>(x["M"]);
    p.E_max                      = as_cpp<double>(x["E_max"]);
    p.hill_n                     = as_cpp<double>(x["hill_n"]);
    return p;
}

static SolverParameters unpack_solver(const list& x) {
    SolverParameters s;
    s.dt    = as_cpp<double>(x["dt"]);
    s.t_max = as_cpp<int>(x["t_max"]);
    return s;
}

[[cpp11::register]]
void model_trial(
    const list& trial_list,
    const list& pop_list,
    const list& dist_list,
    const list& pkpd_list,
    const list& solver_list,
    const std::string& output_dir,
    int seed)
{
    TrialParameters trial_parameters = unpack_trial(trial_list);
    PopulationParamaters population_parameters = unpack_pop(pop_list);
    ModelDistributionParamaters distribution_parameters = unpack_dist(dist_list);
    PkpdParameters pkpd = unpack_pkpd(pkpd_list);
    SolverParameters solver = unpack_solver(solver_list);

    (void)output_dir; 

    std::seed_seq seq{seed};
    std::mt19937 rng(seq);
    std::vector<RngSeed> seeds;
    seeds.resize(trial_parameters.runs*2);
    for (int r = 0; r < trial_parameters.runs*2; ++r){
        seeds[r] = RngSeed::generate_seed(rng);
    }

    std::atomic<bool> write_ok{true};

    #pragma omp parallel for schedule(dynamic)
    for (int r = 0; r < trial_parameters.runs; ++r) {
        std::vector<IndividualResults> control_group, treatment_group;

        // 1. Run Control Group
        PopulationParamaters control_params = population_parameters;
        control_params.sample_size = trial_parameters.control_n;
        control_params.is_control = true;
        ModelPopulation(control_params, distribution_parameters, pkpd, solver, seeds[r], control_group);

        // 2. Run Treated Group
        PopulationParamaters treated_params = population_parameters;
        treated_params.sample_size = trial_parameters.treatment_n;
        treated_params.is_control = false;
        ModelPopulation(treated_params, distribution_parameters, pkpd, solver, seeds[r + trial_parameters.runs], treatment_group);

        // 3. Export run to Excel (1-based sim_id) and free run memory
        if (!save_simulation_workbook(control_group, treatment_group, r + 1, output_dir)) {
            write_ok.store(false, std::memory_order_relaxed);
        }
    }

    if (!write_ok.load()) {
        cpp11::stop("Failed to write one or more simulation Excel workbooks.");
    }
}

[[cpp11::register]]
writable::data_frame test_model_individual(bool is_control = false,
                                           double t_sigma = 4.0,
                                           double dt = 0.1,
                                           int t_max = 30) {
    IndividualParamaters params;
    PkpdParameters pkpd;
    SolverParameters solver;

    params.is_control                    = is_control;
    params.t_sigma                       = t_sigma;
    params.infectivity_rate              = -7.24;
    params.viral_production_rate         = 3.43;
    params.productive_to_refractory_rate = -6.93;
    params.refractory_reversion_rate     = -1.12;
    params.productive_clearance_rate     = 1.87;
    params.IC50                          = 3.85;
    
    pkpd.dosing_duration               = 5;
    pkpd.dose                          = 300;

    solver.dt                            = dt;
    solver.t_max                         = t_max;

    IndividualResults results;
    bool ok = ModelIndividual(params, pkpd, solver, results);

    if (!ok) {
        cpp11::stop("ModelIndividual() simulation failed.");
    }

    size_t n = results.log10V.size();
    writable::doubles time_vec(n);
    writable::doubles log10V_vec(n);
    writable::doubles log10V_obs_vec(n);
    writable::doubles cp_vec(n);

    for (size_t i = 0; i < n; ++i) {
        time_vec[i]       = i * results.dt;
        log10V_vec[i]     = results.log10V[i];
        log10V_obs_vec[i] = results.log10V_observed[i];
        cp_vec[i]         = is_control ? NA_REAL : results.C_P_uM[i];
    }

    return writable::data_frame({
        "time"_nm            = time_vec,
        "log10V"_nm          = log10V_vec,
        "log10V_observed"_nm = log10V_obs_vec,
        "C_P_uM"_nm          = cp_vec
    });
}
