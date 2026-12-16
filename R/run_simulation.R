# Internal helper: catches typos in list names and fills in missing defaults
merge_params <- function(defaults, overrides, arg_name) {
  if (length(overrides) == 0L) return(defaults)
  if (!is.list(overrides) || is.null(names(overrides))) {
    stop("`", arg_name, "` must be a named list.", call. = FALSE)
  }
  unknown <- setdiff(names(overrides), names(defaults))
  if (length(unknown) > 0L) {
    stop("Unknown parameter(s) in `", arg_name, "`: ", paste(unknown, collapse = ", "), call. = FALSE)
  }
  utils::modifyList(defaults, overrides)
}

#' Run Clinical Trial Digital Twin Simulations
#'
#' @param n_sim Number of simulated trial runs.
#' @param n_control Number of subjects in the control arm per run.
#' @param n_treat Number of subjects in the treatment arm per run.
#' @param parm_file Optional path to a "populationParameters.txt" file.
#' @param output_dir Base directory where .xlsx files are saved.
#' @param seed Random seed for trial reproducibility.
#' @param pop Optional named list overriding population demographic/timing defaults.
#' @param dist Optional named list overriding viral/PD parameter distribution defaults.
#' @param pkpd Optional named list overriding dosing and PK/PD defaults.
#' @param solver Optional named list overriding ODE solver defaults (\code{dt}, \code{t_max}).
#'
#' @return Invisibly returns the output data directory path.
#' @export
simulate_trial <- function(
    n_sim      = 100L,
    n_control  = 1126L,
    n_treat    = 1120L,
    parm_file  = NULL,
    output_dir = file.path("results", "simulation_output", "data"),
    seed       = 123L,
    pop        = list(),
    dist       = list(),
    pkpd       = list(),
    solver     = list()
) {
  default_pop <- list(
    vaccination_proportion = 0.2,
    age_mean               = 72.5,
    age_sd                 = 13.9,
    t_psi_shape            = 7.2410,
    t_psi_rate             = 2.4463,
    has_t_psi_max          = FALSE,
    t_psi_max              = 0.0
  )

  default_dist <- list(
    infectivity_rate_mean              = -7.24,
    infectivity_rate_sd                = 0.2484,
    viral_production_rate_mean         = 3.43,
    viral_production_rate_sd           = 0.1175,
    productive_to_refractory_rate_mean = -6.93,
    productive_to_refractory_rate_sd   = 0.01038,
    refractory_reversion_rate_mean     = -1.12,
    refractory_reversion_rate_sd       = 0.1399,
    productive_clearance_rate_sd       = 0.2177,
    ec50_sd                            = 1.627
  )

    default_pkpd <- list(
    dosing_duration            = 5L,
    dose                       = 300L,
    eclipse_to_refractory_rate = 4.0,
    virus_clearance_rate       = 15.0,
    k_a                        = 9.98,
    k_PL                       = 1.58,
    k_LP                       = 1.22,
    k_CL                       = 4.96,
    Vol                        = 41743.0,
    M                          = 499.5,
    E_max                      = 0.999,
    hill_n                     = 3.16
  )

  default_solver <- list(
    dt    = 0.1,
    t_max = 30L
  )

  if (!is.null(parm_file)) {
    if (!file.exists(parm_file)) stop("Parameter file not found: ", parm_file, call. = FALSE)
    parms <- utils::read.csv(parm_file, row.names = 1)
    default_dist$infectivity_rate_mean              <- as.numeric(parms["log10beta_pop", "value"])
    default_dist$viral_production_rate_mean         <- as.numeric(parms["log10pi_pop", "value"])
    default_dist$productive_to_refractory_rate_mean <- as.numeric(parms["log10phi_pop", "value"])
    default_dist$refractory_reversion_rate_mean     <- as.numeric(parms["log10rho_pop", "value"])
  }

  pop_list    <- merge_params(default_pop, pop, "pop")
  dist_list   <- merge_params(default_dist, dist, "dist")
  pkpd_list   <- merge_params(default_pkpd, pkpd, "pkpd")
  solver_list <- merge_params(default_solver, solver, "solver")

  pkpd_list$dosing_duration <- as.integer(pkpd_list$dosing_duration)
  pkpd_list$dose            <- as.integer(pkpd_list$dose)
  solver_list$t_max         <- as.integer(solver_list$t_max)

  data_dir <- file.path(output_dir)
  dir.create(data_dir, showWarnings = FALSE, recursive = TRUE)

  model_trial(
    trial_list  = list(runs = as.integer(n_sim), control_n = as.integer(n_control), treatment_n = as.integer(n_treat)),
    pop_list    = pop_list,
    dist_list   = dist_list,
    pkpd_list   = pkpd_list,
    solver_list = solver_list,
    output_dir  = normalizePath(data_dir, winslash = "/", mustWork = FALSE),
    seed        = as.integer(seed)
  )

  invisible(normalizePath(data_dir, winslash = "/", mustWork = FALSE))
}