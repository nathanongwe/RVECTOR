#pragma once

#include <xlsxwriter.h>
#include <string>
#include <vector>
#include "models.hpp"

bool save_simulation_workbook(
    const std::vector<IndividualResults>& control_results,
    const std::vector<IndividualResults>& treatment_results,
    int sim_id,
    const std::string& output_dir
);