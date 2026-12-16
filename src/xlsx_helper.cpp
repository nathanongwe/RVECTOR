#include "xlsx_helper.hpp"

#include <cmath>
#include <cstdio>
#include <filesystem>

namespace fs = std::filesystem;

namespace {

inline void write_double_or_blank(lxw_worksheet* ws, lxw_row_t row, lxw_col_t col, double val) {
    if (std::isfinite(val)) {
        worksheet_write_number(ws, row, col, val, nullptr);
    } else {
        worksheet_write_blank(ws, row, col, nullptr);
    }
}

void write_viral_load_sheet(
    lxw_worksheet* ws,
    const std::vector<IndividualResults>& results,
    int sim_id
) {
    const char* headers[] = {
        "ID",
        "sim",
        "age",
        "age_cat",
        "onset_to_randomisation",
        "sigma",
        "time",
        "log10V",
        "log10V_true"
    };

    for (lxw_col_t c = 0; c < 9; ++c) {
        worksheet_write_string(ws, 0, c, headers[c], nullptr);
    }

    lxw_row_t row = 1;
    for (size_t i = 0; i < results.size(); ++i) {
        const auto& ind = results[i];
        const double patient_id = static_cast<double>(i + 1);
        const double age_val    = static_cast<double>(ind.age);
        const double age_cat    = (ind.age >= 65) ? 1.0 : 0.0;
        const size_t n_steps    = ind.log10V_observed.size();

        for (size_t k = 0; k < n_steps; ++k) {
            // Round time to 1 decimal place (or nearest 1e-6) to prevent floating-point drift in R's pick_time()
            double t = std::round((static_cast<double>(k) * ind.dt) * 1e6) / 1e6;

            worksheet_write_number(ws, row, 0, patient_id, nullptr);
            worksheet_write_number(ws, row, 1, static_cast<double>(sim_id), nullptr);
            worksheet_write_number(ws, row, 2, age_val, nullptr);
            worksheet_write_number(ws, row, 3, age_cat, nullptr);
            write_double_or_blank(ws,  row, 4, ind.t_psi);
            write_double_or_blank(ws,  row, 5, ind.t_sigma);
            worksheet_write_number(ws, row, 6, t, nullptr);
            write_double_or_blank(ws,  row, 7, ind.log10V_observed[k]);
            write_double_or_blank(ws,  row, 8, (k < ind.log10V.size()) ? ind.log10V[k] : NAN);

            ++row;
        }
    }
}

} // Private functions

bool save_simulation_workbook(
    const std::vector<IndividualResults>& control_results,
    const std::vector<IndividualResults>& treatment_results,
    int sim_id,
    const std::string& output_dir
) {
    fs::path data_dir = fs::path(output_dir);
    std::error_code ec;
    fs::create_directories(data_dir, ec);

    char filename[64];
    std::snprintf(filename, sizeof(filename), "Simulation_run_%03d.xlsx", sim_id);
    fs::path filepath = data_dir / filename;

    lxw_workbook_options options = {
        .constant_memory = LXW_TRUE,
        .tmpdir = nullptr,
        .use_zip64 = LXW_FALSE
    };

    lxw_workbook* wb = workbook_new_opt(filepath.string().c_str(), &options);
    if (!wb) {
        return false;
    }

    lxw_worksheet* ws_ctrl  = workbook_add_worksheet(wb, "Control_ViralLoad");
    lxw_worksheet* ws_treat = workbook_add_worksheet(wb, "Treatment_ViralLoad");

    if (!ws_ctrl || !ws_treat) {
        workbook_close(wb);
        return false;
    }

    // With constant_memory enabled, populate each worksheet completely before moving to the next
    write_viral_load_sheet(ws_ctrl, control_results, sim_id);
    write_viral_load_sheet(ws_treat, treatment_results, sim_id);

    lxw_error err = workbook_close(wb);
    return (err == LXW_NO_ERROR);
}