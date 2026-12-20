/*
 * CC425 Parallel & Distributed Computing - SmogCast (Phase 1 Serial Baseline)
 *
 * Implements a 48-hour 2D PM2.5 advection-diffusion-decay-emission simulation
 * using a 5-point stencil (first-order upwind advection + central diffusion),
 * double buffering (current_grid / next_grid), hourly reductions, and
 * phase-wise wall-clock timing for baseline performance characterization.
 *
 * Compile: g++ -O2 -std=c++17 serial.cpp -o serial
 * Run:     ./serial SmogCast_Dataset
 */

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

using Clock = std::chrono::steady_clock;

// ---------------------------------------------------------------------------
// Model Constants (VERIFY lambda and boundary rule against your LMS equation)
// ---------------------------------------------------------------------------
constexpr double DOMAIN_LENGTH_M = 120000.0; // 120 km x 120 km Lahore region
constexpr int    SIM_HOURS       = 48;       // 48-hour forecast window
constexpr double DIFFUSIVITY_K   = 50.0;     // K = 50 m^2/s
constexpr double DECAY_LAMBDA    = 1.0e-5;   // Decay rate (1/s) ~ 3.6%/hour
constexpr double CFL_SAFETY      = 0.9;      // Stability factor
constexpr double THRESH_1        = 150.0;    // Advisory threshold 1 (ug/m^3)
constexpr double THRESH_2        = 250.0;    // Advisory threshold 2 (ug/m^3)
constexpr double EAST_INFLOW_BG  = 45.0;     // Eastern crop-burning inflow (if u < 0)
constexpr int    NUM_DISTRICTS   = 9;        // 3x3 synthetic district grid
constexpr int    TOP_K_HOTSPOTS  = 20;

struct InitRecord {
    int row;
    int col;
    double pm25;
};

struct Hotspot {
    int row;
    int col;
    double pm25;
};

struct HourlyStats {
    int hour;
    double overall_mean;
    double overall_max;
    double pop_weighted_exposure;
    int count_gt_150;
    int count_gt_250;
    double district_mean[NUM_DISTRICTS];
    double district_max[NUM_DISTRICTS];
    std::vector<Hotspot> top20;
};

inline int idx(int r, int c, int cols) {
    return r * cols + c;
}

// ---------------------------------------------------------------------------
// Load initial_conditions.csv and auto-detect ROWS and COLS
// ---------------------------------------------------------------------------
bool load_initial_conditions(const std::string& filepath,
                             int& rows,
                             int& cols,
                             std::vector<double>& grid) {
    std::ifstream file(filepath);
    if (!file.is_open()) {
        std::cerr << "Error: Could not open " << filepath << "\n";
        return false;
    }

    std::string line;
    if (!std::getline(file, line)) { // Skip CSV header
        std::cerr << "Error: Empty file " << filepath << "\n";
        return false;
    }

    std::vector<InitRecord> records;
    int max_r = -1, max_c = -1;
    while (std::getline(file, line)) {
        if (line.empty()) continue;
        int r = 0, c = 0;
        double val = 0.0;
        if (std::sscanf(line.c_str(), "%d,%d,%lf", &r, &c, &val) == 3) {
            records.push_back({r, c, val});
            if (r > max_r) max_r = r;
            if (c > max_c) max_c = c;
        }
    }

    if (records.empty()) {
        std::cerr << "Error: No valid records in " << filepath << "\n";
        return false;
    }

    rows = max_r + 1;
    cols = max_c + 1;
    grid.assign(rows * cols, 0.0);

    for (const auto& rec : records) {
        if (rec.row >= 0 && rec.row < rows && rec.col >= 0 && rec.col < cols) {
            grid[idx(rec.row, rec.col, cols)] = rec.pm25;
        }
    }
    return true;
}

// ---------------------------------------------------------------------------
// Stream one hour (rows * cols entries) from hourly_forcing.csv
// ---------------------------------------------------------------------------
bool load_one_hour_forcing(std::ifstream& file,
                           int expected_hour,
                           int rows,
                           int cols,
                           std::vector<double>& emission,
                           std::vector<double>& wind_u,
                           std::vector<double>& wind_v,
                           double& max_abs_u,
                           double& max_abs_v) {
    max_abs_u = 0.0;
    max_abs_v = 0.0;
    const int total_cells = rows * cols;
    int read_count = 0;
    std::string line;

    while (read_count < total_cells && std::getline(file, line)) {
        if (line.empty()) continue;
        int hr = 0, r = 0, c = 0;
        double em = 0.0, wu = 0.0, wv = 0.0, temp = 0.0, rh = 0.0;
        if (std::sscanf(line.c_str(), "%d,%d,%d,%lf,%lf,%lf,%lf,%lf",
                        &hr, &r, &c, &em, &wu, &wv, &temp, &rh) == 8) {
            if (hr != expected_hour) {
                std::cerr << "Error: Expected hour " << expected_hour
                          << " but read hour " << hr << "\n";
                return false;
            }
            if (r >= 0 && r < rows && c >= 0 && c < cols) {
                int id = idx(r, c, cols);
                emission[id] = em; // ug/(m^3 * hour)
                wind_u[id]   = wu; // m/s (horizontal / col direction)
                wind_v[id]   = wv; // m/s (vertical / row direction)
                max_abs_u = std::max(max_abs_u, std::abs(wu));
                max_abs_v = std::max(max_abs_v, std::abs(wv));
                read_count++;
            }
        }
    }

    if (read_count != total_cells) {
        std::cerr << "Error: Incomplete forcing data for hour " << expected_hour
                  << " (read " << read_count << "/" << total_cells << ")\n";
        return false;
    }
    return true;
}

// ---------------------------------------------------------------------------
// Apply boundary conditions on all 4 edges of next_grid
// ---------------------------------------------------------------------------
void apply_boundary_conditions(std::vector<double>& next_grid,
                               const std::vector<double>& wind_u,
                               int rows,
                               int cols) {
    // Top (North) and Bottom (South): zero-gradient (Neumann)
    for (int j = 1; j < cols - 1; ++j) {
        next_grid[idx(0, j, cols)]        = next_grid[idx(1, j, cols)];
        next_grid[idx(rows - 1, j, cols)] = next_grid[idx(rows - 2, j, cols)];
    }

    // Left (West) and Right (East)
    for (int i = 0; i < rows; ++i) {
        // West boundary: zero-gradient
        next_grid[idx(i, 0, cols)] = next_grid[idx(i, 1, cols)];

        // East boundary: inflow from crop burning if wind blows westward (u < 0),
        // otherwise zero-gradient outflow (u >= 0)
        int east_id = idx(i, cols - 1, cols);
        if (wind_u[east_id] < 0.0) {
            next_grid[east_id] = EAST_INFLOW_BG;
        } else {
            next_grid[east_id] = next_grid[idx(i, cols - 2, cols)];
        }
    }
}

// ---------------------------------------------------------------------------
// Perform hourly reductions: 9 districts, pop-weighted exposure,
// threshold counts, and top-20 hotspots
// ---------------------------------------------------------------------------
HourlyStats compute_hourly_stats(int hour,
                                 const std::vector<double>& grid,
                                 const std::vector<int>& district_mask,
                                 const std::vector<double>& pop_weights,
                                 double total_pop,
                                 int rows,
                                 int cols) {
    HourlyStats st{};
    st.hour = hour;
    st.overall_max = -1.0;

    double overall_sum = 0.0;
    double weighted_sum = 0.0;
    double d_sum[NUM_DISTRICTS] = {0.0};
    int    d_cnt[NUM_DISTRICTS] = {0};
    for (int d = 0; d < NUM_DISTRICTS; ++d) st.district_max[d] = -1.0;

    // Maintain a small list of top-20 hotspots without sorting the entire grid
    std::vector<Hotspot> top;
    top.reserve(TOP_K_HOTSPOTS + 1);
    double min_in_top = -1.0;

    const int total_cells = rows * cols;
    for (int i = 0; i < rows; ++i) {
        for (int j = 0; j < cols; ++j) {
            int id = idx(i, j, cols);
            double val = grid[id];

            overall_sum += val;
            if (val > st.overall_max) st.overall_max = val;
            weighted_sum += val * pop_weights[id];

            if (val >= THRESH_1) st.count_gt_150++;
            if (val >= THRESH_2) st.count_gt_250++;

            int d = district_mask[id];
            d_sum[d] += val;
            d_cnt[d]++;
            if (val > st.district_max[d]) st.district_max[d] = val;

            // Update top-20 hotspots
            if (static_cast<int>(top.size()) < TOP_K_HOTSPOTS) {
                top.push_back({i, j, val});
                if (static_cast<int>(top.size()) == TOP_K_HOTSPOTS) {
                    min_in_top = std::min_element(
                        top.begin(), top.end(),
                        [](const Hotspot& a, const Hotspot& b) { return a.pm25 < b.pm25; }
                    )->pm25;
                }
            } else if (val > min_in_top) {
                auto it = std::min_element(
                    top.begin(), top.end(),
                    [](const Hotspot& a, const Hotspot& b) { return a.pm25 < b.pm25; }
                );
                *it = {i, j, val};
                min_in_top = std::min_element(
                    top.begin(), top.end(),
                    [](const Hotspot& a, const Hotspot& b) { return a.pm25 < b.pm25; }
                )->pm25;
            }
        }
    }

    std::sort(top.begin(), top.end(),
              [](const Hotspot& a, const Hotspot& b) { return a.pm25 > b.pm25; });

    st.overall_mean = overall_sum / total_cells;
    st.pop_weighted_exposure = weighted_sum / total_pop;
    for (int d = 0; d < NUM_DISTRICTS; ++d) {
        st.district_mean[d] = (d_cnt[d] > 0) ? (d_sum[d] / d_cnt[d]) : 0.0;
    }
    st.top20 = std::move(top);
    return st;
}

// ---------------------------------------------------------------------------
// Main Program
// ---------------------------------------------------------------------------
int main(int argc, char* argv[]) {
    std::string dataset_dir = (argc >= 2) ? argv[1] : "SmogCast_Dataset";
    std::string init_path    = dataset_dir + "/initial_conditions.csv";
    std::string forcing_path = dataset_dir + "/hourly_forcing.csv";

    auto t_total_start = Clock::now();

    // 1. Load initial PM2.5 grid
    auto t_io_start = Clock::now();
    int rows = 0, cols = 0;
    std::vector<double> current_grid;
    if (!load_initial_conditions(init_path, rows, cols, current_grid)) {
        return 1;
    }

    std::ifstream forcing_file(forcing_path);
    if (!forcing_file.is_open()) {
        std::cerr << "Error: Could not open " << forcing_path << "\n";
        return 1;
    }
    std::string header;
    std::getline(forcing_file, header); // Skip header
    double io_read_sec = std::chrono::duration<double>(Clock::now() - t_io_start).count();

    // 2. Allocate double buffer & forcing arrays
    const int total_cells = rows * cols;
    std::vector<double> next_grid(total_cells, 0.0);
    std::vector<double> emission(total_cells, 0.0);
    std::vector<double> wind_u(total_cells, 0.0);
    std::vector<double> wind_v(total_cells, 0.0);

    // Build synthetic 3x3 district mask & synthetic center-weighted population grid
    // (Documented assumption: generate_smogcast_dataset.py does not emit mask/pop files)
    std::vector<int> district_mask(total_cells, 0);
    std::vector<double> pop_weights(total_cells, 1.0);
    double total_pop = 0.0;
    double center_r = rows / 2.0, center_c = cols / 2.0;
    double sigma = rows / 4.0;
    for (int i = 0; i < rows; ++i) {
        int dr = std::min(2, (i * 3) / rows);
        for (int j = 0; j < cols; ++j) {
            int dc = std::min(2, (j * 3) / cols);
            int id = idx(i, j, cols);
            district_mask[id] = dr * 3 + dc;

            double dist2 = (i - center_r) * (i - center_r) + (j - center_c) * (j - center_c);
            double w = 1.0 + 4.0 * std::exp(-dist2 / (2.0 * sigma * sigma));
            pop_weights[id] = w;
            total_pop += w;
        }
    }

    // Spatial spacing (meters) assuming 120 km x 120 km Lahore domain
    const double dx = DOMAIN_LENGTH_M / static_cast<double>(cols);
    const double inv_dx  = 1.0 / dx;
    const double inv_dx2 = 1.0 / (dx * dx);

    double compute_sec   = 0.0;
    double reduction_sec = 0.0;
    long long total_substeps = 0;

    std::vector<HourlyStats> all_stats;
    all_stats.reserve(SIM_HOURS);

    // 3. Main 48-hour simulation loop
    for (int hour = 0; hour < SIM_HOURS; ++hour) {
        // Read this hour's forcing data
        auto t_hr_io = Clock::now();
        double max_abs_u = 0.0, max_abs_v = 0.0;
        if (!load_one_hour_forcing(forcing_file, hour, rows, cols,
                                   emission, wind_u, wind_v,
                                   max_abs_u, max_abs_v)) {
            return 1;
        }
        io_read_sec += std::chrono::duration<double>(Clock::now() - t_hr_io).count();

        // Compute stable sub-step dt so an exact integer number of steps fills 1 hour
        double u_bound = std::max(3.0, max_abs_u);
        double v_bound = std::max(3.0, max_abs_v);
        double dt_max = CFL_SAFETY / ((u_bound + v_bound) * inv_dx + 4.0 * DIFFUSIVITY_K * inv_dx2);
        int steps_per_hour = static_cast<int>(std::ceil(3600.0 / dt_max));
        double dt = 3600.0 / static_cast<double>(steps_per_hour);
        total_substeps += steps_per_hour;

        // Time the 5-point stencil updates for this hour
        auto t_comp_start = Clock::now();
        for (int step = 0; step < steps_per_hour; ++step) {
            for (int i = 1; i < rows - 1; ++i) {
                for (int j = 1; j < cols - 1; ++j) {
                    int id     = idx(i, j, cols);
                    double c   = current_grid[id];
                    double c_n = current_grid[idx(i - 1, j, cols)]; // top
                    double c_s = current_grid[idx(i + 1, j, cols)]; // bottom
                    double c_w = current_grid[idx(i, j - 1, cols)]; // left
                    double c_e = current_grid[idx(i, j + 1, cols)]; // right

                    double u = wind_u[id];
                    double v = wind_v[id];

                    // First-order upwind advection
                    double adv_x = (u >= 0.0) ? u * (c - c_w) * inv_dx
                                              : u * (c_e - c) * inv_dx;
                    double adv_y = (v >= 0.0) ? v * (c - c_n) * inv_dx
                                              : v * (c_s - c) * inv_dx;

                    // 5-point central diffusion
                    double diff = DIFFUSIVITY_K * (c_n + c_s + c_w + c_e - 4.0 * c) * inv_dx2;

                    // Decay + emission (converted from ug/m^3/h to ug/m^3/s)
                    double decay = DECAY_LAMBDA * c;
                    double emit  = emission[id] / 3600.0;

                    double updated = c + dt * (-adv_x - adv_y + diff - decay + emit);
                    next_grid[id] = (updated > 0.0) ? updated : 0.0;
                }
            }

            // Boundary conditions + O(1) double-buffer swap
            apply_boundary_conditions(next_grid, wind_u, rows, cols);
            std::swap(current_grid, next_grid);
        }
        compute_sec += std::chrono::duration<double>(Clock::now() - t_comp_start).count();

        // Time hourly reductions
        auto t_red_start = Clock::now();
        all_stats.push_back(compute_hourly_stats(
            hour + 1, current_grid, district_mask, pop_weights, total_pop, rows, cols));
        reduction_sec += std::chrono::duration<double>(Clock::now() - t_red_start).count();
    }

    // 4. Write reference outputs for verification
    auto t_out_start = Clock::now();
    {
        std::ofstream out("hourly_summary.csv");
        out << "hour,overall_mean,overall_max,pop_weighted_exposure,count_gt_150,count_gt_250";
        for (int d = 0; d < NUM_DISTRICTS; ++d) {
            out << ",dist" << d << "_mean,dist" << d << "_max";
        }
        out << "\n" << std::fixed << std::setprecision(6);
        for (const auto& s : all_stats) {
            out << s.hour << "," << s.overall_mean << "," << s.overall_max << ","
                << s.pop_weighted_exposure << "," << s.count_gt_150 << "," << s.count_gt_250;
            for (int d = 0; d < NUM_DISTRICTS; ++d) {
                out << "," << s.district_mean[d] << "," << s.district_max[d];
            }
            out << "\n";
        }
    }
    {
        std::ofstream out("top20_hotspots_hour48.csv");
        out << "rank,row,col,pm25_ug_m3\n" << std::fixed << std::setprecision(6);
        const auto& final_top = all_stats.back().top20;
        for (size_t k = 0; k < final_top.size(); ++k) {
            out << (k + 1) << "," << final_top[k].row << ","
                << final_top[k].col << "," << final_top[k].pm25 << "\n";
        }
    }
    {
        std::ofstream out("final_pm25_grid.csv");
        out << "row,col,pm25_ug_m3\n" << std::fixed << std::setprecision(6);
        for (int i = 0; i < rows; ++i) {
            for (int j = 0; j < cols; ++j) {
                out << i << "," << j << "," << current_grid[idx(i, j, cols)] << "\n";
            }
        }
    }
    double io_write_sec = std::chrono::duration<double>(Clock::now() - t_out_start).count();
    double total_sec    = std::chrono::duration<double>(Clock::now() - t_total_start).count();

    // 5. Sanity check (no NaN/Inf)
    bool valid = true;
    for (double v : current_grid) {
        if (!std::isfinite(v)) { valid = false; break; }
    }

    // 6. Print summary & performance metrics for 04_Baseline_Performance.pdf
    double io_total_sec   = io_read_sec + io_write_sec;
    double serial_frac    = io_total_sec / total_sec; // Conservative serial fraction (I/O)
    double amdahls_max    = (serial_frac > 0.0) ? (1.0 / serial_frac) : 0.0;
    long long cell_updates = static_cast<long long>(rows - 2) * (cols - 2) * total_substeps;
    double one_field_mb   = (total_cells * sizeof(double)) / (1024.0 * 1024.0);
    // ~24 FLOPs per cell update; reads current(5), u, v, emission + writes next (~40 B with cache reuse)
    double est_gflops     = (cell_updates * 24.0) / 1.0e9;

    const auto& last = all_stats.back();
    std::cout << std::fixed << std::setprecision(4);
    std::cout << "=========================================================\n";
    std::cout << "            SmogCast Phase 1 - Serial Baseline           \n";
    std::cout << "=========================================================\n";
    std::cout << "Dataset directory : " << dataset_dir << "\n";
    std::cout << "Grid dimensions   : " << rows << " x " << cols
              << " (" << total_cells << " cells, dx = " << dx << " m)\n";
    std::cout << "One double field  : " << one_field_mb << " MB\n";
    std::cout << "Total sub-steps   : " << total_substeps << " (over " << SIM_HOURS << " hours)\n";
    std::cout << "Total cell updates: " << cell_updates << " (~" << est_gflops << " GFLOPs)\n";
    std::cout << "Numerical sanity  : " << (valid ? "PASS (all values finite)" : "FAIL (NaN/Inf detected)") << "\n";
    std::cout << "---------------------------------------------------------\n";
    std::cout << "Hour 48 Summary:\n";
    std::cout << "  Overall Mean PM2.5       : " << last.overall_mean << " ug/m^3\n";
    std::cout << "  Overall Max PM2.5        : " << last.overall_max  << " ug/m^3\n";
    std::cout << "  Pop-Weighted Exposure    : " << last.pop_weighted_exposure << " ug/m^3\n";
    std::cout << "  Cells >= 150 ug/m^3      : " << last.count_gt_150 << "\n";
    std::cout << "  Cells >= 250 ug/m^3      : " << last.count_gt_250 << "\n";
    std::cout << "  Top Hotspot (row, col)   : (" << last.top20[0].row << ", "
              << last.top20[0].col << ") = " << last.top20[0].pm25 << " ug/m^3\n";
    std::cout << "---------------------------------------------------------\n";
    std::cout << "Timing Breakdown (std::chrono::steady_clock):\n";
    std::cout << "  Input I/O (CSV read)     : " << io_read_sec   << " s ("
              << (100.0 * io_read_sec / total_sec) << "%)\n";
    std::cout << "  Stencil Compute Loop     : " << compute_sec   << " s ("
              << (100.0 * compute_sec / total_sec) << "%)\n";
    std::cout << "  Hourly Reductions        : " << reduction_sec << " s ("
              << (100.0 * reduction_sec / total_sec) << "%)\n";
    std::cout << "  Output I/O (CSV write)   : " << io_write_sec  << " s ("
              << (100.0 * io_write_sec / total_sec) << "%)\n";
    std::cout << "  TOTAL WALL-CLOCK TIME    : " << total_sec     << " s\n";
    std::cout << "---------------------------------------------------------\n";
    std::cout << "Baseline Model Estimates (for 04_Baseline_Performance.pdf):\n";
    std::cout << "  Serial Fraction (I/O) s  : " << serial_frac   << "\n";
    std::cout << "  Amdahl Max Speedup (1/s) : " << amdahls_max   << "x\n";
    std::cout << "  Compute Throughput       : "
              << (cell_updates / compute_sec) / 1.0e6 << " M cell-updates/sec\n";
    std::cout << "=========================================================\n";
    std::cout << "Outputs written: hourly_summary.csv, top20_hotspots_hour48.csv, final_pm25_grid.csv\n";

    return valid ? 0 : 1;
}