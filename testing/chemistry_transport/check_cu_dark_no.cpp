// Compare MICM's public solve with its internal Rosenbrock step before the
// nonnegative postprocessing. Only the public result advances the dark box.
// Build against the MPAS MUSICA installation. No model files are modified.
#include <micm/CPU.hpp>
#include <musica/configuration/parse.hpp>
#include <musica/configuration/read_mechanism.hpp>

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
constexpr double dt = 720.;
constexpr int steps = 5;

void require(bool ok, const std::string& reason) {
    if (!ok) throw std::runtime_error(reason);
}

void sample(micm::RosenbrockStandard& solver, const std::string& name, std::vector<double> tolerances,
            double no_atol, double temp, int ozone_ppb) {
    auto state = solver.GetState(1);
    require(state.constraint_size_ == 0, "this test requires an unconstrained ODE");
    const auto& map = state.variable_map_;
    const auto no = map.at("NO"), no2 = map.at("NO2");
    tolerances.at(no) = no_atol;
    state.SetAbsoluteTolerances(tolerances);
    state.SetRelativeTolerance(1.e-6);
    auto& air = state.conditions_[0];
    air.temperature_ = temp;
    air.pressure_ = 90000.;
    air.CalculateIdealAirDensity();
    const double initial_no = air.air_density_ * 1.e-9;
    const double total = 3. * initial_no;
    const double initial_o3 = ozone_ppb * initial_no;
    for (const auto& [species, index] : map) state.variables_[0][index] = 0.;
    state.SetConcentration("NO", initial_no);
    state.SetConcentration("NO2", 2. * initial_no);
    state.SetConcentration("O3", initial_o3);
    if (map.contains("O2")) state.SetConcentration("O2", .2095 * air.air_density_);
    for (const auto& [rate, index] : state.custom_rate_parameter_map_) state.custom_rate_parameters_[0][index] = 0.;

    // O and O(1D) are initially absent and all photolysis rates vanish.
    // Both shipped mechanisms then have only NO + O3 titration.
    const double k = 1.084e6 * std::exp(-1370. / temp);
    const double delta = initial_o3 - initial_no;
    double added = 0., raw_error = 0., most_negative = 0., max_error = 0.;
    int negative = 0, internal_steps = 0;
    for (int i = 1; i <= steps; ++i) {
        const double before = state.variables_[0][no] + state.variables_[0][no2];
        solver.UpdateStateParameters(state);
        auto raw = state;
        const auto a = solver.solver_.Solve(dt, raw, solver.solver_parameters_);
        const auto b = solver.Solve(dt, state);
        for (const auto& result : {a, b}) {
            require(result.state_ == micm::SolverState::Converged && result.stats_.final_time_ == dt,
                    "incomplete chemistry step");
        }
        internal_steps += b.stats_.number_of_steps_;
        for (const auto& [species, index] : map) {
            const auto x = raw.variables_[0][index];
            require(std::isfinite(x) && state.variables_[0][index] == std::max(0., x),
                    "public solve disagrees with the postprocessed internal step for " + species);
        }
        const auto x = raw.variables_[0][no], y = raw.variables_[0][no2];
        require(y >= 0., "unexpected negative NO2");
        negative += x < 0.;
        most_negative = std::min(most_negative, x);
        added += state.variables_[0][no] - x;
        raw_error = std::max(raw_error, std::abs(x + y - before) / total);
        const double decay = std::exp(-k * delta * i * dt);
        const double exact = initial_no * delta * decay / (initial_o3 - initial_no * decay);
        max_error = std::max(max_error, std::abs(state.variables_[0][no] - exact) / initial_no);
    }
    const double drift = (state.variables_[0][no] + state.variables_[0][no2] - total) / total;
    require(raw_error <= 1.e-12 && std::abs(drift - added / total) <= 1.e-12, "unexplained nitrogen drift");
    if (no_atol <= 1.e-18) {
        require(std::abs(drift) <= 1.e-12, "nitrogen drift at tight NO tolerance");
        require(max_error <= 1.e-6, "NO departure from analytic titration exceeds 1 ppm of initial NO");
    }
    std::cout << name << ',' << no_atol << ',' << temp << ',' << ozone_ppb << ',' << internal_steps
              << ',' << negative << ',' << most_negative << ',' << raw_error << ',' << added / total
              << ',' << drift << ',' << max_error << '\n';
}

void sweep(const std::string& name, const std::string& path) {
    const auto chem = musica::ConvertChemistry(musica::ReadMechanism(path));
    auto solver = micm::CpuSolverBuilder<micm::RosenbrockSolverParameters>(
        micm::RosenbrockSolverParameters::ThreeStageRosenbrockParameters())
        .SetSystem(chem.system).SetReactions(chem.processes).SetIgnoreUnusedSpecies(true).Build();
    const auto map = solver.GetState(1).variable_map_;
    std::vector<double> tolerances(map.size(), 1.e-3);
    for (const auto& entry : chem.system.gas_phase_.phase_species_) {
        const auto& s = entry.species_;
        if (s.HasProperty("__absolute tolerance"))
            tolerances.at(map.at(s.name_)) = s.GetProperty<double>("__absolute tolerance");
    }
    require(tolerances.at(map.at("NO")) == (name == "lnox" ? 1.e-12 : 1.e-10),
            "expected the distributed NO absolute tolerance");
    for (double atol : {1.e-10, 1.e-12, 1.e-14, 1.e-16, 1.e-18, 1.e-20})
        for (double temp : {280., 300.})
            for (int ozone : {20, 40, 60, 80, 100})
                sample(solver, name, tolerances, atol, temp, ozone);
}
} // namespace

int main(int argc, char** argv) try {
    require(argc == 3, "usage: check_cu_dark_no lnox_o3.yaml chapman_nox.yaml");
    std::cout << std::setprecision(12)
              << "mechanism,no_atol,temperature_k,ozone_ppb,internal_steps,negative_steps,min_raw_no,"
              << "raw_max_rel_n_error,clamp_added_rel_n,final_rel_n_drift,max_no_error_over_initial\n";
    sweep("lnox", argv[1]);
    sweep("chapman", argv[2]);
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
