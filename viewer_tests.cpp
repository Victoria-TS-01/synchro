#include "check.hpp"
#include "experiment.hpp"

#include <cmath>
#include <sstream>
#include <stdexcept>

using namespace viewer;

int main() {
    const LabFrame frame{{10, 20, 30}};
    test::near(frame.world({11, 22, 33}), {1, 3, -2});

    Experiment real_time;
    Experiment slow;
    slow.speed_index = 0;
    for (int i = 0; i < 60; ++i) real_time.advance(1.0 / 60);
    for (int i = 0; i < 120; ++i) slow.advance(1.0 / 30);
    test::check(real_time.run().current().step_index == 100, "One second gives 100 physical steps");
    test::check(slow.run().current().step_index == 100, "Quarter speed gives identical physical time");
    for (int i = 0; i < 2; ++i) {
        const auto& a = real_time.run().current().particles[i].state;
        const auto& b = slow.run().current().particles[i].state;
        test::near(a.position_m, b.position_m, 0);
        test::near(a.momentum_kg_m_per_s, b.momentum_kg_m_per_s, 0);
    }
    slow.paused = true;
    slow.advance(2);
    test::check(slow.run().current().step_index == 100, "Pause freezes the clock");
    slow.configure(slow.parameters());
    test::check(slow.run().current().step_index == 100, "Unchanged settings preserve history");
    slow.configure({-2, 1.2, -0.16});
    test::check(slow.paused && slow.run().history().size() == 1, "New field resets both tracks");
    test::near(slow.run().current().time_s, 0);
    slow.paused = false;
    slow.advance(1);
    const auto& pair = slow.run().current().particles;
    test::check(pair[0].state.position_m.y > 0 && pair[1].state.position_m.y < 0,
                "Reversing B reverses bending");
    test::check(pair[0].state.position_m.z < 0, "Signed axial momentum");
    slow.configure({-2, 1.3, -0.16});
    test::check(slow.run().current().step_index == 0, "Momentum change resets the clock");
    slow.configure({0, 1, 0});
    slow.advance(30);
    test::check(slow.run().history().size() <= 302, "Free drift history is bounded");
    const auto origin = frame_for(slow).origin_m;
    test::check(origin.x > 0, "View follows straight-line drift");
    test::near(slow.run().current().particles[0].state.position_m,
               slow.run().current().particles[1].state.position_m);
    slow.restart();
    test::check(slow.run().history().size() == 1, "Restart clears both trails");
    test::near(slow.run().current().time_s, 0);
    slow.advance(0.4);
    test::check(slow.run().current().step_index == 10, "Restart clears elapsed playback time");

    using enum synchro::IntegrationMethod;
    Experiment dashboard;
    dashboard.advance(8);
    const auto rk = dashboard.samples().back().readings[0];
    test::check(dashboard.samples().size() == 801, "One sample per physical step plus t=0");
    test::near(rk.state.position_m, dashboard.run().current().particles[0].state.position_m, 0);
    test::near(*rk.error_m, *rk.rk4_error_m, 0);
    test::check(*rk.euler_error_m > *rk.error_m, "Euler drifts more than RK4 in this orbit");
    test::near(rk.momentum_gev_c, std::hypot(1.0, 0.16), 1e-9);
    test::near(rk.beta, rk.momentum_gev_c / rk.total_gev);
    test::near(rk.gamma, rk.total_gev / (rk.total_gev - rk.kinetic_gev));
    test::near(*rk.radius_m, 1.0 / (2 * 0.299792458));
    dashboard.configure({2, 1, 0.16, forward_euler});
    test::check(dashboard.samples().size() == 1, "Solver switch clears diagnostics");
    test::near(*dashboard.samples().front().readings[1].error_m, 0);
    dashboard.advance(8);
    const auto euler = dashboard.samples().back().readings[0];
    test::near(*euler.error_m, *rk.euler_error_m, 0);
    test::near(*euler.rk4_error_m, *rk.error_m, 0);
    test::check(euler.energy_change > 0, "Magnetic Euler drift is signed");
    dashboard.configure({0, 1, 0, analytical});
    dashboard.advance(25);
    test::check(dashboard.samples().size() == 2048, "Sample memory is bounded");
    test::check(!dashboard.samples().back().readings[0].radius_m, "Zero field has no radius");
    dashboard.configure({2, 1, 0.16, rk4, 2});
    dashboard.advance(0.01);
    const auto& electric = dashboard.samples().back().readings;
    test::check(electric[0].energy_change > 0 && electric[1].energy_change < 0, "Electric work");
    test::check(!electric[0].error_m && !electric[0].radius_m && !electric[1].euler_error_m,
                "Unavailable reference quantities stay absent");
    std::ostringstream csv;
    dashboard.export_csv(csv);
    std::istringstream rows(csv.str());
    std::string row;
    std::getline(rows, row);
    test::check(row.starts_with("time_s,particle,method") && row.ends_with("rk4_error_m"), "CSV schema");
    int count = 0;
    while (std::getline(rows, row)) {
        test::check(row.ends_with(",,,,,"), "Missing quantities export as empty cells");
        ++count;
    }
    test::check(count == 4, "Two particles at each of two times");
    test::throws<std::invalid_argument>([&] { dashboard.configure({2, 1, 0, analytical, 1}); });
}
