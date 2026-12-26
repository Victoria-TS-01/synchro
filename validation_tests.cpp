#include "check.hpp"
#include "experiment.hpp"

#include <cmath>
#include <numbers>
#include <stdexcept>

using namespace synchro;
using namespace synchro::validation;

namespace {

constexpr double c = constants::speed_of_light;
constexpr double radius = 0.75 * mc / (proton.charge_c * field_t);

void physical_checks() {
    for (auto method : {IntegrationMethod::forward_euler, IntegrationMethod::rk4,
                        IntegrationMethod::analytical}) {
        const auto line = measure(experiments[0], method, 128);
        test::near(line.final_state.position_m, {0.6 * c * duration_s, 0, 0});
        test::near(line.max_speed_m_per_s, 0.6 * c);
        test::near(line.relative_momentum_error, 0);
        test::near(line.max_abs_relative_energy_drift, 0);
        test::check(!line.radius_m && !line.max_radius_error_m, "A straight line has no orbit radius");

        const auto positive = measure(experiments[1], method, 256);
        const auto negative = measure(experiments[2], method, 256);
        const auto x = positive.final_state.position_m;
        test::check(x.y < 0, "Positive charge bends toward negative y");
        test::near(negative.final_state.position_m, {x.x, -x.y, x.z});
        test::near(positive.radius_m.value(), radius);
        test::near(negative.max_radius_error_m.value(), positive.max_radius_error_m.value());
        test::check(positive.max_speed_m_per_s < c, "Speed must remain subluminal");
        if (method == IntegrationMethod::analytical) {
            // One full turn plus a quarter, checked independently of the reference step.
            test::near(x, {radius, -radius, 0});
            test::near(positive.final_state.momentum_kg_m_per_s.y, -0.75 * mc);
            test::near(positive.max_speed_m_per_s, 0.6 * c);
            test::check(positive.max_abs_relative_energy_drift < 1e-13, "Magnetic energy conservation");
            test::check(positive.max_radius_error_m.value() < radius * 1e-13, "Constant orbit radius");
        }
    }
    const auto helix = measure(experiments[3], IntegrationMethod::analytical, 128);
    test::near(helix.radius_m.value(), 0.8 * radius);
    test::near(helix.final_state.position_m, {0.8 * radius, -0.8 * radius, 0.36 * c * duration_s});
    test::check(helix.max_radius_error_m.value() < radius * 1e-13, "Radius excludes axial motion");
}

void one_step_errors() {
    // Euler follows the tangent, ending at (theta*r, 0) with p = (p0, -theta*p0).
    const double theta = 2.5 * std::numbers::pi;
    const auto data = measure(experiments[1], IntegrationMethod::forward_euler, 1);
    test::near(data.position_error_m, radius * std::hypot(theta - 1, 1));
    test::near(data.relative_momentum_error, std::hypot(1, theta - 1));
    test::near(data.max_radius_error_m.value(), radius * (std::hypot(theta, 1) - 1));
    const double gamma = std::hypot(1.25, 0.75 * theta);
    test::near(data.relative_energy_drift, gamma / 1.25 - 1);
    test::near(data.max_abs_relative_energy_drift, data.relative_energy_drift);
}

void convergence(IntegrationMethod method, int steps, double expected_order) {
    const auto coarse = measure(experiments[3], method, steps);
    const auto fine = measure(experiments[3], method, 2 * steps);
    const auto x_order = order_on_halving(coarse.position_error_m, fine.position_error_m);
    const auto p_order = order_on_halving(coarse.relative_momentum_error, fine.relative_momentum_error);
    test::check(std::abs(x_order.value() - expected_order) < 0.1, "Position convergence order");
    test::check(std::abs(p_order.value() - expected_order) < 0.1, "Momentum convergence order");
    test::check(fine.max_abs_relative_energy_drift < coarse.max_abs_relative_energy_drift,
                "Refinement reduces magnetic energy drift");
    test::check(fine.max_radius_error_m.value() < coarse.max_radius_error_m.value(),
                "Refinement reduces radius error");
}

}  // namespace

int main() {
    physical_checks();
    one_step_errors();
    convergence(IntegrationMethod::forward_euler, 512, 1);
    convergence(IntegrationMethod::rk4, 256, 4);
    test::check(!order_on_halving(1, 0) && !order_on_halving(0, 1), "No order for zero error");
    test::throws<std::invalid_argument>([] {
        (void)measure(experiments[0], IntegrationMethod::rk4, 0);
    });
    test::throws<std::invalid_argument>([] {
        (void)measure({"rest", proton, {}, field_t}, IntegrationMethod::rk4, 16);
    });
}
