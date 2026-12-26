#include "check.hpp"
#include "synchro/simulation/integrator.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>

using namespace synchro;

namespace {

constexpr double c = constants::speed_of_light;
constexpr double mc = proton.mass_kg * c;

void straight_lines() {
    const ParticleState start{{1, -2, 4}, {0.45 * mc, -0.6 * mc, 0}};
    const Vec3 velocity{0.36 * c, -0.48 * c, 0};  // gamma = 5/4
    constexpr double dt = 2e-9;
    for (auto method : {IntegrationMethod::forward_euler, IntegrationMethod::rk4,
                        IntegrationMethod::analytical}) {
        const Integrator free_motion{method, {}, dt};
        auto state = start;
        for (int i = 0; i < 20; ++i) {
            state = free_motion.step(proton, state);
        }
        test::near(state.position_m, start.position_m + velocity * (20 * dt));
        test::near(state.momentum_kg_m_per_s, start.momentum_kg_m_per_s);

        const Integrator along_field{method, {{}, {0, 0, 3}}, dt};
        const ParticleState parallel{{}, {0, 0, -0.75 * mc}};
        const auto next = along_field.step(antiproton, parallel);
        test::near(next.position_m, {0, 0, -0.6 * c * dt});
        test::near(next.momentum_kg_m_per_s, parallel.momentum_kg_m_per_s);
        const auto resting = along_field.step(proton, {});
        test::near(resting.position_m, {});
        test::near(resting.momentum_kg_m_per_s, {});
    }
}

void electric_acceleration() {
    // Choose the field so that a proton gains exactly mc of momentum in dt.
    constexpr double dt = 1e-8;
    const ElectromagneticField field{{mc / (proton.charge_c * dt), 0, 0}, {}};
    const Integrator euler{IntegrationMethod::forward_euler, field, dt};
    const auto first = euler.step(proton, {});
    test::near(first.position_m, {});  // Forward Euler uses the initial velocity.
    test::near(first.momentum_kg_m_per_s, {mc, 0, 0});

    // The four velocities from rest are 0, c/sqrt(5), c/sqrt(5), c/sqrt(2).
    const Integrator rk4{IntegrationMethod::rk4, field, dt};
    const double distance = c * dt * (4 / std::sqrt(5.0) + 1 / std::sqrt(2.0)) / 6;
    const auto accelerated = rk4.step(proton, {});
    test::near(accelerated.position_m, {distance, 0, 0});
    test::near(accelerated.momentum_kg_m_per_s, {mc, 0, 0});
    test::near(kinematics(proton, accelerated).total_energy_j, std::sqrt(2.0) * mc * c);

    // Independent position check from work = change in total energy.
    const Integrator small_steps{IntegrationMethod::rk4, field, dt / 64};
    ParticleState state{};
    for (int i = 0; i < 64; ++i) {
        state = small_steps.step(antiproton, state);
    }
    test::near(state.position_m, {-(std::sqrt(2.0) - 1) * c * dt, 0, 0}, 1e-9);
    test::near(state.momentum_kg_m_per_s, {-mc, 0, 0});
}

void balanced_fields() {
    // At this speed the electric and magnetic forces cancel.
    const ElectromagneticField field{{0, 1.2 * c, 0}, {0, 0, 2}};
    const ParticleState start{{}, {0.75 * mc, 0, 0}};
    for (auto method : {IntegrationMethod::forward_euler, IntegrationMethod::rk4}) {
        const Integrator solver{method, field, 1e-9};
        const auto state = solver.step(proton, start);
        const Vec3 expected{0.6 * c * 1e-9, 0, 0};
        test::check(magnitude(state.position_m - expected) < 1e-14 * magnitude(expected),
                    "Balanced fields give straight-line motion");
        test::check(magnitude(state.momentum_kg_m_per_s - start.momentum_kg_m_per_s) < 1e-14 * mc,
                    "Balanced fields preserve momentum");
    }
}

void invalid_inputs() {
    using Limits = std::numeric_limits<double>;
    for (double dt : {0.0, -1.0, Limits::infinity(), Limits::quiet_NaN()}) {
        test::throws<std::invalid_argument>([dt] {
            (void)Integrator{IntegrationMethod::rk4, {}, dt};
        });
    }
    test::throws<std::invalid_argument>([] {
        (void)Integrator{IntegrationMethod::analytical, {{0, 0, 1e-300}, {}}, 1e-9};
    });
    test::throws<std::invalid_argument>([] {
        (void)Integrator{IntegrationMethod::forward_euler, {{}, {Limits::infinity(), 0, 0}}, 1e-9};
    });
    test::throws<std::invalid_argument>([] {
        (void)Integrator{static_cast<IntegrationMethod>(99), {}, 1e-9};
    });
    test::throws<std::invalid_argument>([] {
        const Integrator integrator{IntegrationMethod::analytical, {}, 1e-9};
        (void)integrator.step(proton, {{}, {0, Limits::quiet_NaN(), 0}});
    });
}

}  // namespace

int main() {
    straight_lines();
    electric_acceleration();
    balanced_fields();
    invalid_inputs();
}
