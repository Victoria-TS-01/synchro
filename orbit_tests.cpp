#include "check.hpp"
#include "synchro/simulation/integrator.hpp"

#include <cmath>
#include <numbers>

using namespace synchro;

namespace {

constexpr double c = constants::speed_of_light;
constexpr double mc = proton.mass_kg * c;
constexpr double strength = 2.0;  // tesla
// The circle and tilted helix use |p| = 3mc/4, giving gamma = 5/4.
constexpr double omega = proton.charge_c * strength / (1.25 * proton.mass_kg);
constexpr double period = 2 * std::numbers::pi / omega;

void circular_motion() {
    const ParticleState start{{2, -1, 3}, {0.75 * mc, 0, 0}};
    const double radius = 0.75 * mc / (proton.charge_c * strength);
    for (auto particle : {proton, antiproton}) {
        for (double bz : {strength, -strength}) {
            const double turn = particle.charge_c * bz > 0 ? -1.0 : 1.0;
            const Vec3 center = start.position_m + Vec3{0, turn * radius, 0};
            const Integrator orbit{IntegrationMethod::analytical, {{}, {0, 0, bz}}, period / 64};
            auto state = start;
            for (int i = 1; i <= 64; ++i) {
                state = orbit.step(particle, state);
                test::near(magnitude(state.position_m - center), radius);
                test::near(kinematics(particle, state).total_energy_j, 1.25 * mc * c);
                if (i == 16) {
                    test::near(state.position_m, center + Vec3{radius, 0, 0});
                    const Vec3 expected{0, turn * 0.75 * mc, 0};
                    test::check(magnitude(state.momentum_kg_m_per_s - expected) < 1e-13 * mc,
                                "Quarter orbit must turn momentum in the signed direction");
                }
            }
            test::near(state.position_m, start.position_m);
            test::check(magnitude(state.momentum_kg_m_per_s - start.momentum_kg_m_per_s) < 1e-13 * mc,
                        "Momentum must return after one orbit");
        }
    }
}

void tilted_helix() {
    const Vec3 axis{0, 0.6, 0.8};
    const Vec3 transverse{1, 0, 0};
    const Vec3 toward_center{0, -0.8, 0.6};
    const ElectromagneticField field{{}, axis * strength};
    const Vec3 p_parallel = axis * (0.45 * mc);
    const ParticleState start{{}, p_parallel + transverse * (0.6 * mc)};
    const double radius = 0.6 * mc / (proton.charge_c * strength);
    const Vec3 pitch = axis * (0.36 * c * period);

    const Integrator quarter{IntegrationMethod::analytical, field, period / 4};
    const auto state = quarter.step(proton, start);
    test::near(state.position_m, pitch / 4 + radius * (transverse + toward_center));
    const Vec3 expected_p = p_parallel + (0.6 * mc) * toward_center;
    test::check(magnitude(state.momentum_kg_m_per_s - expected_p) < 1e-14 * mc,
                "Helix preserves parallel momentum and rotates the transverse part");
    const Integrator full{IntegrationMethod::analytical, field, period};
    const auto end = full.step(proton, start);
    test::check(magnitude(end.position_m - pitch) < 1e-13 * radius, "One turn advances one pitch");
    test::near(end.momentum_kg_m_per_s, start.momentum_kg_m_per_s);
}

void high_energy_quarter_turn() {
    constexpr double gamma = 1000;
    const double momentum = mc * std::sqrt(gamma * gamma - 1);
    const double radius = momentum / (proton.charge_c * strength);
    const double dt = std::numbers::pi * gamma * proton.mass_kg / (2 * proton.charge_c * strength);
    const Integrator solver{IntegrationMethod::analytical, {{}, {strength, 0, 0}}, dt};
    const auto state = solver.step(antiproton, {{}, {0, momentum, 0}});
    test::near(state.position_m, {0, radius, radius});
    test::near(state.momentum_kg_m_per_s.z, momentum);
    test::near(kinematics(antiproton, state).total_energy_j, gamma * mc * c);
}

void weak_field() {
    // A direct 1 - cos(angle) loses the entire deflection at this scale.
    const double angle = 1e-12;
    const double dt = 1e-8;
    const double bz = strength * angle / (omega * dt);
    const Integrator orbit{IntegrationMethod::analytical, {{}, {0, 0, bz}}, dt};
    const ParticleState start{{}, {0.75 * mc, 0, 0}};
    const auto state = orbit.step(proton, start);
    test::near(state.position_m, {0.6 * c * dt, -0.3 * c * dt * angle, 0});
    test::near(state.momentum_kg_m_per_s, {0.75 * mc, -0.75 * mc * angle, 0});
}

void compare_with_analytical(IntegrationMethod method, int steps, double tolerance) {
    const ElectromagneticField field{{}, {0, 0, strength}};
    const ParticleState start{{}, {0.6 * mc, 0, 0.45 * mc}};
    const double duration = period / 4;
    const Integrator reference{IntegrationMethod::analytical, field, duration};
    const Integrator numerical{method, field, duration / steps};
    for (auto particle : {proton, antiproton}) {
        const auto expected = reference.step(particle, start);
        auto actual = start;
        for (int i = 0; i < steps; ++i) {
            actual = numerical.step(particle, actual);
        }
        test::near(actual.position_m, expected.position_m, tolerance);
        const double error = magnitude(actual.momentum_kg_m_per_s - expected.momentum_kg_m_per_s);
        test::check(error <= tolerance * 0.75 * mc, "Momentum must agree with the analytical orbit");
        const double energy = kinematics(particle, actual).total_energy_j;
        test::near(energy, 1.25 * mc * c, tolerance);
        if (method == IntegrationMethod::forward_euler) {
            test::check(energy > 1.25 * mc * c, "Euler adds spurious energy to a magnetic orbit");
        }
    }
}

}  // namespace

int main() {
    circular_motion();
    tilted_helix();
    high_energy_quarter_turn();
    weak_field();
    compare_with_analytical(IntegrationMethod::forward_euler, 2048, 1e-3);
    compare_with_analytical(IntegrationMethod::rk4, 64, 1e-8);
}
