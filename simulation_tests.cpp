#include "check.hpp"
#include "synchro/physics/units.hpp"
#include "synchro/simulation/simulation.hpp"

#include <limits>
#include <stdexcept>

using namespace synchro;

namespace {

constexpr double dt = 1e-10;
const ParticleState start{{}, {units::gev_per_c_to_si(1.0), 0, 0}};
const ElectromagneticField magnetic{{}, {0, 0, 2}};

void paired_run() {
    const Integrator solver{IntegrationMethod::rk4, magnetic, dt};
    Simulation run{solver, {{proton, start}, {antiproton, start}}, 3};
    test::check(run.history().size() == 1, "History starts with the initial state");
    for (int i = 0; i < 10; ++i) {
        run.step();
    }
    test::check(run.current().step_index == 10, "One clock advances both species");
    test::near(run.current().time_s, 10 * dt, 0);
    test::check(run.history().size() == 3, "Capacity limits the number of snapshots");
    for (std::size_t i = 0; i < run.history().size(); ++i) {
        const auto& sample = run.history()[i];
        test::check(sample.step_index == 8 + i, "Evict the oldest step first");
        test::check(sample.particles.size() == 2, "Keep both particles in each snapshot");
        const auto& positive = sample.particles[0].state;
        const auto& negative = sample.particles[1].state;
        test::check(positive.position_m.y < 0, "Proton bends toward negative y");
        const Vec3 x = positive.position_m;
        const Vec3 p = positive.momentum_kg_m_per_s;
        test::near(negative.position_m, {x.x, -x.y, x.z});
        test::near(negative.momentum_kg_m_per_s, {p.x, -p.y, p.z});
    }

    const auto before_reset = run.current();
    run.reset();
    test::check(run.current().step_index == 0 && run.history().size() == 1, "Reset clears history");
    test::near(run.current().time_s, 0);
    for (const auto& particle : run.current().particles) {
        test::near(particle.state.position_m, start.position_m);
        test::near(particle.state.momentum_kg_m_per_s, start.momentum_kg_m_per_s);
    }

    // Uneven requests for absolute times must reproduce the same ten steps.
    for (double ticks : {0.3, 1.2, 1.7, 4.5, 9.75, 10.0, 10.0}) {
        run.advance_to(ticks * dt);
        test::check(run.current().step_index == static_cast<std::uint64_t>(ticks),
                    "No partial steps or double counting");
    }
    for (std::size_t i = 0; i < 2; ++i) {
        const auto& expected = before_reset.particles[i].state;
        const auto& actual = run.current().particles[i].state;
        test::near(actual.position_m, expected.position_m, 0);
        test::near(actual.momentum_kg_m_per_s, expected.momentum_kg_m_per_s, 0);
    }
}

void configured_initial_states() {
    const Integrator solver{IntegrationMethod::analytical, {}, dt};
    const ParticleState stationary{{2, 3, 4}, {}};
    Simulation run{solver, {{antiproton, stationary}, {proton, start}}, 1};
    run.advance_to(20 * dt);
    test::check(run.history().size() == 1 && run.current().step_index == 20, "Current state only");
    test::near(run.current().particles[0].state.position_m, stationary.position_m);
    test::near(run.current().particles[1].state.position_m,
               kinematics(proton, start).velocity_m_per_s * (20 * dt));
    run.reset();
    test::near(run.current().particles[0].state.position_m, stationary.position_m);
    test::near(run.current().particles[1].state.position_m, start.position_m);
}

void decimal_time_boundary() {
    // In double precision, 1000 * 1e-9 and 1e-6 differ by one rounding step.
    const Integrator solver{IntegrationMethod::analytical, {}, 1e-9};
    Simulation run{solver, {{proton, start}}, 2};
    run.advance_to(0);
    test::check(run.current().step_index == 0, "Zero time must preserve the initial state");
    run.advance_to(1e-6);
    test::check(run.current().step_index == 1000, "One microsecond contains 1000 nanoseconds");
    run.advance_to(1e-6);
    test::check(run.current().step_index == 1000, "Repeating the target must be harmless");
}

void invalid_inputs_and_failed_steps() {
    const Integrator solver{IntegrationMethod::forward_euler, magnetic, dt};
    test::throws<std::invalid_argument>([&] { (void)Simulation{solver, {}, 3}; });
    test::throws<std::invalid_argument>([&] { (void)Simulation{solver, {{proton, start}}, 0}; });
    test::throws<std::invalid_argument>([&] { (void)Simulation{solver, {{{-1, 1}, start}}, 3}; });
    Simulation run{solver, {{proton, start}}, 3};
    run.step();
    test::throws<std::invalid_argument>([&] { run.advance_to(0); });
    test::throws<std::invalid_argument>([&] { run.advance_to(std::numeric_limits<double>::infinity()); });

    // Only the second particle overflows v cross B. Neither may be committed.
    const Integrator extreme{IntegrationMethod::forward_euler, {{}, {0, 0, 1e305}}, dt};
    const ParticleState along_z{{}, {0, 0, 1e-19}};
    Simulation pair{extreme, {{proton, along_z}, {antiproton, start}}, 2};
    test::throws<std::overflow_error>([&] { pair.step(); });
    test::check(pair.current().step_index == 0 && pair.history().size() == 1, "Failed step rolled back");
    test::near(pair.current().particles[0].state.position_m, {});
}

}  // namespace

int main() {
    paired_run();
    configured_initial_states();
    decimal_time_boundary();
    invalid_inputs_and_failed_steps();
}
