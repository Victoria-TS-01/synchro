#include "check.hpp"
#include "synchro/physics/particle.hpp"
#include "synchro/physics/units.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>

using namespace synchro;

int main() {
    constexpr double c = constants::speed_of_light;
    constexpr double mc = proton.mass_kg * c;
    constexpr double rest = mc * c;
    test::check(c == 299'792'458.0, "SI speed of light");
    test::check(proton.mass_kg == 1.67262192595e-27, "CODATA proton mass in kg");
    test::check(proton.charge_c == 1.602176634e-19, "Proton charge in C");
    test::check(antiproton.mass_kg == proton.mass_kg, "Equal rest masses");
    test::check(antiproton.charge_c == -proton.charge_c, "Opposite charges");

    for (const auto particle : {proton, antiproton}) {
        const auto at_rest = kinematics(particle, {});
        test::check(at_rest.total_energy_j == rest, "Zero momentum gives exactly mc^2");
        test::near(at_rest.kinetic_energy_j, 0);
        test::near(at_rest.velocity_m_per_s, {});
        test::near(at_rest.lorentz_factor, 1);
        // CODATA tabulates the mass and its energy equivalent at different precision.
        test::near(units::joules_to_gev(at_rest.total_energy_j), 0.93827208943, 1e-11);

        // |p| = (3/4)mc gives a 3-4-5 triangle in the energy equation.
        const ParticleState state{{1, 2, 3}, {0.45 * mc, -0.6 * mc, 0}};
        const auto moving = kinematics(particle, state);
        test::near(moving.lorentz_factor, 1.25);
        test::near(moving.total_energy_j, 1.25 * rest);
        test::near(moving.kinetic_energy_j, 0.25 * rest);
        test::near(moving.velocity_m_per_s, {0.36 * c, -0.48 * c, 0});
        test::near(moving.velocity_m_per_s * (moving.lorentz_factor * particle.mass_kg),
                   state.momentum_kg_m_per_s);
    }

    // At p/(mc) = 1e-12 the relativistic correction to p^2/(2m) is below
    // double precision. Direct subtraction of rest from total would return zero.
    const double small_p = mc * 1e-12;
    const auto slow = kinematics(proton, {{}, {0, 0, small_p}});
    test::near(slow.kinetic_energy_j, small_p * small_p / (2 * proton.mass_kg));
    test::near(slow.velocity_m_per_s.z, small_p / proton.mass_kg);

    for (double ratio : {1e-10, 1.0, 1e3, 1e6, 1e8, 1e12, 1e100, 1e290}) {
        for (Vec3 direction : {Vec3{1, 0, 0}, normalized({-3, 2, 1}), normalized({1, 1, 1})}) {
            const ParticleState state{{}, direction * (mc * ratio)};
            const auto result = kinematics(proton, state);
            const double speed = magnitude(result.velocity_m_per_s);
            test::check(speed < c, "A massive particle must remain subluminal");
            test::near(result.lorentz_factor, std::hypot(1.0, ratio));
            test::near(speed, c * (ratio / std::hypot(1.0, ratio)));
            test::near(normalized(result.velocity_m_per_s), direction);
        }
    }

    // At very high gamma, direction-dependent rounding matters. Check the
    // components independently of the core's three-argument hypot.
    const auto check_speed = [](Vec3 p) {
        const Vec3 v = kinematics(proton, {{}, p}).velocity_m_per_s;
        test::check(magnitude(v) < c, "Speed from the vector norm must be below c");
        test::check(std::sqrt(dot(v, v)) < c, "Speed from the dot product must be below c");
        const long double speed = std::hypot(static_cast<long double>(v.x), v.y, v.z);
        test::check(speed < c, "Stored components must describe a subluminal velocity");
    };
    for (int i = 1; i <= 64; ++i) {
        check_speed({static_cast<double>(i), -7, 3});
    }
    // Regression case where both double-precision norms rounded downward.
    check_speed({-0.9888795156405228, -0.3200605074637568, 0.23475197632191414});

    using Limits = std::numeric_limits<double>;
    test::throws<std::invalid_argument>([] { (void)kinematics({0, 1}, {}); });
    test::throws<std::invalid_argument>([] { (void)kinematics({-1, 1}, {}); });
    test::throws<std::invalid_argument>([] { (void)kinematics({Limits::infinity(), 1}, {}); });
    test::throws<std::invalid_argument>([] { (void)kinematics({1, Limits::quiet_NaN()}, {}); });
    test::throws<std::invalid_argument>([] {
        (void)kinematics(proton, {{Limits::quiet_NaN(), 0, 0}, {}});
    });
    test::throws<std::invalid_argument>([] {
        (void)kinematics(proton, {{}, {0, Limits::infinity(), 0}});
    });
    test::throws<std::overflow_error>([] { (void)kinematics(proton, {{}, {Limits::max(), 0, 0}}); });
    test::throws<std::overflow_error>([] { (void)kinematics(proton, {{}, {1e295, 0, 0}}); });
    test::throws<std::underflow_error>([] { (void)kinematics(proton, {{}, {1e-200, 0, 0}}); });
}
