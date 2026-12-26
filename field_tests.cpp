#include "check.hpp"
#include "synchro/physics/field.hpp"
#include "synchro/physics/units.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>

using namespace synchro;

int main() {
    constexpr double c = constants::speed_of_light;
    constexpr double e = constants::elementary_charge;
    const ParticleState along_x{{}, {0.75 * proton.mass_kg * c, 0, 0}};
    const ElectromagneticField electric{{3, -5, 7}, {}};
    const ElectromagneticField magnetic{{}, {0, 0, 2}};

    test::near(lorentz_force(proton, along_x, {}), {});
    test::near(lorentz_force(proton, {}, magnetic), {});
    test::near(lorentz_force(proton, along_x, {{}, {2, 0, 0}}), {});
    test::near(lorentz_force(proton, along_x, electric), {3 * e, -5 * e, 7 * e});
    test::near(lorentz_force(antiproton, {}, electric), {-3 * e, 5 * e, -7 * e});

    // v = +0.6 c x-hat and B = +2 T z-hat give a proton force along -y.
    test::near(lorentz_force(proton, along_x, magnetic), {0, -1.2 * c * e, 0});
    test::near(lorentz_force(antiproton, along_x, magnetic), {0, 1.2 * c * e, 0});
    const ElectromagneticField combined{electric.electric_v_per_m, magnetic.magnetic_t};
    test::near(lorentz_force(proton, along_x, combined), {3 * e, (-5 - 1.2 * c) * e, 7 * e});

    const ParticleState oblique{{2, 3, 4}, Vec3{3, -4, 2} * units::gev_per_c_to_si(1)};
    const ElectromagneticField tilted{{}, {-0.25, 2.0, 1.5}};
    for (const auto particle : {proton, antiproton}) {
        const Vec3 v = kinematics(particle, oblique).velocity_m_per_s;
        const Vec3 force = lorentz_force(particle, oblique, tilted);
        const double scale = magnitude(force) * magnitude(v);
        test::check(scale > 0, "The perpendicularity test requires nonzero force and speed");
        test::check(std::abs(dot(force, v)) <= 1e-14 * scale, "Magnetic force does no work");
    }

    using Limits = std::numeric_limits<double>;
    test::throws<std::invalid_argument>([] {
        (void)lorentz_force(proton, {}, {{0, Limits::infinity(), 0}, {}});
    });
    test::throws<std::invalid_argument>([] {
        (void)lorentz_force(proton, {}, {{}, {0, 0, Limits::quiet_NaN()}});
    });
    test::throws<std::overflow_error>([&] {
        (void)lorentz_force(proton, along_x, {{}, {0, Limits::max(), 0}});
    });
}
