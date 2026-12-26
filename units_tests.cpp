#include "check.hpp"
#include "synchro/physics/units.hpp"

#include <limits>
#include <stdexcept>

using namespace synchro::units;

int main() {
    // Check the absolute scales as well as round trips. Consistent reciprocal
    // mistakes in both conversion functions would pass a round trip alone.
    test::near(gev_to_joules(1), 1.602176634e-10);
    test::near(joules_to_gev(1.602176634e-10), 1);
    test::near(gev_per_c_to_si(1), 5.344285992678308e-19);
    test::near(si_to_gev_per_c(-5.344285992678308e-19), -1);
    for (double value : {0.0, 1e-12, 0.938, 7000.0, 1e100}) {
        test::near(joules_to_gev(gev_to_joules(value)), value);
        test::near(si_to_gev_per_c(gev_per_c_to_si(-value)), -value);
    }

    using Limits = std::numeric_limits<double>;
    test::throws<std::invalid_argument>([] { (void)gev_to_joules(Limits::quiet_NaN()); });
    test::throws<std::invalid_argument>([] { (void)gev_per_c_to_si(Limits::infinity()); });
    test::throws<std::overflow_error>([] { (void)joules_to_gev(Limits::max()); });
    test::throws<std::overflow_error>([] { (void)si_to_gev_per_c(Limits::max()); });
    test::throws<std::underflow_error>([] { (void)gev_per_c_to_si(Limits::denorm_min()); });
}
