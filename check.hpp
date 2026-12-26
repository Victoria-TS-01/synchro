#pragma once

#include "synchro/math/vec3.hpp"

#include <cmath>
#include <cstdlib>
#include <exception>
#include <iomanip>
#include <iostream>
#include <source_location>
#include <string_view>

// Unlike assert, these checks run in Release builds too.
namespace test {

using Location = std::source_location;

inline void check(bool passed, std::string_view message, Location at = Location::current()) {
    if (!passed) {
        std::cerr << at.file_name() << '(' << at.line() << ") " << message << '\n';
        std::exit(EXIT_FAILURE);
    }
}

// No fixed absolute floor. A tolerance of 1e-12 joules, for instance, would
// hide the complete loss of many small but physically meaningful energies.
inline void near(double actual, double expected, double relative = 1e-13,
                 Location at = Location::current()) {
    if (!std::isfinite(actual) || !std::isfinite(expected)
        || std::abs(actual - expected) > relative * std::abs(expected)) {
        std::cerr << std::setprecision(17) << "Expected " << expected << ", got " << actual
                  << " (relative tolerance " << relative << ")\n";
        check(false, "Scalar comparison failed", at);
    }
}

inline void near(synchro::Vec3 actual, synchro::Vec3 expected, double relative = 1e-13,
                 Location at = Location::current()) {
    near(actual.x, expected.x, relative, at);
    near(actual.y, expected.y, relative, at);
    near(actual.z, expected.z, relative, at);
}

template <typename Exception, typename Action>
void throws(Action action, Location at = Location::current()) {
    try {
        action();
    } catch (const Exception&) {
        return;
    } catch (const std::exception& error) {
        std::cerr << "Unexpected exception: " << error.what() << '\n';
        check(false, "Wrong exception type", at);
    }
    check(false, "Expected an exception", at);
}

}  // namespace test
