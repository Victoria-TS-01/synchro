#include "check.hpp"
#include "synchro/math/vec3.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>

using namespace synchro;

int main() {
    const Vec3 a{1, -2, 3};
    const Vec3 b{-4, 5, 6};
    test::near(a + b, {-3, 3, 9});
    test::near(a - b, {5, -7, -3});
    test::near(a * 2, {2, -4, 6});
    test::near(-2 * a, {-2, 4, -6});
    test::near(a / 2, {0.5, -1, 1.5});
    test::near(dot(a, b), 4);
    test::near(cross(a, b), {-27, -18, -3});
    test::near(cross(b, a), -1 * cross(a, b));
    test::near(dot(cross(a, b), a), 0);
    test::near(dot(cross(a, b), b), 0);
    test::near(cross(a, 2 * a), {});
    test::near(magnitude({}), 0);
    test::near(magnitude({3, 4, -12}), 13);
    test::near(normalized({3, 4, 0}), {0.6, 0.8, 0});
    test::near(magnitude(normalized(a)), 1);

    // Squaring any of these components directly would overflow or underflow.
    const double largest = std::numeric_limits<double>::max();
    const double smallest = std::numeric_limits<double>::denorm_min();
    test::near(magnitude({3e200, 4e200, 0}), 5e200);
    test::near(magnitude({3e-200, 0, -4e-200}), 5e-200);
    const double diagonal = 1.0 / std::sqrt(2.0);
    test::near(normalized({largest, -largest, 0}), {diagonal, -diagonal, 0});
    test::near(normalized({0, smallest, smallest}), {0, diagonal, diagonal});

    const double infinity = std::numeric_limits<double>::infinity();
    const Vec3 invalid{0, std::numeric_limits<double>::quiet_NaN(), 0};
    test::check(!invalid.is_finite(), "A NaN component is invalid");
    test::throws<std::domain_error>([] { (void)normalized({}); });
    test::throws<std::domain_error>([&] { (void)(a / -0.0); });
    test::throws<std::invalid_argument>([&] { (void)normalized(invalid); });
    test::throws<std::invalid_argument>([&] { (void)(a / infinity); });
    test::throws<std::invalid_argument>([&] { (void)dot(a, invalid); });
    test::throws<std::overflow_error>([&] { (void)magnitude({largest, largest, 0}); });
    test::throws<std::overflow_error>([&] { (void)(a * largest); });
}
