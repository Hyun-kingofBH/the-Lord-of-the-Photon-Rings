#include <array>
#include <string_view>

struct RayType {
    std::string_view name;
    double A;
    double B;
};

constexpr std::array<RayType, 6> rays{{
    {"escape",               0.069,       0.0},
    {"capture",              0.03,        0.0},
    {"escape_through_ergo", -0.029,       0.0},
    {"inclined_near_crit",   0.017839523601873204,  0.051515602833596463}, //1e-7 M off from the critical boundary
    {"prograde_crit",       -0.02816849,  0.0},
    {"retrograde_crit",      0.06778811,  0.0},
}};

const std::array<double, 10> dlambdas{{
    0.00001, 0.00002, 0.00005, 0.0001, 0.0002, 0.0005, 0.001, 0.002, 0.005, 0.01}};