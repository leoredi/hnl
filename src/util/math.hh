#pragma once

#include <cmath>

namespace hnl {

template<typename Object>
auto sqr(Object const& object) {
    return object * object;
}

template<typename Object>
auto cube(Object const& object) {
    return object * object * object;
}

inline auto linear_value(double min, double max, int step, int steps) {
    return min + (max - min) * step / steps;
}

inline auto log_value(double min, double max, int step, int steps) {
    return std::pow(10, linear_value(std::log10(min), std::log10(max), step, steps));
}

// HNL masses on a logarithmic grid from m_min to a maximum
struct Loop {
    Loop(double min, int steps_) : m_min(min), steps(steps_) {}
    double m_min;
    int steps;
    double mass(double max, int step) const {
        return log_value(m_min, max, step, steps);
    }
};

}
