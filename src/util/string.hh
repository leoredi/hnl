#pragma once

#include <string>
#include <type_traits>

namespace hnl {

// strict: the whole string has to be a number
template<typename Number>
bool parse(std::string const& string, Number& number) {
    try {
        std::size_t end = 0;
        if constexpr (std::is_integral_v<Number>) number = std::stoi(string, &end);
        else number = std::stod(string, &end);
        return end == string.size();
    } catch (...) {
        return false;
    }
}

}
