#pragma once

#include <array>
#include <map>
#include <ostream>
#include <utility>
#include <vector>

#include <boost/range/adaptor/indexed.hpp>

namespace hnl {

template<typename Element>
auto& operator+=(std::vector<Element>& one, std::vector<Element> const& two) {
    one.insert(one.end(), two.begin(), two.end());
    return one;
}

template<typename Element>
auto operator+(std::vector<Element> one, std::vector<Element> const& two) {
    return one += two;
}

// adds the values of equal keys
template<typename First, typename Second>
std::map<First, Second>& operator+=(std::map<First, Second>& left, std::map<First, Second> const& right) {
    for (auto const& pair : right) left[pair.first] += pair.second;
    return left;
}

template<typename Key_, typename Value_>
auto& operator<<(std::ostream& stream, std::pair<Key_, Value_> const& pair) {
    return stream << '(' << pair.first << ", " << pair.second << ')';
}

template<typename Element, size_t size>
auto& operator<<(std::ostream& stream, std::array<Element, size> const& container) {
    for (auto const& element : boost::adaptors::index(container)) stream << '\n' << element.index() << ": " << element.value();
    return stream;
}

template<typename Key, typename Value>
auto & operator<<(std::ostream& stream, std::map<Key, Value> const& map) {
    for (auto const& pair : map) stream << '\n' << pair.first << ": " << pair.second;
    return stream;
}

template<typename Element, template <typename, typename = std::allocator<Element>> class Container>
auto & operator<<(std::ostream& stream, Container<Element> const& container) {
    for (auto const& element : boost::adaptors::index(container)) stream << '\n' << element.index() << ": " << element.value();
    return stream;
}

}
