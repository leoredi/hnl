#pragma once

#include <boost/range/irange.hpp>

namespace hnl {

template<typename Integer>
auto irange(Integer integer) {
    return boost::irange(static_cast<Integer>(0), integer);
}

}
