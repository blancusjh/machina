#pragma once
#include <mechanics/elastic/model.hpp>

namespace mechanics::numerics {
struct DampedModalExact {};
// Exact for uncoupled underdamped linear modes with constant generalized
// forces over dt. A varying pulse is sampled by the caller, not by the law.
elastic::VibrationalState evolve_step(const elastic::VibrationalModel&,const elastic::VibrationalState&,
    double dt,const std::vector<double>& generalized_forces={},DampedModalExact={});
}
