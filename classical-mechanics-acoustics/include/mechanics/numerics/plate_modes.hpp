#pragma once
#include <mechanics/elastic/model.hpp>

namespace mechanics::numerics {
// Numerical modal analysis of the axisymmetric clamped Kirchhoff-Love plate.
elastic::VibrationalModel analyse_modes(const elastic::ClampedCircularPlate&,std::size_t count=3);
double mode_shape(const elastic::AxisymmetricMode&,double normalized_radius);
double mode_shape_derivative(const elastic::AxisymmetricMode&,double normalized_radius);
}
