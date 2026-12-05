#pragma once

#include <mechanics/math/algebra/matrix.hpp>

namespace mechanics::numerics::linear_systems {

// Row scaling and partial pivoting; singular systems fail explicitly.
// Copies preserve the caller's equation data.
std::vector<double> solve_linear_system(math::DenseMatrix matrix, std::vector<double> rhs);


}
