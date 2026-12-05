#pragma once

#include <cstddef>
#include <vector>

namespace mechanics::math {

// A rectangular real array with row-major storage and indexed entry access.
// This representation does not select a method for solving equations.
struct DenseMatrix {
    std::size_t rows{}, columns{};
    std::vector<double> values;

    DenseMatrix(std::size_t row, std::size_t column)
        : rows(row), columns(column), values(row * column) {}

    double &operator()(std::size_t row, std::size_t column) {
        return values[row * columns + column];
    }

    double operator()(std::size_t row, std::size_t column) const {
        return values[row * columns + column];
    }
};


// Inverse of a positive symmetric quadratic form, by the Schur block identity.
DenseMatrix inverse_quadratic_form(const DenseMatrix &form);
}
