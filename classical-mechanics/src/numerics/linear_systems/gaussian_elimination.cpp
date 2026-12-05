#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

#include <mechanics/numerics/linear_systems/gaussian_elimination.hpp>

namespace mechanics::numerics::linear_systems {

using math::DenseMatrix;

namespace {

// Reject pivots at the roundoff scale after normalizing each matrix row.
constexpr double relative_pivot_threshold = 64 * std::numeric_limits<double>::epsilon();

}


std::vector<double> solve_linear_system(DenseMatrix matrix, std::vector<double> rhs) {
    const auto dimension = matrix.rows;

    if (matrix.columns != dimension || rhs.size() != dimension)
        throw std::invalid_argument("linear system dimensions");

    for (std::size_t row = 0; row < dimension; ++row) {
        double row_scale = 0;

        for (std::size_t column = 0; column < dimension; ++column) {
            if (!std::isfinite(matrix(row, column)))
                throw std::invalid_argument("nonfinite matrix");
            row_scale = std::max(row_scale, std::abs(matrix(row, column)));
        }

        if (!(row_scale > 0) || !std::isfinite(rhs[row]))
            throw std::runtime_error("singular or nonfinite linear system");

        for (std::size_t column = 0; column < dimension; ++column)
            matrix(row, column) /= row_scale;
        rhs[row] /= row_scale;
    }

    for (std::size_t pivot_column = 0; pivot_column < dimension; ++pivot_column) {
        std::size_t pivot_row = pivot_column;

        for (std::size_t row = pivot_column + 1; row < dimension; ++row)
            if (std::abs(matrix(row, pivot_column)) > std::abs(matrix(pivot_row, pivot_column)))
                pivot_row = row;

        if (std::abs(matrix(pivot_row, pivot_column)) < relative_pivot_threshold)
            throw std::runtime_error("rank deficient constraint system");

        if (pivot_row != pivot_column) {
            for (std::size_t column = 0; column < dimension; ++column)
                std::swap(matrix(pivot_column, column), matrix(pivot_row, column));
            std::swap(rhs[pivot_column], rhs[pivot_row]);
        }

        for (std::size_t row = pivot_column + 1; row < dimension; ++row) {
            double multiplier = matrix(row, pivot_column) / matrix(pivot_column, pivot_column);

            for (std::size_t column = pivot_column + 1; column < dimension; ++column)
                matrix(row, column) -= multiplier * matrix(pivot_column, column);
            matrix(row, pivot_column) = 0;
            rhs[row] -= multiplier * rhs[pivot_column];
        }
    }
    std::vector<double> solution(dimension);

    for (std::size_t row = dimension; row-- > 0;) {
        double residual = rhs[row];

        for (std::size_t column = row + 1; column < dimension; ++column)
            residual -= matrix(row, column) * solution[column];
        solution[row] = residual / matrix(row, row);

        if (!std::isfinite(solution[row]))
            throw std::runtime_error("nonfinite linear solution");
    }

    return solution;
}


}
