#include <cmath>
#include <stdexcept>

#include <mechanics/math/algebra/matrix.hpp>

namespace mechanics::math {

DenseMatrix inverse_quadratic_form(const DenseMatrix &form) {
    if (form.rows != form.columns)
        throw std::invalid_argument("a quadratic form is square");
    DenseMatrix inverse(form.rows, form.columns);
    for (std::size_t dimension = 0; dimension < form.rows; ++dimension) {
        std::vector<double> column(dimension);
        for (std::size_t row = 0; row < dimension; ++row)
            for (std::size_t inner = 0; inner < dimension; ++inner)
                if (form(inner, dimension) != 0)
                    column[row] += inverse(row, inner) * form(inner, dimension);
        double complement = form(dimension, dimension);
        for (std::size_t row = 0; row < dimension; ++row)
            complement -= form(dimension, row) * column[row];
        if (!(complement > 0) || !std::isfinite(complement))
            throw std::invalid_argument("the quadratic form must be positive definite");

        inverse(dimension, dimension) = 1 / complement;
        for (std::size_t row = 0; row < dimension; ++row) {
            if (column[row] == 0)
                continue;
            inverse(row, dimension) = inverse(dimension, row) = -column[row] / complement;
            for (std::size_t inner = 0; inner < dimension; ++inner)
                if (column[inner] != 0)
                    inverse(row, inner) += column[row] * column[inner] / complement;
        }
    }
    return inverse;
}

}
