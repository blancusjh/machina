#include <iostream>
#include <random>

#include <Eigen/Dense>
#include <Eigen/Geometry>

#include <mechanics/math/algebra/quaternion.hpp>
#include <mechanics/math/algebra/tensor.hpp>
#include <mechanics/numerics/linear_systems/gaussian_elimination.hpp>

int main() {
    using namespace mechanics::math;
    using mechanics::numerics::linear_systems::solve_linear_system;
    std::mt19937 rng(1996);
    std::normal_distribution<double> sample;

    for (int n = 1; n <= 20; ++n)
        for (int trial = 0; trial < 20; ++trial) {
            Eigen::MatrixXd B(n, n);
            Eigen::VectorXd b(n);

            for (int i = 0; i < n; ++i) {
                b[i] = sample(rng);

                for (int j = 0; j < n; ++j)
                    B(i, j) = sample(rng);
            }
            Eigen::MatrixXd A = B.transpose() * B + Eigen::MatrixXd::Identity(n, n) * .2;
            DenseMatrix matrix(n, n);
            std::vector<double> rhs(n);

            for (int i = 0; i < n; ++i) {
                rhs[i] = b[i];

                for (int j = 0; j < n; ++j)
                    matrix(i, j) = A(i, j);
            }
            const auto inverse = inverse_quadratic_form(matrix);
            const Eigen::MatrixXd expected_inverse = A.inverse();
            for (int i = 0; i < n; ++i)
                for (int j = 0; j < n; ++j)
                    if (std::abs(inverse(i, j) - expected_inverse(i, j)) > 1e-11)
                        return 10;
            auto x = solve_linear_system(matrix, rhs);
            Eigen::VectorXd reference = A.ldlt().solve(b);

            for (int i = 0; i < n; ++i)
                if (std::abs(x[i] - reference[i]) > 1e-10)
                    return 1;
            auto q = Quaternion::axis_angle({1, 2, 3}, sample(rng));
            Vec3 v{sample(rng), sample(rng), sample(rng)};
            Eigen::Quaterniond eq(q.w, q.x, q.y, q.z);
            auto expected = (eq * Eigen::Vector3d(v.x, v.y, v.z)).eval();
            auto actual = q.rotate(v);

            if (norm(actual - Vec3{expected.x(), expected.y(), expected.z()}) > 1e-12)
                return 2;
            Tensor3 tensor{{1, 2, 3, 4, 5, 6, 7, 8, 9}};
            Eigen::Matrix3d et;
            et << 1, 2, 3, 4, 5, 6, 7, 8, 9;
            auto product = (et * Eigen::Vector3d(v.x, v.y, v.z)).eval();

            if (norm(tensor * v - Vec3{product.x(), product.y(), product.z()}) > 1e-12)
                return 3;
        }
    for (int trial = 0; trial < 200; ++trial) {
        Eigen::Matrix3d matrix;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                matrix(i, j) = sample(rng);
        matrix = (matrix + matrix.transpose()).eval();
        Tensor3 tensor;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                tensor(i, j) = matrix(i, j);
        const auto actual = eigensystem(tensor);
        const Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> reference(matrix);
        for (int i = 0; i < 3; ++i) {
            Vec3 basis;
            basis[i] = 1;
            const auto axis = actual.axes.rotate(basis);
            if (std::abs(actual.values[i] - reference.eigenvalues()[i]) > 1e-12 ||
                norm(tensor * axis - actual.values[i] * axis) > 1e-12)
                return 7;
        }
        if (std::abs(actual.axes.squared_norm() - 1) > 1e-14)
            return 8;
    }
    // Repeated roots must remain accurate under arbitrary changes of basis.
    for (const double angle : {.1, .2, .3, .4, .5, .6, .7, .8, .9, 1.}) {
        const auto axis = Quaternion::axis_angle({1, 2, 3}, angle).rotate({0, 0, 1});
        for (const double coefficient : {-1., 1.}) {
            const auto tensor = 3 * identity() + coefficient * outer(axis, axis);
            const auto actual = eigensystem(tensor);
            for (int i = 0; i < 3; ++i) {
                Vec3 basis;
                basis[i] = 1;
                const auto eigenvector = actual.axes.rotate(basis);
                if (norm(tensor * eigenvector - actual.values[i] * eigenvector) > 1e-12)
                    return 9;
            }
        }
    }
    // Pivoting, scale separation, and explicit rank failure.
    DenseMatrix pivot(2, 2);
    pivot.values = {0, 2, 1, 3};
    auto x = solve_linear_system(pivot, {4, 7});

    if (std::abs(x[0] - 1) > 1e-12 || std::abs(x[1] - 2) > 1e-12)
        return 4;
    DenseMatrix scaled(2, 2);
    scaled.values = {1e-20, 0, 0, 1e20};
    x = solve_linear_system(scaled, {2e-20, 3e20});

    if (std::abs(x[0] - 2) > 1e-12 || std::abs(x[1] - 3) > 1e-12)
        return 5;
    bool rejected = false;
    DenseMatrix singular(2, 2);
    singular.values = {1, 2, 2, 4};
    try {
        solve_linear_system(singular, {1, 2});
    } catch (const std::runtime_error &) {
        rejected = true;
    }

    if (!rejected)
        return 6;
    std::cout << "400 seeded systems, quaternion/tensor comparisons, pivoting and singularity "
                 "checks passed\n";
}
