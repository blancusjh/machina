#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

namespace mechanics::math {

struct Vec3 {
    double x{}, y{}, z{};
    double& operator[](std::size_t i) { return i == 0 ? x : i == 1 ? y : z; }
    double operator[](std::size_t i) const { return i == 0 ? x : i == 1 ? y : z; }
    Vec3 operator+(Vec3 b) const { return {x+b.x, y+b.y, z+b.z}; }
    Vec3 operator-(Vec3 b) const { return {x-b.x, y-b.y, z-b.z}; }
    Vec3 operator-() const { return {-x,-y,-z}; }
    Vec3 operator*(double s) const { return {x*s,y*s,z*s}; }
    Vec3 operator/(double s) const { return *this*(1/s); }
    Vec3& operator+=(Vec3 b) { return *this = *this+b; }
};
inline Vec3 operator*(double s, Vec3 v) { return v*s; }
inline double dot(Vec3 a, Vec3 b) { return a.x*b.x+a.y*b.y+a.z*b.z; }
inline Vec3 cross(Vec3 a, Vec3 b) { return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x}; }
inline double norm(Vec3 v) { return std::sqrt(dot(v,v)); }
inline bool finite(Vec3 v) { return std::isfinite(v.x)&&std::isfinite(v.y)&&std::isfinite(v.z); }

// Hamilton quaternion; active body-to-world rotation. Identity is the default.
struct Quaternion {
    double w{1}, x{}, y{}, z{};
    Quaternion operator*(Quaternion b) const {
        return {w*b.w-x*b.x-y*b.y-z*b.z, w*b.x+x*b.w+y*b.z-z*b.y,
                w*b.y-x*b.z+y*b.w+z*b.x, w*b.z+x*b.y-y*b.x+z*b.w};
    }
    Quaternion conjugate() const { return {w,-x,-y,-z}; }
    double squared_norm() const { return w*w+x*x+y*y+z*z; }
    Quaternion normalized() const {
        double n = std::sqrt(squared_norm());
        if (!(n>0) || !std::isfinite(n)) throw std::invalid_argument("invalid orientation");
        return {w/n,x/n,y/n,z/n};
    }
    Vec3 rotate(Vec3 v) const {
        Vec3 u{x,y,z};
        return v + 2*cross(u, cross(u,v)+w*v);
    }
    static Quaternion axis_angle(Vec3 axis, double angle) {
        double n = norm(axis);
        if (!(n>0)) throw std::invalid_argument("zero rotation axis");
        double s = std::sin(angle/2)/n;
        return {std::cos(angle/2),axis.x*s,axis.y*s,axis.z*s};
    }
};

struct Tensor3 {
    std::array<double,9> values{};
    Vec3 operator*(Vec3 v) const {
        return {values[0]*v.x+values[1]*v.y+values[2]*v.z,
                values[3]*v.x+values[4]*v.y+values[5]*v.z,
                values[6]*v.x+values[7]*v.y+values[8]*v.z};
    }
};

struct DenseMatrix {
    std::size_t rows{}, columns{};
    std::vector<double> values;
    DenseMatrix(std::size_t r, std::size_t c): rows(r),columns(c),values(r*c) {}
    double& operator()(std::size_t r,std::size_t c) { return values[r*columns+c]; }
    double operator()(std::size_t r,std::size_t c) const { return values[r*columns+c]; }
};

// Partial pivoting, row scaling, explicit failure for singular systems.
// A and b are copied: solving never modifies callers' equation data.
std::vector<double> solve_linear_system(DenseMatrix A, std::vector<double> b);

} // namespace mechanics::math
