#include <mechanics/math/algebra.hpp>
#include <Eigen/Dense>
#include <Eigen/Geometry>
#include <iostream>
#include <random>

int main() {
    using namespace mechanics::math;
    std::mt19937 rng(1996); std::normal_distribution<double> sample;
    for(int n=1;n<=20;++n) for(int trial=0;trial<20;++trial) {
        Eigen::MatrixXd B(n,n); Eigen::VectorXd b(n);
        for(int i=0;i<n;++i) { b[i]=sample(rng); for(int j=0;j<n;++j) B(i,j)=sample(rng); }
        Eigen::MatrixXd A=B.transpose()*B+Eigen::MatrixXd::Identity(n,n)*.2;
        DenseMatrix matrix(n,n); std::vector<double> rhs(n);
        for(int i=0;i<n;++i) { rhs[i]=b[i]; for(int j=0;j<n;++j) matrix(i,j)=A(i,j); }
        auto x=solve_linear_system(matrix,rhs); Eigen::VectorXd reference=A.ldlt().solve(b);
        for(int i=0;i<n;++i) if(std::abs(x[i]-reference[i])>1e-10) return 1;
        auto q=Quaternion::axis_angle({1,2,3},sample(rng)); Vec3 v{sample(rng),sample(rng),sample(rng)};
        Eigen::Quaterniond eq(q.w,q.x,q.y,q.z); auto expected=(eq*Eigen::Vector3d(v.x,v.y,v.z)).eval();
        auto actual=q.rotate(v);
        if(norm(actual-Vec3{expected.x(),expected.y(),expected.z()})>1e-12) return 2;
        Tensor3 tensor{{1,2,3,4,5,6,7,8,9}}; Eigen::Matrix3d et; et<<1,2,3,4,5,6,7,8,9;
        auto product=(et*Eigen::Vector3d(v.x,v.y,v.z)).eval();
        if(norm(tensor*v-Vec3{product.x(),product.y(),product.z()})>1e-12) return 3;
    }
    // Pivoting, scale separation, and explicit rank failure.
    DenseMatrix pivot(2,2); pivot.values={0,2,1,3};
    auto x=solve_linear_system(pivot,{4,7}); if(std::abs(x[0]-1)>1e-12||std::abs(x[1]-2)>1e-12) return 4;
    DenseMatrix scaled(2,2); scaled.values={1e-20,0,0,1e20};
    x=solve_linear_system(scaled,{2e-20,3e20}); if(std::abs(x[0]-2)>1e-12||std::abs(x[1]-3)>1e-12) return 5;
    bool rejected=false; DenseMatrix singular(2,2); singular.values={1,2,2,4};
    try { solve_linear_system(singular,{1,2}); } catch(const std::runtime_error&) { rejected=true; }
    if(!rejected) return 6;
    std::cout<<"400 seeded systems, quaternion/tensor comparisons, pivoting and singularity checks passed\n";
}
