#include <mechanics/math/algebra.hpp>
#include <algorithm>
#include <limits>

namespace mechanics::math {
std::vector<double> solve_linear_system(DenseMatrix A,std::vector<double> b) {
    const auto n=A.rows;
    if(A.columns!=n||b.size()!=n) throw std::invalid_argument("linear system dimensions");
    for(std::size_t i=0;i<n;++i) {
        double s=0;
        for(std::size_t j=0;j<n;++j) {
            if(!std::isfinite(A(i,j))) throw std::invalid_argument("nonfinite matrix");
            s=std::max(s,std::abs(A(i,j)));
        }
        if(!(s>0)||!std::isfinite(b[i])) throw std::runtime_error("singular or nonfinite linear system");
        for(std::size_t j=0;j<n;++j) A(i,j)/=s;
        b[i]/=s;
    }
    for(std::size_t k=0;k<n;++k) {
        std::size_t p=k;
        for(std::size_t i=k+1;i<n;++i) if(std::abs(A(i,k))>std::abs(A(p,k))) p=i;
        if(std::abs(A(p,k))<64*std::numeric_limits<double>::epsilon())
            throw std::runtime_error("rank deficient constraint system");
        if(p!=k) { for(std::size_t j=0;j<n;++j) std::swap(A(k,j),A(p,j)); std::swap(b[k],b[p]); }
        for(std::size_t i=k+1;i<n;++i) {
            double a=A(i,k)/A(k,k);
            for(std::size_t j=k+1;j<n;++j) A(i,j)-=a*A(k,j);
            A(i,k)=0; b[i]-=a*b[k];
        }
    }
    std::vector<double> x(n);
    for(std::size_t i=n;i-- >0;) {
        double r=b[i];
        for(std::size_t j=i+1;j<n;++j) r-=A(i,j)*x[j];
        x[i]=r/A(i,i);
        if(!std::isfinite(x[i])) throw std::runtime_error("nonfinite linear solution");
    }
    return x;
}
}
