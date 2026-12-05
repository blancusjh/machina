#include <mechanics/numerics/plate_modes.hpp>
#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>

namespace mechanics::numerics {
namespace {
// Convergent power series are adequate for the supported range |x| <= 11.
// Keeping the range bounded avoids a general-purpose special-function library.
double bessel(double x,int order,bool modified) {
    double term=order?x/2:1,sum=term;
    for(int k=1;k<160;++k) {
        term*= (modified?1:-1)*x*x/(4*k*(k+order));sum+=term;
        if(std::abs(term)<1e-16*std::max(1.,std::abs(sum))) return sum;
    }
    throw std::runtime_error("Bessel series failed to converge");
}
double characteristic(double x) {
    return bessel(x,0,false)*bessel(x,1,true)+bessel(x,1,false)*bessel(x,0,true);
}
double root(double low,double high) {
    double left=characteristic(low);
    if(left*characteristic(high)>=0) throw std::runtime_error("plate mode root is not bracketed");
    for(int i=0;i<70;++i) {
        double mid=(low+high)/2,value=characteristic(mid);
        if(left*value<=0) high=mid;else {low=mid;left=value;}
    }
    return (low+high)/2;
}
template<class F> double integrate(F f) {
    constexpr int n=2048;double sum=f(0)+f(1);
    for(int i=1;i<n;++i) sum+=(i%2?4:2)*f(double(i)/n);
    return sum/(3*n);
}
}
double mode_shape(const elastic::AxisymmetricMode& m,double r) {
    if(!std::isfinite(r)||r<0||r>1) throw std::invalid_argument("radius outside plate");
    return (bessel(m.wavenumber*r,0,false)-m.modified_bessel_weight*bessel(m.wavenumber*r,0,true))/m.centre_normalization;
}
double mode_shape_derivative(const elastic::AxisymmetricMode& m,double r) {
    if(!std::isfinite(r)||r<0||r>1) throw std::invalid_argument("radius outside plate");
    return -m.wavenumber*(bessel(m.wavenumber*r,1,false)+m.modified_bessel_weight*bessel(m.wavenumber*r,1,true))/m.centre_normalization;
}
elastic::VibrationalModel analyse_modes(const elastic::ClampedCircularPlate& plate,std::size_t count) {
    elastic::validate_plate(plate);
    if(count<1||count>3) throw std::invalid_argument("prototype supports 1..3 axisymmetric modes");
    elastic::VibrationalModel model;model.plate=plate;
    double scale=std::sqrt(elastic::bending_rigidity(plate)/(plate.material.density*plate.thickness))/(plate.radius*plate.radius);
    for(std::size_t i=0;i<count;++i) {
        elastic::AxisymmetricMode m;
        m.wavenumber=root((i+.8)*std::numbers::pi,(i+1.2)*std::numbers::pi);
        m.modified_bessel_weight=bessel(m.wavenumber,0,false)/bessel(m.wavenumber,0,true);
        m.centre_normalization=1-m.modified_bessel_weight;
        m.angular_frequency=m.wavenumber*m.wavenumber*scale;m.damping_ratio=plate.material.loss_factor/2;
        double area=2*std::numbers::pi*plate.radius*plate.radius;
        m.modal_mass=plate.material.density*plate.thickness*area*integrate([&](double r){double shape=mode_shape(m,r);return r*shape*shape;});
        m.area_integral=area*integrate([&](double r){return r*mode_shape(m,r);});
        model.modes.push_back(m);
    }
    elastic::validate_model(model);return model;
}
}
