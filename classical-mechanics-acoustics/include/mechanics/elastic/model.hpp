#pragma once
#include <cstddef>
#include <string>
#include <vector>

namespace mechanics::elastic {
struct ElasticMaterial {
    std::string name{"Illustrative brass"};
    double density{8500};             // kg/m^3
    double young_modulus{100e9};       // Pa
    double poisson_ratio{.34};
    double loss_factor{.0006};        // modal damping ratio = loss_factor/2
};
struct ClampedCircularPlate {
    ElasticMaterial material;
    double radius{.040};              // m
    double thickness{.0008};          // m
};
// An axisymmetric normal mode of the clamped plate, normalized to unit
// displacement at its centre. Shape data describe an elastic deformation.
struct AxisymmetricMode {
    double wavenumber{},modified_bessel_weight{},centre_normalization{};
    double modal_mass{},angular_frequency{},damping_ratio{},area_integral{};
};
struct VibrationalModel {
    ClampedCircularPlate plate;
    std::vector<AxisymmetricMode> modes;
};
struct VibrationalState {
    double time{};
    std::vector<double> displacements; // modal coordinates, m
    std::vector<double> momenta;       // modal momenta, kg m/s
};
struct NormalForcePulse {
    double start{.10},duration{.0005},impulse{.00001};
    // A centred, externally applied half-sine force pulse, not mallet contact.
};
void validate_plate(const ClampedCircularPlate&);
void validate_model(const VibrationalModel&);
void validate_state(const VibrationalModel&,const VibrationalState&);
double bending_rigidity(const ClampedCircularPlate&);
double pulse_force(const NormalForcePulse&,double time);
double kinetic_energy(const VibrationalModel&,const VibrationalState&);
double elastic_energy(const VibrationalModel&,const VibrationalState&);
double total_energy(const VibrationalModel&,const VibrationalState&);
}
