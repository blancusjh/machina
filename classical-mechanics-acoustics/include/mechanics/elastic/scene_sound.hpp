#pragma once
#include <mechanics/elastic/model.hpp>
#include <mechanics/mechanisms/gears.hpp>
#include <mechanics/acoustics/model.hpp>

namespace mechanics::elastic {
struct SimplySupportedPlate {
    ElasticMaterial material{"Illustrative bronze",8800,100e9,.34,.004};
    double width{.184},height{.314},thickness{.002};
};
struct RectangularBendingMode {
    unsigned horizontal{},vertical{};
    double modal_mass{},angular_frequency{},damping_ratio{},area_integral{};
};
struct ToothBeam {
    double young_modulus{},face_width{},tooth_width{},length{};
};
struct ElasticGearMesh {
    std::string name;
    IdealGearMesh rolling;
    unsigned first_teeth{};
    double phase_origin{}; // tooth orientation relative to the line of centres, cycles
    ToothBeam first_tooth,second_tooth;
    double reduced_mass{},pressure_angle{.3490658503988659};
    double contact_ratio{},damping_ratio{.03},entry_fraction{.015};
    // Axial load transfer due to small mounting misalignment (radians).
    double axial_misalignment{.02};
};
struct LocalMeshState {double displacement{},momentum{};};
struct GearSoundModel {
    SimplySupportedPlate cover;
    std::vector<RectangularBendingMode> cover_modes;
    std::vector<ElasticGearMesh> meshes;
    std::vector<ArborMount> mounts;
    std::vector<RotatingBody> rotors;
    acoustics::AcousticMedium air;
    acoustics::AxialListener listener;
};
struct GearSceneSound : GearSoundModel {explicit GearSceneSound(const GearTrain&);};
struct GearSoundState {
    double time{};
    std::vector<LocalMeshState> meshes;
    std::vector<double> cover_displacements,cover_momenta;
};
double tooth_stiffness(const ToothBeam&);
double mesh_stiffness(const ElasticGearMesh&,double tooth_phase);
double tooth_phase(const ElasticGearMesh&,const PhysicalState&);
double tooth_passing_rate(const GearSoundModel&,const ElasticGearMesh&,const PhysicalState&);
double bending_rigidity(const SimplySupportedPlate&);
double cover_mode_shape(const SimplySupportedPlate&,const RectangularBendingMode&,Vec3 position);
double vibrational_energy(const GearSoundModel&,const GearSoundState&,const PhysicalState&);
void validate_model(const GearSoundModel&);
void validate_state(const GearSoundModel&,const GearSoundState&);
}
