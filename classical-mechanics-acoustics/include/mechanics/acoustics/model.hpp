#pragma once
#include <mechanics/elastic/model.hpp>

namespace mechanics::acoustics {
struct AcousticMedium {double density{1.2},sound_speed{343};};
struct AxialListener {double distance{1};};
// Linear, on-axis, far-field radiation into one half-space from a plate in
// an infinite rigid baffle. Fluid loading and radiation feedback are omitted.
struct BaffledPlateRadiation {AcousticMedium medium;AxialListener listener;};
void validate_model(const BaffledPlateRadiation&,const elastic::VibrationalModel&);
double propagation_delay(const BaffledPlateRadiation&);
// Pressure in Pa at reception time source.time + propagation_delay(model).
double radiated_pressure(const BaffledPlateRadiation&,const elastic::VibrationalModel&,
    const elastic::VibrationalState&,const std::vector<double>& generalized_forces={});
}
