#pragma once
#include <mechanics/presentation/mesh.hpp>

namespace mechanics::presentation {
// Presentation dimensions reconstructed from gear and pointer attachments.
// These descriptions never change physical state or numerical constraints.
struct ShaftGeometry {
    BodyId body{};
    double lower{},upper{},radius{.0011},inner_radius{};
    int lower_group{2},upper_group{2};
};
std::vector<ShaftGeometry> shaft_geometry(const GearTrain&);
std::vector<RoundBore> cover_bores(const GearTrain&,const std::vector<ShaftGeometry>&,bool front);
}
