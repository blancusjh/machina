#pragma once

#include <mechanics/gears/gears.hpp>
#include <mechanics/math/geometry/perforated_plate.hpp>

namespace mechanics::gears {

struct ShaftGeometry {
    BodyId body{};
    double lower{}, upper{}, radius{.0011}, inner_radius{};
};


using math::RoundBore;
using math::solid_perforated_plate;


std::map<BodyId, ShaftGeometry> shaft_geometry(const GearTrain &);


std::map<BodyId, ShaftGeometry> shaft_geometry(const GearTrainSpecification &);


double gear_hub_bore(const GearTrain &, const std::map<BodyId, ShaftGeometry> &, const Gear &);


double gear_hub_radius(const GearTrain &, const std::map<BodyId, ShaftGeometry> &, const Gear &);
}

namespace mechanics {

using gears::ShaftGeometry;
using gears::RoundBore;
using gears::shaft_geometry;
using gears::gear_hub_bore;
using gears::gear_hub_radius;
using gears::solid_perforated_plate;

}
