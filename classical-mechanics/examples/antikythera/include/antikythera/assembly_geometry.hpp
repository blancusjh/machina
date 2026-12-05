#pragma once

#include <antikythera/antikythera.hpp>

namespace mechanics::presentation {

struct ShaftPresentation {
    gears::ShaftGeometry geometry;
    int lower_group{2}, upper_group{2};
};


ShaftPresentation present_shaft(const Antikythera &train, const ShaftGeometry &shaft);


double pointer_plane(const Antikythera &train, BodyId body);


double back_pointer_plane(const Antikythera &train, const Dial &dial);

}
