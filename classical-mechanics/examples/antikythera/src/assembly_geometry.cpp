#include <algorithm>
#include <limits>
#include <stdexcept>

#include <antikythera/assembly_geometry.hpp>

namespace mechanics::presentation {

ShaftPresentation present_shaft(const Antikythera &train, const ShaftGeometry &shaft) {
    ShaftPresentation result{shaft};
    double lower = std::numeric_limits<double>::infinity();
    double upper = -std::numeric_limits<double>::infinity();

    auto attach = [&](double lower_end, double upper_end, int group) {
        if (lower_end < lower) {
            lower = lower_end;
            result.lower_group = group;
        }

        if (upper_end > upper) {
            upper = upper_end;
            result.upper_group = group;
        }
    };

    for (const auto &gear : train.gears)
        if (gear.body == shaft.body)
            attach(gear.centre.z - gear.thickness / 2 - .0008,
                   gear.centre.z + gear.thickness / 2 + .0008, gear.centre.z > 0 ? 1 : 3);

    for (const auto &attachment : train.pointers)
        if (attachment.body == shaft.body)
            attach(attachment.shaft_lower, attachment.shaft_upper, attachment.front ? 0 : 4);

    if (!train.pointers.empty() && train.drive == shaft.body)
        attach(.0246, .0282, 1);

    const auto &mount = train.mounts.at(shaft.body);

    if (mount.carrier != 0) {
        double plane = -std::numeric_limits<double>::infinity();

        for (const auto &gear : train.gears)
            if (gear.body == mount.carrier && gear.centre.z < lower)
                plane = std::max(plane, gear.centre.z + gear.thickness / 2);

        if (std::isfinite(plane))
            attach(plane + .0001, plane + .0013, plane > 0 ? 1 : 3);
    }

    return result;
}


double pointer_plane(const Antikythera &train, BodyId body) {
    const auto attachment = std::find_if(train.pointers.begin(), train.pointers.end(),
                                         [body](const PointerAssembly &pointer) {
                                             return pointer.body == body;
                                         });

    if (attachment == train.pointers.end())
        throw std::invalid_argument("pointer has no physical attachment");

    return attachment->axial_position;
}


double back_pointer_plane(const Antikythera &train, const Dial &dial) {
    return pointer_plane(train, dial.body);
}

}
