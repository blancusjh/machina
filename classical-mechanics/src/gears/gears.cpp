#include <algorithm>
#include <numbers>

#include <mechanics/gears/gears.hpp>

namespace mechanics::gears {

namespace {

constexpr unsigned gear_core_facets = 256;

}


Gear::Gear(std::string name, BodyId body, unsigned teeth, double module, double thickness,
           double density, Vec3 centre, double tooth_orientation, unsigned spokes)
    : name(std::move(name)), body(body), teeth(teeth), module(module), thickness(thickness),
      density(density), centre(centre), tooth_orientation(tooth_orientation), spokes(spokes) {
    if (this->name.empty() || teeth < 12 || !(module > 0) || !std::isfinite(module) ||
        !(thickness > 0) || !std::isfinite(thickness) || !(density > 0) ||
        !std::isfinite(density) || !math::finite(centre) || !std::isfinite(tooth_orientation))
        throw std::invalid_argument("a gear requires geometry and an explicit positive density");
}


std::vector<Vec3> Gear::outline() const {
    if (teeth < 12 || module <= 0 || !std::isfinite(module) || pressure_angle <= 0 ||
        pressure_angle >= 1 || !std::isfinite(pressure_angle) ||
        !std::isfinite(backlash_fraction) || backlash_fraction < 0 || backlash_fraction > .2)
        throw std::invalid_argument("invalid involute gear geometry");
    double pitch = pitch_radius(), base = pitch * std::cos(pressure_angle),
           root = pitch - 1.25 * module, tip = pitch + module;
    double lower = std::max(root, base),
           involute_at_pitch = std::tan(pressure_angle) - pressure_angle;
    auto half_width = [&](double radius) {
        double alpha = std::acos(std::min(1., base / radius));

        return std::numbers::pi / (2 * teeth) - backlash_fraction * module / (2 * pitch) +
               involute_at_pitch - (std::tan(alpha) - alpha);
    };
    std::vector<Vec3> edge;
    auto point = [&](double radius, double angle) {
        edge.push_back({radius * std::cos(angle), radius * std::sin(angle), 0});
    };
    double step = 2 * std::numbers::pi / teeth;
    constexpr unsigned samples = 8;

    for (unsigned tooth_index = 0; tooth_index < teeth; ++tooth_index) {
        double centre = tooth_index * step;
        point(root, centre - step / 2);

        if (root < base)
            point(root, centre - half_width(base));

        for (unsigned sample_index = 0; sample_index <= samples; ++sample_index) {
            double radius = lower + (tip - lower) * sample_index / samples;
            point(radius, centre - half_width(radius));
        }
        point(tip, centre);

        for (unsigned sample_index = 0; sample_index <= samples; ++sample_index) {
            double radius = tip - (tip - lower) * sample_index / samples;
            point(radius, centre + half_width(radius));
        }

        if (root < base)
            point(root, centre + half_width(base));
    }

    return edge;
}


math::RegionShape Gear::solid_shape() const {
    if (!std::isfinite(hub_extension) || hub_extension < 0)
        throw std::invalid_argument("invalid gear hub extension");
    double radius = pitch_radius(),
           bore = bore_radius > 0 ? bore_radius : std::min(.0035, radius * .16),
           inner = spokes ? radius - 3 * module
                          : (radius - 1.25 * module) * std::cos(std::numbers::pi / teeth);
    auto rim = math::solid_annulus(outline(), inner, thickness);
    std::vector<math::ConvexPrism> pieces = rim->pieces();

    if (!spokes) {
        auto core = math::solid_ring(bore, inner, thickness, gear_core_facets);
        pieces.insert(pieces.end(), core->pieces().begin(), core->pieces().end());
    }

    if (spokes) {
        double hub_radius = std::max(.006, radius * .25);
        auto hub = math::solid_ring(bore, hub_radius, thickness + 2 * hub_extension);
        pieces.insert(pieces.end(), hub->pieces().begin(), hub->pieces().end());
        double length = inner - hub_radius + .0004;

        for (unsigned spoke_index = 0; spoke_index < spokes; ++spoke_index) {
            auto spoke = math::solid_box({length, std::max(.0025, radius * .09), thickness * .78});
            auto prism = spoke->pieces().front();
            auto orientation =
                Quaternion::axis_angle({0, 0, 1}, 2 * std::numbers::pi * spoke_index / spokes);

            for (auto &vertex : prism.polygon)
                vertex = orientation.rotate(vertex + Vec3{hub_radius + length / 2 - .0002, 0, 0});
            pieces.push_back(std::move(prism));
        }
    }

    return std::make_shared<math::Region>(std::move(pieces));
}


IdealGearMesh gear_mesh(const Gear &gear_a, const Gear &gear_b, BodyId carrier, double angle_a,
                        double angle_b, double carrier_angle) {
    const double radius_a = gear_a.pitch_radius(), radius_b = gear_b.pitch_radius();
    const double rolling_constant =
        radius_a * (angle_a - carrier_angle) + radius_b * (angle_b - carrier_angle);
    return {gear_a.body, gear_b.body, carrier, radius_a, radius_b, rolling_constant};
}


PinAndSlot pin_and_slot(const ArborMount &pin, const ArborMount &slot, double pin_radius) {
    if (pin.carrier != slot.carrier)
        throw std::invalid_argument("pin and slot arbors require a common support");
    const Vec3 offset = pin.carrier == 0 ? slot.centre - pin.centre : slot.local - pin.local;
    if (offset.z != 0)
        throw std::invalid_argument("pin and slot arbors require a common axial plane");
    return {pin.body,   slot.body,          pin.carrier,
            pin_radius, math::norm(offset), std::atan2(offset.y, offset.x)};
}


GearTrain demonstration_train(double material_density) {
    GearTrainSpecification specification{material_density};
    specification.frame_region =
        math::solid_box({.28, .015, .10})->placed({-.015, -.054, -.010}, {});
    specification.body_names = {"frame", "Input shaft", "Compound shaft", "Output shaft"};
    specification.gears = {
        {"Input 24", 1, 24, .002, .004, material_density, {-.085, .020, 0}},
        {"Intermediate 48", 2, 48, .002, .004, material_density, {-.013, .020, 0}},
        {"Compound 12", 2, 12, .002, .006, material_density, {-.013, .020, .012}},
        {"Output 36", 3, 36, .002, .004, material_density, {.035, .020, .012}}};
    for (BodyId id = 1; id < specification.body_names.size(); ++id) {
        const auto gear = std::find_if(specification.gears.begin(), specification.gears.end(),
                                       [&](const auto &gear) {
                                           return gear.body == id;
                                       });
        const Vec3 centre{gear->centre.x, gear->centre.y, 0};
        specification.mounts.emplace(id, ArborMount{id, centre, 0, centre});
        specification.hinges.emplace_back(id, 0, centre, Vec3{0, 0, 1});
    }
    specification.gear_meshes = {{1, 2, 0, .024, .048, 0}, {2, 3, 0, .012, .036, 0}};
    specification.gears[1].tooth_orientation = std::numbers::pi / specification.gears[1].teeth;
    specification.gears[3].tooth_orientation = std::numbers::pi / specification.gears[3].teeth;
    specification.drive = 1;
    auto train = assemble_train(std::move(specification));
    // Initial motion satisfies both rolling relations. No scripted trajectories.
    train.initial_state =
        PhysicalState{{RestingBodyState{}, HingedBodyState{0, train.model.hinge_inertia(1) * 2},
                       HingedBodyState{0, -train.model.hinge_inertia(2)},
                       HingedBodyState{0, train.model.hinge_inertia(3) / 3}},
                      train.initial_state.time()};
    train.drive = 1;

    return train;
}


}
