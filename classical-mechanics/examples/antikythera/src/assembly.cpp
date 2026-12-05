#include <algorithm>
#include <numbers>

#include <antikythera/antikythera.hpp>

namespace mechanics::examples {

namespace {

constexpr double coaxial_cover_bore_distance_tolerance = 1e-8; // m

}


template <class Train>
std::vector<RoundBore> specification_cover_bores(const Train &train,
                                                 const std::map<BodyId, ShaftGeometry> &shafts,
                                                 bool front) {
    std::vector<RoundBore> holes;

    for (const auto &attachment : train.pointers) {
        if (attachment.front != front)
            continue;

        const auto &mount = train.mounts.at(attachment.body);

        if (mount.carrier != 0)
            throw std::invalid_argument("cover bearing cannot follow a carried arbor");
        auto centre = mount.centre;
        centre.z = 0;
        double radius = shafts.at(attachment.body).radius + .0004;
        auto existing = std::find_if(holes.begin(), holes.end(), [&](const RoundBore &h) {
            return math::norm(h.centre - centre) < coaxial_cover_bore_distance_tolerance;
        });

        if (existing == holes.end())
            holes.push_back({centre, radius});
        else
            existing->radius = std::max(existing->radius, radius);
    }

    return holes;
}


namespace {

math::RegionShape shifted(const math::RegionShape &shape, Vec3 offset) {
    if (math::norm(offset) == 0)
        return shape;
    auto pieces = shape->pieces();

    for (auto &p : pieces) {
        for (auto &v : p.polygon) {
            v.x += offset.x;
            v.y += offset.y;
        }
        p.lower += offset.z;
        p.upper += offset.z;
    }

    return std::make_shared<math::Region>(std::move(pieces));
}


math::RegionShape pointer(double length, double tail, double width, double tip, double bore) {
    std::vector<Vec3> edge = {
        {-width, -tail, 0},           {width, -tail, 0}, {width * .7, 0, 0}, {tip, length, 0},
        {0, length + width * 1.2, 0}, {-tip, length, 0}, {-width * .7, 0, 0}};

    return math::solid_annulus(edge, bore, .0008);
}


}


std::vector<Solid> assembly_solids(Specification &train) {
    auto solids = gears::assembly_solids(train);
    auto add = [&](std::string name, math::RegionShape shape, Vec3 centre,
                   std::optional<BodyId> body = {}, double orientation = 0, Vec3 offset = {},
                   Quaternion frame = {}, double sign = 1) {
        Solid solid{std::move(name), shifted(shape, offset)};
        solid.set_centre(centre);
        solid.set_rotor(body.value_or(0));
        solid.set_orientation(orientation);
        solid.set_frame(frame);
        solid.set_motion_sign(sign);

        if (body && train.mounts.contains(*body)) {
            const auto &mount = train.mounts.at(*body);

            if (mount.carrier != 0) {
                const auto &parent = train.mounts.at(mount.carrier);

                if (parent.carrier != 0)
                    throw std::invalid_argument(
                        "nested orbiting arbors need a multibody position model");
                solid.set_carrier(mount.carrier);
                solid.set_orbit_offset(mount.local);
                solid.set_centre({parent.centre.x, parent.centre.y, solid.centre().z});
            }
        }
        solids.push_back(std::move(solid));
    };
    auto shafts = shaft_geometry(train);
    for (bool front : {true, false}) {
        auto bores = specification_cover_bores(train, shafts, front);
        add(front ? "front cover" : "back cover", solid_perforated_plate(.184, .314, .002, bores),
            {0, 0, front ? .044 : -.044});

        for (std::size_t index = 0; index < bores.size(); ++index) {
            auto centre = bores[index].centre;
            centre.z = front ? .0453 : -.0453;
            add(std::string(front ? "front" : "back") + " bearing " + std::to_string(index),
                math::solid_ring(bores[index].radius, bores[index].radius + .00055, .0004), centre);
        }
    }
    add("calendar ring", math::solid_ring(.0713, .084, .0018, 256), {0, 0, .046});
    const auto drive = train.mounts.at(train.drive).centre;
    const Vec3 crank{drive.x + .0052, drive.y, .0212};
    auto lateral = Quaternion::axis_angle({0, 1, 0}, std::numbers::pi / 2);

    for (int side : {-1, 1}) {
        if (side > 0)
            add("right wall",
                solid_perforated_plate(.10, .330, .008, {{{-crank.z, crank.y, 0}, .0021}}),
                {.096, 0, 0}, {}, 0, {}, lateral);
        else
            add("left wall", math::solid_box({.008, .330, .10}), {-.096, 0, 0});
        add(side > 0 ? "top wall" : "bottom wall", math::solid_box({.184, .008, .10}),
            {0, side * .161, 0});

        for (int face : {-1, 1}) {
            add("case cross strip", math::solid_box({.204, .007, .008}),
                {0, side * .165, face * .050});
            add("case side strip", math::solid_box({.007, .337, .008}),
                {side * .100, 0, face * .050});
        }
    }

    for (const auto &attachment : train.pointers) {
        auto centre = train.mounts.at(attachment.body).centre;
        double bore = shafts[attachment.body].inner_radius;

        if (attachment.kind == PointerKind::solar) {
            centre.z = attachment.axial_position;
            add("Sun hand", pointer(.0825, .014, .0016, .00055, bore), centre, attachment.body);
            add("Sun emblem", math::solid_ring(0, .0032, .0064), centre, attachment.body, 0,
                {0, .050, .001});
            add("Sun tip", math::solid_ring(0, .0015, .003), centre, attachment.body, 0,
                {0, .076, .0015});
            add("Sun centre cap", math::solid_ring(0, .0042, .0024), {0, 0, centre.z + .001},
                attachment.body);

            for (int ray_index = 0; ray_index < 12; ++ray_index) {
                double ray = 2 * std::numbers::pi * ray_index / 12;
                add("Sun ray " + std::to_string(ray_index), pointer(.0024, 0, .0007, 0, 0), centre,
                    attachment.body, ray - std::numbers::pi / 2,
                    {-.050 * std::cos(ray), .050 * std::sin(ray) + .0034, .001});
            }
        } else if (attachment.kind == PointerKind::lunar) {
            centre.z = attachment.axial_position;
            add("Moon hand", pointer(.068, .010, .0013, .00045, bore), centre, attachment.body);
            add("Moon phase ball", math::solid_ring(0, .0043, .0086), centre, attachment.body, 0,
                {0, .036, .0032});
        } else {
            bool long_hand = attachment.kind == PointerKind::rear_long;
            double length = long_hand ? .071 : .0108;
            centre.z = attachment.axial_position;
            add(attachment.name + " hand",
                math::solid_box({long_hand ? .0012 : .0008, length, .001}), centre, attachment.body,
                0, {0, length / 2, 0});
            add(attachment.name + " cap", math::solid_ring(bore, .0026, .002),
                {centre.x, centre.y, centre.z - .002}, attachment.body);

            if (long_hand)
                add(attachment.name + " follower envelope",
                    math::solid_ring(.044 - .0018, .072 + .0018, .0015, 128),
                    {centre.x, centre.y, -.050}, attachment.body);
        }
    }
    const auto &coupling = train.pin_and_slots.front();
    auto centre = train.mounts.at(coupling.pin()).centre;
    centre.z = .0097;
    add("eccentric pin", math::solid_ring(0, .0008, .0014), centre, coupling.pin(), 0,
        {coupling.pin_radius(), 0, 0});
    centre = train.mounts.at(coupling.slot()).centre;
    centre.z = .0095;

    for (int side : {-1, 1})
        add("slot rail " + std::to_string(side), math::solid_box({.0105, .00045, .0006}), centre,
            coupling.slot(), 0, {.00775, side * .0011, 0});
    Gear pinion{"drive pinion", train.drive, 20, .0005, .0018, 8800, {drive.x, drive.y, .0264}};
    add(pinion.name, pinion.solid_shape(), pinion.centre, train.drive);
    const BodyId crank_body = train.body_names.size();
    train.body_names.push_back("crank");
    train.hinges.emplace_back(crank_body, 0, crank, Vec3{1, 0, 0});
    train.gear_meshes.emplace_back(train.drive, crank_body, 0, .005, .005, 0);
    auto side = [&](const char *name, math::RegionShape shape, Vec3 offset) {
        add(name, shape, crank, crank_body, 0, offset, lateral, 1);
    };
    side("side transmission disc", math::solid_ring(0, .0062, .0016), {0, 0, .0019});

    for (int ray_index = 0; ray_index < 20; ++ray_index)
        add("side transmission tooth " + std::to_string(ray_index),
            math::solid_box({.0008, .0009, .0011}), crank, crank_body,
            2 * std::numbers::pi * ray_index / 20, {0, .0052, .00095}, lateral, 1);
    side("crank shaft", math::solid_ring(0, .0016, .038), {0, 0, .021});
    side("crank wheel", math::solid_ring(0, .017, .007), {0, 0, .042});
    side("crank rim", math::solid_ring(.0156, .0184, .0012, 256), {0, 0, .0455});
    side("crank grip", math::solid_ring(0, .0023, .013), {0, .011, .051});
    side("crank grip end", math::solid_ring(0, .0034, .0068), {0, .011, .058});
    add("crank bearing", math::solid_ring(.0018, .0042, .0012), {.1012, crank.y, crank.z}, {}, 0,
        {}, lateral);
    return solids;
}


std::vector<RoundBore> cover_bores(const Antikythera &train,
                                   const std::map<BodyId, ShaftGeometry> &shafts, bool front) {
    return specification_cover_bores(train, shafts, front);
}

}
