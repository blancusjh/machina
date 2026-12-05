#include <algorithm>
#include <functional>
#include <limits>
#include <numbers>
#include <set>

#include <mechanics/gears/assembly.hpp>

namespace mechanics::gears {

namespace {

constexpr double coaxial_arbor_distance_tolerance = 1e-8; // m

}


template <class Train> std::map<BodyId, ShaftGeometry> train_shaft_geometry(const Train &train) {
    std::map<BodyId, ShaftGeometry> shafts;

    for (const auto &[id, mount] : train.mounts) {
        shafts[id].body = id;
        shafts[id].lower = std::numeric_limits<double>::infinity();
        shafts[id].upper = -std::numeric_limits<double>::infinity();
    }
    auto attach = [&](BodyId body, double lower, double upper) {
        auto &shaft = shafts.at(body);
        shaft.lower = std::min(shaft.lower, lower);
        shaft.upper = std::max(shaft.upper, upper);
    };

    for (const auto &gear : train.gears)
        attach(gear.body, gear.centre.z - gear.thickness / 2 - .0008,
               gear.centre.z + gear.thickness / 2 + .0008);

    for (const auto &attachment : train.shaft_attachments)
        attach(attachment.body, attachment.lower, attachment.upper);


    for (const auto &[body_id, mount] : train.mounts)
        if (mount.carrier != 0) {
            // Carried studs reach the front face of their carrier wheel.
            double plane = -std::numeric_limits<double>::infinity();

            for (const auto &gear : train.gears)
                if (gear.body == mount.carrier && gear.centre.z < shafts.at(mount.body).lower)
                    plane = std::max(plane, gear.centre.z + gear.thickness / 2);

            if (std::isfinite(plane))
                attach(mount.body, plane + .0001, plane + .0013);
        }
    // The shaft reaching the furthest front outlet passes inside shorter tubes.
    std::set<BodyId> assigned;

    for (const auto &[body_id, mount] : train.mounts) {
        if (assigned.contains(mount.body) || mount.carrier != 0)
            continue;
        std::vector<BodyId> coaxial;

        for (const auto &[other_id, other] : train.mounts)
            if ((other.carrier == 0) &&
                math::norm(other.centre - mount.centre) < coaxial_arbor_distance_tolerance)
                coaxial.push_back(other.body);
        std::sort(coaxial.begin(), coaxial.end(), [&](BodyId first, BodyId second) {
            return shafts[first].upper > shafts[second].upper;
        });

        for (std::size_t index = 0; index < coaxial.size(); ++index) {
            auto &shaft = shafts[coaxial[index]];
            assigned.insert(coaxial[index]);

            if (coaxial.size() > 1) {
                shaft.radius = .00065 + .00045 * index;
                shaft.inner_radius = index ? shaft.radius - .00030 : 0;
            }
        }
    }

    for (auto &[first_id, first] : shafts)
        for (const auto &[second_id, second] : shafts) {
            const auto &first_mount = train.mounts.at(first.body);
            const auto &second_mount = train.mounts.at(second.body);

            if (first.body == second.body || first_mount.carrier != second_mount.carrier ||
                std::max(first.lower, second.lower) >= std::min(first.upper, second.upper))
                continue;
            auto delta = first_mount.centre - second_mount.centre;
            delta.z = 0;
            double distance = math::norm(delta);

            if (distance > coaxial_arbor_distance_tolerance)
                first.radius = std::min(first.radius, (distance - .0002) / 2);
        }

    for (const auto &[shaft_id, shaft] : shafts)
        if (!std::isfinite(shaft.lower) || !std::isfinite(shaft.upper) ||
            shaft.upper <= shaft.lower || shaft.radius <= shaft.inner_radius)
            throw std::invalid_argument("shaft has no valid attachments");

    return shafts;
}


template <class Train>
double train_gear_hub_bore(const Train &train, const std::map<BodyId, ShaftGeometry> &shafts,
                           const Gear &gear) {
    double radius = shafts.at(gear.body).inner_radius;
    double lower = gear.centre.z + gear.thickness / 2 + .00015, upper = lower + .0007;

    for (const auto &[other_id, other] : shafts) {
        if (other.body == gear.body || train.mounts.at(other.body).carrier != 0 ||
            train.mounts.at(gear.body).carrier != 0)
            continue;
        auto delta = train.mounts.at(other.body).centre - train.mounts.at(gear.body).centre;
        delta.z = 0;

        if (math::norm(delta) < coaxial_arbor_distance_tolerance &&
            std::max(lower, other.lower) < std::min(upper, other.upper))
            radius = std::max(radius, other.radius + .0001);
    }

    return radius;
}


template <class Train>
double train_gear_hub_radius(const Train &train, const std::map<BodyId, ShaftGeometry> &shafts,
                             const Gear &gear) {
    double radius = std::min(.0024, gear.pitch_radius() * .21);
    double lower = gear.centre.z + gear.thickness / 2 + .00015, upper = lower + .0007;

    for (const auto &[other_id, other] : shafts) {
        const auto &first_mount = train.mounts.at(gear.body);
        const auto &second_mount = train.mounts.at(other.body);

        if (other.body == gear.body || first_mount.carrier != second_mount.carrier ||
            std::max(lower, other.lower) >= std::min(upper, other.upper))
            continue;
        auto delta = first_mount.centre - second_mount.centre;
        delta.z = 0;
        double distance = math::norm(delta);

        if (distance > coaxial_arbor_distance_tolerance)
            radius = std::min(radius, distance - other.radius - .0001);
    }

    return radius;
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


}


std::vector<Solid> assembly_solids(GearTrainSpecification &train) {
    std::vector<Solid> solids;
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
    auto shafts = !train.include_arbor_solids ? std::map<BodyId, ShaftGeometry>{}
                                              : train_shaft_geometry(train);

    for (auto &gear : train.gears) {
        if (gear.bore_radius == 0)
            gear.bore_radius = std::min(.0035, gear.pitch_radius() * .16);

        for (const auto &[shaft_id, shaft] : shafts) {
            if (shaft.body == gear.body ||
                train.mounts.at(gear.body).carrier != train.mounts.at(shaft.body).carrier)
                continue;
            auto displacement =
                train.mounts.at(gear.body).centre - train.mounts.at(shaft.body).centre;
            displacement.z = 0;

            if (math::norm(displacement) < coaxial_arbor_distance_tolerance &&
                std::max(gear.centre.z - gear.thickness / 2, shaft.lower) <
                    std::min(gear.centre.z + gear.thickness / 2, shaft.upper))
                gear.bore_radius = std::max(gear.bore_radius, shaft.radius + .0001);
        }
        add(gear.name, gear.solid_shape(), gear.centre, gear.body, gear.tooth_orientation);
    }

    if (!train.include_arbor_solids)
        return solids;

    for (const auto &[shaft_id, shaft] : shafts) {
        auto centre = train.mounts.at(shaft.body).centre;
        centre.z = (shaft.lower + shaft.upper) / 2;
        add("shaft " + train.body_names.at(shaft.body),
            math::solid_ring(shaft.inner_radius, shaft.radius, shaft.upper - shaft.lower), centre,
            shaft.body);
    }

    for (const auto &gear : train.gears) {
        double outer = train_gear_hub_radius(train, shafts, gear),
               inner = train_gear_hub_bore(train, shafts, gear);

        if (inner >= outer)
            throw std::invalid_argument("gear hub has no wall: " + gear.name);
        add("hub " + gear.name, math::solid_ring(inner, outer, .0007),
            {gear.centre.x, gear.centre.y, gear.centre.z + gear.thickness / 2 + .0005}, gear.body);
    }

    return solids;
}


std::map<BodyId, ShaftGeometry> shaft_geometry(const GearTrain &train) {
    return train_shaft_geometry(train);
}


std::map<BodyId, ShaftGeometry> shaft_geometry(const GearTrainSpecification &train) {
    return train_shaft_geometry(train);
}


double gear_hub_bore(const GearTrain &train, const std::map<BodyId, ShaftGeometry> &shafts,
                     const Gear &gear) {
    return train_gear_hub_bore(train, shafts, gear);
}


double gear_hub_radius(const GearTrain &train, const std::map<BodyId, ShaftGeometry> &shafts,
                       const Gear &gear) {
    return train_gear_hub_radius(train, shafts, gear);
}


GearTrain assemble_train(GearTrainSpecification specification, std::vector<Solid> solids) {
    std::vector<std::vector<math::ConvexPrism>> occupied(specification.body_names.size());
    for (const auto &solid : solids) {
        const auto body = solid.rotor();
        Vec3 position = solid.centre();
        if (body != 0) {
            const auto hinge = std::find_if(specification.hinges.begin(),
                                            specification.hinges.end(), [&](const auto &hinge) {
                                                return hinge.body() == body;
                                            });
            Vec3 axis_point = hinge->point();
            if (hinge->support() != 0)
                axis_point = specification.mounts.at(hinge->support()).centre + hinge->point();
            else if (specification.mounts.contains(body))
                axis_point = specification.mounts.at(body).centre;
            const auto basis = Quaternion::from_z_axis(hinge->axis());
            position = basis.conjugate().rotate(position + solid.orbit_offset() - axis_point);
            const auto orientation = basis.conjugate() * solid.frame() *
                                     Quaternion::axis_angle({0, 0, 1}, solid.orientation());
            const auto region = solid.shape()->placed(position, orientation);
            occupied[body].insert(occupied[body].end(), region.pieces().begin(),
                                  region.pieces().end());
        } else {
            const auto region = solid.shape()->placed(
                position, solid.frame() * Quaternion::axis_angle({0, 0, 1}, solid.orientation()));
            occupied[body].insert(occupied[body].end(), region.pieces().begin(),
                                  region.pieces().end());
        }
    }
    if (occupied.front().empty() && specification.frame_region)
        occupied.front() = specification.frame_region->pieces();
    auto body = [&](BodyId id) {
        return RigidBody{specification.body_names.at(id),
                         definitions::ContinuousMatter{math::Region{std::move(occupied.at(id))},
                                                       specification.density},
                         Vec3{}};
    };
    PhysicalModel model{body(0)};
    PhysicalState state;
    for (BodyId id = 1; id < specification.body_names.size(); ++id) {
        model.add_body(body(id));
        state.add_body(HingedBodyState{});
    }
    for (const auto &hinge : specification.hinges)
        model.add_hinge(hinge);
    model.set_gear_meshes(std::move(specification.gear_meshes));
    model.set_pin_and_slots(std::move(specification.pin_and_slots));
    model.set_solids(solids);

    return {std::move(model),
            std::move(state),
            std::move(specification.gears),
            std::move(specification.mounts),
            std::move(specification.shaft_attachments),
            specification.drive};
}


GearTrain assemble_train(GearTrainSpecification specification) {
    auto solids = assembly_solids(specification);
    return assemble_train(std::move(specification), std::move(solids));
}

}
