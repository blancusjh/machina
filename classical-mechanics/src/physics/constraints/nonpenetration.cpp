#include <algorithm>

#include <mechanics/math/geometry/separation.hpp>
#include <mechanics/physics/constraints/nonpenetration.hpp>
#include <mechanics/physics/kinematics/rigid_motion.hpp>
#include <mechanics/physics/model.hpp>

namespace mechanics::constraints {

namespace {

constexpr double radial_separation_roundoff = 1e-14; // m

using math::Pose;
using math::Motion;


Pose pose(const Solid &solid, const PhysicalState &s) {
    Vec3 p = solid.centre();
    Quaternion q = solid.frame();

    if (solid.rigid_body()) {
        const auto &body = s.free(*solid.rigid_body());
        p = body.configuration().point_position(p);
        q = body.orientation() * q;
    } else {
        if (solid.carrier() != 0)
            p += Quaternion::axis_angle({0, 0, 1}, s.hinged(solid.carrier()).angle())
                     .rotate(solid.orbit_offset());
        double angle =
            solid.orientation() +
            ((solid.rotor() != 0) ? solid.motion_sign() * s.hinged(solid.rotor()).angle() : 0);
        q = q * Quaternion::axis_angle({0, 0, 1}, angle);
    }

    return {p, q};
}


Motion motion(const Solid &solid, const PhysicalState &mid, const PhysicalState &from,
              const PhysicalState &to) {
    Motion m;
    m.pivot = pose(solid, mid).position;

    if (solid.rigid_body()) {
        auto id = *solid.rigid_body();
        m.pivot = mid.free(id).position();
        m.linear = to.free(id).position() - from.free(id).position();
        auto q = to.free(id).orientation() * from.free(id).orientation().conjugate();

        if (q.w < 0)
            q = {-q.w, -q.x, -q.y, -q.z};
        double sine = std::sqrt(q.x * q.x + q.y * q.y + q.z * q.z),
               angle = 2 * std::atan2(sine, q.w);

        if (sine > 0)
            m.angular = (angle / sine) * Vec3{q.x, q.y, q.z};
        double radius = solid.shape()->radius() + math::norm(solid.centre());
        m.acceleration = radius * angle * angle;
        m.span = math::norm(m.linear) + radius * angle;
    } else {
        if (solid.rotor() != 0) {
            double angle = solid.motion_sign() *
                           (to.hinged(solid.rotor()).angle() - from.hinged(solid.rotor()).angle());
            m.angular = solid.frame().rotate({0, 0, angle});
            m.acceleration = solid.shape()->radial_maximum() * angle * angle;
            m.span = solid.shape()->radial_maximum() * std::abs(angle);
        }

        if (solid.carrier() != 0) {
            auto id = solid.carrier();
            double angle = to.hinged(id).angle() - from.hinged(id).angle();
            auto orbit = Quaternion::axis_angle({0, 0, 1}, mid.hinged(id).angle())
                             .rotate(solid.orbit_offset());
            m.linear = math::cross({0, 0, angle}, orbit);
            m.acceleration += math::norm(orbit) * angle * angle;
            m.span += math::norm(orbit) * std::abs(angle);
        }
    }

    return m;
}


bool same_attachment(const Solid &a, const Solid &b) {
    if (a.rigid_body() || b.rigid_body())
        return a.rigid_body() && a.rigid_body() == b.rigid_body();

    if ((a.rotor() == 0) && (b.rotor() == 0) && (a.carrier() == 0) && (b.carrier() == 0))
        return true; // one fixed compound
    if (!((a.rotor() != 0) && a.rotor() == b.rotor() && a.carrier() == b.carrier() &&
          a.motion_sign() == b.motion_sign() && a.frame().w == b.frame().w &&
          a.frame().x == b.frame().x && a.frame().y == b.frame().y && a.frame().z == b.frame().z))
        return false;
    auto axis = a.frame().rotate({0, 0, 1});
    auto difference = a.centre() - b.centre();

    if (a.carrier() != 0)
        difference.z += a.orbit_offset().z - b.orbit_offset().z;

    return math::norm(math::cross(axis, difference)) == 0 &&
           ((a.carrier() == 0) ||
            (a.orbit_offset().x == b.orbit_offset().x && a.orbit_offset().y == b.orbit_offset().y));
}


bool pair_separated(const Solid &a, const Solid &b, const PhysicalState &state, double allowance,
                    const Motion *ma = nullptr, const Motion *mb = nullptr) {
    if (same_attachment(a, b))
        return true;

    if (solid_pair_radially_separated(a, b))
        return true;

    if (allowance == 0 && solid_pair_axially_separated(a, b))
        return true;

    return math::shapes_separated(a.shape(), pose(a, state), b.shape(), pose(b, state), allowance,
                                  ma, mb);
}


}


bool solid_pair_separated(const Solid &a, const Solid &b, const PhysicalState &state,
                          double allowance) {
    return pair_separated(a, b, state, allowance);
}


bool solid_pair_sweep_separated(const Solid &a, const Solid &b, const PhysicalState &mid,
                                const PhysicalState &from, const PhysicalState &to) {
    auto ma = motion(a, mid, from, to), mb = motion(b, mid, from, to);

    return pair_separated(a, b, mid, (ma.span + mb.span) / 2, &ma, &mb);
}


bool solid_pair_axially_separated(const Solid &a, const Solid &b) {
    if (a.rigid_body() || b.rigid_body() || a.frame().x != 0 || a.frame().y != 0 ||
        b.frame().x != 0 || b.frame().y != 0)
        return false;
    double az = a.centre().z + ((a.carrier() != 0) ? a.orbit_offset().z : 0),
           bz = b.centre().z + ((b.carrier() != 0) ? b.orbit_offset().z : 0);

    return std::max(az + a.shape()->minimum().z - (bz + b.shape()->maximum().z),
                    bz + b.shape()->minimum().z - (az + a.shape()->maximum().z)) >= 0;
}


bool solid_pair_radially_separated(const Solid &a, const Solid &b) {
    if (a.rigid_body() || b.rigid_body() || a.frame().x != 0 || a.frame().y != 0 ||
        b.frame().x != 0 || b.frame().y != 0)
        return false;
    auto delta = a.centre() - b.centre();
    delta.z = 0;
    double base = math::norm(delta), low = base, high = base;
    Vec3 oa = (a.carrier() != 0) ? a.orbit_offset() : Vec3{},
         ob = (b.carrier() != 0) ? b.orbit_offset() : Vec3{};
    oa.z = ob.z = 0;

    if (a.carrier() == b.carrier() && base == 0)
        low = high = math::norm(oa - ob);
    else {
        double orbit = math::norm(oa) + math::norm(ob);
        low = std::max(0., base - orbit);
        high = base + orbit;
    }
    double ra = a.shape()->radial_maximum(), rb = b.shape()->radial_maximum();

    return low - ra - rb > radial_separation_roundoff ||
           a.shape()->radial_minimum() - high - rb > radial_separation_roundoff ||
           b.shape()->radial_minimum() - high - ra > radial_separation_roundoff;
}


}
