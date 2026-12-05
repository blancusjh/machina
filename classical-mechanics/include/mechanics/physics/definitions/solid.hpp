#pragma once

#include <optional>
#include <string>

#include <mechanics/math/algebra/quaternion.hpp>
#include <mechanics/math/geometry/region.hpp>
#include <mechanics/physics/definitions/matter.hpp>

namespace mechanics::definitions {

// The volume a body occupies, placed in that body or in the frame. A solid is carried either
// by a hinged rotor (possibly orbiting with a carrier) or by a free rigid body, never both.
class Solid {
  public:
    // A solid in the frame, centred at the origin; its placement is set afterwards.
    Solid(std::string name, math::RegionShape shape);

    const std::string &name() const { return name_; }
    const math::RegionShape &shape() const { return shape_; }

    BodyId rotor() const { return rotor_; }
    std::optional<BodyId> rigid_body() const { return rigid_body_; }
    BodyId carrier() const { return carrier_; }

    math::Vec3 centre() const { return centre_; }
    math::Vec3 orbit_offset() const { return orbit_offset_; }
    math::Quaternion frame() const { return frame_; }
    double orientation() const { return orientation_; }
    double motion_sign() const { return motion_sign_; } // +1 or −1: the sense the rotor turns it

    void set_name(std::string name);
    void set_shape(math::RegionShape shape);

    void set_rotor(BodyId rotor);
    void set_rigid_body(std::optional<BodyId> rigid_body);
    void set_carrier(BodyId carrier);

    void set_centre(math::Vec3 centre);
    void set_orbit_offset(math::Vec3 orbit_offset);
    void set_frame(math::Quaternion frame);
    void set_orientation(double orientation);
    void set_motion_sign(double motion_sign);

  private:
    std::string name_;
    math::RegionShape shape_;

    BodyId rotor_{0};
    std::optional<BodyId> rigid_body_;
    BodyId carrier_{0};

    math::Vec3 centre_;
    math::Vec3 orbit_offset_;
    math::Quaternion frame_;
    double orientation_{0};
    double motion_sign_{1};
};

}


namespace mechanics {

using definitions::Solid;

}
