#pragma once

#include <mechanics/physics/definitions/matter.hpp>

namespace mechanics::constraints {

// A hinge permits rotation about a unit axis fixed in its support.
class Hinge {
  public:
    Hinge(definitions::BodyId body, definitions::BodyId support, math::Vec3 point_on_axis,
          math::Vec3 axis_direction);

    definitions::BodyId body() const { return body_; }
    definitions::BodyId support() const { return support_; }
    math::Vec3 point() const { return point_; } // support material frame
    math::Vec3 axis() const { return axis_; } // unit, support material frame

  private:
    definitions::BodyId body_;
    definitions::BodyId support_;
    math::Vec3 point_;
    math::Vec3 axis_;
};

}
