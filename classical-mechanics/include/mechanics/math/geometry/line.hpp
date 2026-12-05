#pragma once

#include <mechanics/math/algebra/vector.hpp>

namespace mechanics::math {

// An oriented line through a point, with a unit direction.
class Line {
  public:
    Line(Vec3 point, Vec3 direction);

    Vec3 point() const { return point_; }
    Vec3 direction() const { return direction_; }

  private:
    Vec3 point_;
    Vec3 direction_;
};

}
