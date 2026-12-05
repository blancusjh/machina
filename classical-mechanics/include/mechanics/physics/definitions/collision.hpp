#pragma once

#include <cmath>
#include <stdexcept>

namespace mechanics::definitions {

// A material body's declared normal restitution coefficient.
class CollisionProperties {
  public:
    explicit CollisionProperties(double restitution) : restitution_(restitution) {
        if (!std::isfinite(restitution) || restitution < 0 || restitution > 1)
            throw std::invalid_argument("body restitution must lie in [0, 1]");
    }
    double restitution() const { return restitution_; }

  private:
    double restitution_;
};

}


namespace mechanics {

using definitions::CollisionProperties;

}
