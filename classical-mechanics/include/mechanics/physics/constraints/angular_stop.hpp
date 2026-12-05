#pragma once

#include <optional>

#include <mechanics/physics/constraints/equation.hpp>
#include <mechanics/physics/definitions/rigid_body.hpp>
#include <mechanics/physics/state.hpp>

namespace mechanics::constraints {

class AngularStop {
  public:
    AngularStop(BodyId body, double lower, double upper, BodyId reference = 0);
    BodyId body() const { return body_; }
    double lower() const { return lower_; }
    double upper() const { return upper_; }
    BodyId reference() const { return reference_; }

  private:
    BodyId body_;
    double lower_;
    double upper_;
    BodyId reference_;
};


// The inward normal has sign +1 at the lower limit and -1 at the upper limit.
double normal_gap(const AngularStop &stop, double angle, int normal_sign);


constraints::ConstraintRow normal_jacobian(const AngularStop &stop, std::size_t rotating_body_count,
                                           int normal_sign);

}


namespace mechanics {

using constraints::AngularStop;


}
